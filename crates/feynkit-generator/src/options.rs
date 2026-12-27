use crate::{
    ExternalLabel, GenerationDiagramView, GenerationDressingView, GenerationError,
    GenerationSkeletonView, GenerationType, ParticleSelector, Process, VertexSelector,
};
use bincode::impl_borrow_decode;
use feynkit_graph::{DiagramId, EdgeId, symbols};
use feynkit_model::{Model, ParticleId, VertexRuleId};
use linnet::half_edge::generate::batch;
pub use linnet::half_edge::generate::{Bridges, Classes};
use num_bigint::BigUint;
#[cfg(not(target_arch = "wasm32"))]
use rayon::{ThreadPool, ThreadPoolBuildError, ThreadPoolBuilder};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::ops::{BitOr, ControlFlow, RangeInclusive};
use std::sync::Arc;
#[cfg(not(target_arch = "wasm32"))]
use std::sync::OnceLock;
use std::sync::atomic::{AtomicBool, Ordering};
use symbolica::atom::{Atom, AtomCore};
#[derive(
    Debug,
    Clone,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct GraphGroupingOptions {
    pub numerical_sample_seed: u16,
    /// Points at which numerators are compared; see [`Grouping::validate_sample_count`].
    pub number_of_numerical_samples: usize,
    pub differentiate_particle_masses_only: bool,
    pub fully_numerical_substitution: bool,
    /// Compare canonicalized numerators first. Pairs they do not match are still compared at
    /// the numerical samples.
    pub check_canonical_numerator: bool,
    /// Reuse external wavefunction samples for the two sides of a sewn state.
    pub symmetric_polarizations: bool,
    /// Let internal lines of uncut diagrams share a grouping class whenever their propagator
    /// denominators agree, whatever their species: a W and its Goldstone boson, or massless
    /// gluons, ghosts and quarks. Numerators are still compared. Turn it off when line weights
    /// depend on more than the denominator, as the statistics and chemical potentials of a
    /// medium do; internal lines are then classed by propagator class, spin, and canonical
    /// expanded chemical potential (or exact particle identity when
    /// [`Self::differentiate_particle_masses_only`] is false), and directed lines carrying a
    /// non-zero chemical potential keep their orientation.
    #[serde(default = "identify_equal_denominators_by_default")]
    pub identify_equal_denominators: bool,
}

/// The serde default of [`GraphGroupingOptions::identify_equal_denominators`].
fn identify_equal_denominators_by_default() -> bool {
    true
}

impl Default for GraphGroupingOptions {
    fn default() -> Self {
        Self {
            numerical_sample_seed: 3,
            number_of_numerical_samples: 5,
            differentiate_particle_masses_only: true,
            fully_numerical_substitution: false,
            check_canonical_numerator: false,
            symmetric_polarizations: false,
            identify_equal_denominators: identify_equal_denominators_by_default(),
        }
    }
}

#[derive(
    Debug,
    Clone,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum Grouping {
    #[default]
    None,
    Identical(GraphGroupingOptions),
    UpToSign(GraphGroupingOptions),
    UpToScalar(GraphGroupingOptions),
}
impl_borrow_decode!(Grouping);

impl Grouping {
    /// Check that the numerical samples can certify the requested relation.
    ///
    /// Numerators not matched by the optional canonical comparison are compared at the
    /// numerical samples, so without canonical comparison at least one sample is required.
    /// Scalar rescaling accepts a pair whose sample ratio is the same at every sample. A
    /// fully contracted sample is a single number, so with one sample any two nonzero
    /// numerators would pass: that mode requires two samples whenever it compares any,
    /// canonical comparison included.
    ///
    /// ```
    /// use feynkit_generator::{GenerationError, GraphGroupingOptions, Grouping};
    /// let one_sample = GraphGroupingOptions {
    ///     number_of_numerical_samples: 1,
    ///     ..GraphGroupingOptions::default()
    /// };
    /// assert!(Grouping::UpToSign(one_sample.clone()).validate_sample_count().is_ok());
    /// assert!(matches!(
    ///     Grouping::UpToScalar(one_sample).validate_sample_count(),
    ///     Err(GenerationError::SingleSampleScalarRescaling)
    /// ));
    /// ```
    ///
    /// # Errors
    /// [`GenerationError::InvalidNumericalSampleCount`] for a sampled mode without samples or
    /// canonical comparison, and [`GenerationError::SingleSampleScalarRescaling`] for scalar
    /// rescaling with one sample.
    pub fn validate_sample_count(&self) -> Result<(), GenerationError> {
        let (options, scalar) = match self {
            Grouping::None => return Ok(()),
            Grouping::Identical(options) | Grouping::UpToSign(options) => (options, false),
            Grouping::UpToScalar(options) => (options, true),
        };
        match options.number_of_numerical_samples {
            0 if !options.check_canonical_numerator => {
                Err(GenerationError::InvalidNumericalSampleCount)
            }
            1 if scalar => Err(GenerationError::SingleSampleScalarRescaling),
            _ => Ok(()),
        }
    }

    /// The warning for identical or sign grouping that certifies pairs by a single numerical
    /// sample, or `None` when the sample count needs no warning.
    ///
    /// Generation accepts that setting, unlike scalar rescaling with one sample: one sample
    /// still requires equal or opposite values, but cannot tell an identity from a coincidence
    /// at that point. Callers present the warning.
    ///
    /// ```
    /// use feynkit_generator::{GraphGroupingOptions, Grouping};
    /// let one_sample = GraphGroupingOptions {
    ///     number_of_numerical_samples: 1,
    ///     ..GraphGroupingOptions::default()
    /// };
    /// assert!(Grouping::UpToSign(one_sample).single_sample_warning().is_some());
    /// let default = Grouping::UpToSign(GraphGroupingOptions::default());
    /// assert!(default.single_sample_warning().is_none());
    /// ```
    pub fn single_sample_warning(&self) -> Option<&'static str> {
        match self {
            Grouping::Identical(options) | Grouping::UpToSign(options)
                if options.number_of_numerical_samples == 1 =>
            {
                Some(
                    "numerator grouping compares a single numerical sample: it accepts only equal or opposite numerators, but cannot tell an identity from a coincidence at that point; use at least two samples",
                )
            }
            Grouping::None
            | Grouping::Identical(_)
            | Grouping::UpToSign(_)
            | Grouping::UpToScalar(_) => None,
        }
    }
}

/// An explicit unrestricted or inclusive interval. A missing upper bound means infinity.
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum Range {
    #[default]
    Unrestricted,
    Inclusive {
        min: usize,
        max: Option<usize>,
    },
}
impl Range {
    pub const fn exact(value: usize) -> Self {
        Self::Inclusive {
            min: value,
            max: Some(value),
        }
    }
    pub const fn at_least(min: usize) -> Self {
        Self::Inclusive { min, max: None }
    }
    pub const fn at_most(max: usize) -> Self {
        Self::Inclusive {
            min: 0,
            max: Some(max),
        }
    }
    pub fn contains(&self, value: usize) -> bool {
        let (min, max) = self.bounds();
        value >= min && max.is_none_or(|max| value <= max)
    }
    pub fn bounds(&self) -> (usize, Option<usize>) {
        match *self {
            Self::Unrestricted => (0, None),
            Self::Inclusive { min, max } => (min, max),
        }
    }
    pub fn is_empty(&self) -> bool {
        let (min, max) = self.bounds();
        max.is_some_and(|max| min > max)
    }
    pub fn intersect(self, other: Self) -> Self {
        let (a, b) = self.bounds();
        let (c, d) = other.bounds();
        Self::Inclusive {
            min: a.max(c),
            max: match (b, d) {
                (Some(x), Some(y)) => Some(x.min(y)),
                (x, None) | (None, x) => x,
            },
        }
    }
}
impl From<RangeInclusive<usize>> for Range {
    fn from(v: RangeInclusive<usize>) -> Self {
        Self::Inclusive {
            min: *v.start(),
            max: Some(*v.end()),
        }
    }
}

/// Total amplitude loops or loops of the sewn forward graph. Every request supplies one.
#[derive(
    Debug,
    Clone,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum Loops {
    Total(RangeInclusive<usize>),
    Forward(RangeInclusive<usize>),
}
impl Loops {
    pub fn total(range: RangeInclusive<usize>) -> Self {
        Self::Total(range)
    }
    pub fn forward(range: RangeInclusive<usize>) -> Self {
        Self::Forward(range)
    }
    pub fn range(&self) -> RangeInclusive<usize> {
        match self {
            Self::Total(r) | Self::Forward(r) => r.clone(),
        }
    }
}

/// Plain bounds constrain one graph; squared bounds constrain an allowed pair of amplitudes.
#[derive(
    Debug,
    Clone,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct Orders {
    pub plain: BTreeMap<String, Range>,
    pub squared: BTreeMap<String, Range>,
    pub perturbative: BTreeMap<String, usize>,
}
impl Orders {
    pub fn new() -> Self {
        Self::default()
    }
    fn add(mut self, name: impl Into<String>, range: Range, squared: bool) -> Self {
        let table = if squared {
            &mut self.squared
        } else {
            &mut self.plain
        };
        table
            .entry(name.into())
            .and_modify(|old| *old = old.intersect(range))
            .or_insert(range);
        self
    }
    pub fn max(self, name: impl Into<String>, max: usize) -> Self {
        self.add(name, Range::at_most(max), false)
    }
    pub fn min(self, name: impl Into<String>, min: usize) -> Self {
        self.add(name, Range::at_least(min), false)
    }
    pub fn exact(self, name: impl Into<String>, value: usize) -> Self {
        self.add(name, Range::exact(value), false)
    }
    pub fn squared_max(self, name: impl Into<String>, max: usize) -> Self {
        self.add(name, Range::at_most(max), true)
    }
    pub fn squared_min(self, name: impl Into<String>, min: usize) -> Self {
        self.add(name, Range::at_least(min), true)
    }
    pub fn squared_exact(self, name: impl Into<String>, value: usize) -> Self {
        self.add(name, Range::exact(value), true)
    }
    pub fn perturbative(mut self, name: impl Into<String>, power: usize) -> Self {
        self.perturbative.insert(name.into(), power);
        self
    }
    pub fn merge(mut self, other: Self) -> Self {
        for (n, r) in other.plain {
            self = self.add(n, r, false)
        }
        for (n, r) in other.squared {
            self = self.add(n, r, true)
        }
        for (n, p) in other.perturbative {
            self.perturbative
                .entry(n)
                .and_modify(|old| *old = (*old).min(p))
                .or_insert(p);
        }
        self
    }
    pub fn is_empty(&self) -> bool {
        self.plain
            .values()
            .chain(self.squared.values())
            .any(Range::is_empty)
    }
}

/// Allow clauses intersect after model resolution; exclusions unite. An empty clause allows none.
#[derive(
    Debug,
    Clone,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct Restrict {
    pub particle_allow: Vec<BTreeSet<ParticleSelector>>,
    pub particle_exclude: BTreeSet<ParticleSelector>,
    pub vertex_allow: Vec<BTreeSet<VertexSelector>>,
    pub vertex_exclude: BTreeSet<VertexSelector>,
}
impl Restrict {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn only_particles<I, P>(mut self, items: I) -> Self
    where
        I: IntoIterator<Item = P>,
        P: Into<ParticleSelector>,
    {
        self.particle_allow
            .push(items.into_iter().map(Into::into).collect());
        self
    }
    pub fn exclude_particles<I, P>(mut self, items: I) -> Self
    where
        I: IntoIterator<Item = P>,
        P: Into<ParticleSelector>,
    {
        self.particle_exclude
            .extend(items.into_iter().map(Into::into));
        self
    }
    pub fn only_vertices<I, V>(mut self, items: I) -> Self
    where
        I: IntoIterator<Item = V>,
        V: Into<VertexSelector>,
    {
        self.vertex_allow
            .push(items.into_iter().map(Into::into).collect());
        self
    }
    pub fn exclude_vertices<I, V>(mut self, items: I) -> Self
    where
        I: IntoIterator<Item = V>,
        V: Into<VertexSelector>,
    {
        self.vertex_exclude
            .extend(items.into_iter().map(Into::into));
        self
    }
    pub fn merge(mut self, other: Self) -> Self {
        self.particle_allow.extend(other.particle_allow);
        self.particle_exclude.extend(other.particle_exclude);
        self.vertex_allow.extend(other.vertex_allow);
        self.vertex_exclude.extend(other.vertex_exclude);
        self
    }
    pub(crate) fn resolve(&self, model: &Model) -> Result<ResolvedRestrictions, GenerationError> {
        let species = |selectors: &BTreeSet<ParticleSelector>| -> Result<BTreeSet<ParticleId>, GenerationError> {
            let mut ids = BTreeSet::new();
            for selector in selectors {
                let id = selector.resolve(model)?;
                ids.insert(id);
                ids.insert(model.particle_by_id(id)?.antiparticle);
            }
            Ok(ids)
        };
        let mut particles = None;
        for clause in &self.particle_allow {
            let set = species(clause)?;
            particles = Some(match particles {
                None => set,
                Some(old) => set.intersection(&old).copied().collect(),
            });
        }
        let mut vertices = None;
        for clause in &self.vertex_allow {
            let set = clause
                .iter()
                .map(|s| s.resolve(model))
                .collect::<Result<BTreeSet<_>, _>>()?;
            vertices = Some(match vertices {
                None => set,
                Some(old) => set.intersection(&old).copied().collect(),
            });
        }
        Ok(ResolvedRestrictions {
            particles,
            particle_veto: species(&self.particle_exclude)?,
            vertices,
            vertex_veto: self
                .vertex_exclude
                .iter()
                .map(|s| s.resolve(model))
                .collect::<Result<_, _>>()?,
        })
    }
}
#[derive(Debug, Clone)]
pub(crate) struct ResolvedRestrictions {
    pub particles: Option<BTreeSet<ParticleId>>,
    pub particle_veto: BTreeSet<ParticleId>,
    pub vertices: Option<BTreeSet<VertexRuleId>>,
    pub vertex_veto: BTreeSet<VertexRuleId>,
}
impl ResolvedRestrictions {
    pub fn particle(&self, p: ParticleId) -> bool {
        self.particles.as_ref().is_none_or(|set| set.contains(&p))
            && !self.particle_veto.contains(&p)
    }
    pub fn vertex(&self, v: VertexRuleId) -> bool {
        self.vertices.as_ref().is_none_or(|set| set.contains(&v)) && !self.vertex_veto.contains(&v)
    }
}

/// Mass qualifiers for an opt-in topology veto. No veto is the shared default.
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct Veto {
    pub massive: bool,
    pub massless: bool,
}
impl Veto {
    pub const fn all() -> Self {
        Self {
            massive: true,
            massless: true,
        }
    }
    pub const fn massive() -> Self {
        Self {
            massive: true,
            massless: false,
        }
    }
    pub const fn massless() -> Self {
        Self {
            massive: false,
            massless: true,
        }
    }
    pub fn enabled(self) -> bool {
        self.massive || self.massless
    }
}
#[derive(
    Debug,
    Clone,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct TopologyRules {
    pub bridges: Bridges,
    pub self_loops: bool,
    pub zero_flow_edges: bool,
    pub max_vertices: Option<usize>,
    /// Veto self-energy insertions on external legs, as GammaLoop's `--filter-selfenergies`
    /// does: an internal bridge that cuts off one external leg with a cycle carrying that leg's
    /// momentum. With two legs, the legs on both sides must have a vetoed mass. Snails and
    /// tadpoles on an external leg carry no leg momentum and are left to [`Self::snails`] and
    /// [`Self::tadpoles`]; [`Self::leg_insertions`] vetoes all three, as QGRAF's `onshell` does.
    ///
    /// Both keep a counterterm with two legs on an external leg, because it has no loop; the
    /// propagator next to it carries the momentum of the leg, so it diverges on shell if the
    /// masses agree. To leave out such a rule, name it in [`Restrict::exclude_vertices`], which
    /// removes it from internal lines as well, or drop only these diagrams with
    /// [`Request::select`].
    pub self_energies: Veto,
    /// Veto every loop insertion on an external leg, as QGRAF's `onshell` option does: an
    /// internal bridge that cuts off one external leg with at least one cycle of any kind. This
    /// covers the self-energy insertions of [`Self::self_energies`] and also the snails and
    /// tadpoles cut off with that leg, but not a snail or tadpole that no such bridge cuts off,
    /// such as a snail at a vertex holding two legs or a tadpole on a propagator between legs.
    /// The insertion has the mass of its leg; with two legs, both legs must have a vetoed mass.
    /// For counterterms with two legs see [`Self::self_energies`].
    ///
    /// ```
    /// use feynkit_generator::{TopologyRules, Veto};
    /// let rules = TopologyRules::from_qgraf(["onshell"]).unwrap();
    /// assert_eq!(rules, TopologyRules::default().with_leg_insertions(Veto::all()));
    /// assert_eq!(rules.self_energies, Veto::default());
    /// ```
    #[serde(default)]
    pub leg_insertions: Veto,
    pub tadpoles: Veto,
    pub snails: Veto,
    pub fermion_loops: Range,
    pub factorized_loops: Range,
}
impl Default for TopologyRules {
    fn default() -> Self {
        Self {
            bridges: Bridges::Any,
            self_loops: true,
            zero_flow_edges: false,
            max_vertices: None,
            self_energies: Veto::default(),
            leg_insertions: Veto::default(),
            tadpoles: Veto::default(),
            snails: Veto::default(),
            fermion_loops: Range::Unrestricted,
            factorized_loops: Range::Unrestricted,
        }
    }
}
impl TopologyRules {
    pub fn new() -> Self {
        Self::default()
    }
    /// Amputated-amplitude preset: enable the [`Self::self_energies`], [`Self::tadpoles`] and
    /// [`Self::snails`] vetoes for both massive and massless insertions ([`Veto::all`]), as
    /// GammaLoop's `--filter-selfenergies --filter-tadpoles --filter-snails` do.
    ///
    /// Every other field keeps its [`TopologyRules::default`] value (for example `Bridges::Any`,
    /// `self_loops = true`, `zero_flow_edges = false`, `max_vertices = None`, no
    /// [`Self::leg_insertions`] veto, and unrestricted `fermion_loops` and `factorized_loops`
    /// ranges). [`Default`] itself leaves the three vetoes disabled; this preset is an explicit
    /// opt-in shared by Rust and Python. It keeps counterterms on external legs, see
    /// [`Self::self_energies`].
    ///
    /// ```
    /// use feynkit_generator::{TopologyRules, Veto};
    /// let rules = TopologyRules::amputated().with_snails(Veto::massive());
    /// assert_eq!(rules.self_energies, Veto::all());
    /// assert_eq!(rules.tadpoles, Veto::all());
    /// assert_eq!(rules.snails, Veto::massive());
    /// assert!(rules.self_loops && rules.max_vertices.is_none());
    /// ```
    pub fn amputated() -> Self {
        Self::default().with_amputated_vetoes()
    }
    /// Enable the [`Self::amputated`] vetoes on these rules: [`Self::self_energies`],
    /// [`Self::tadpoles`] and [`Self::snails`] become [`Veto::all`], and every other field,
    /// such as [`Self::bridges`] or [`Self::max_vertices`], keeps its value.
    ///
    /// ```
    /// use feynkit_generator::{Bridges, TopologyRules, Veto};
    /// let rules = TopologyRules::one_pi().with_max_vertices(4).with_amputated_vetoes();
    /// assert_eq!(rules.bridges, Bridges::OnePI);
    /// assert_eq!(rules.max_vertices, Some(4));
    /// assert_eq!(rules.snails, Veto::all());
    /// assert_eq!(TopologyRules::default().with_amputated_vetoes(), TopologyRules::amputated());
    /// ```
    pub fn with_amputated_vetoes(self) -> Self {
        self.with_self_energies(Veto::all())
            .with_tadpoles(Veto::all())
            .with_snails(Veto::all())
    }
    /// One-particle-irreducible (1PI) preset: forbid every bridge with [`Bridges::OnePI`].
    ///
    /// A bridge is an internal propagator whose removal disconnects the diagram; dangling
    /// external legs never count. Strict 1PI therefore already excludes bridge-attached
    /// tadpoles and self-energy and other insertions on external legs, so the
    /// [`Self::self_energies`], [`Self::leg_insertions`] and [`Self::tadpoles`] vetoes become
    /// redundant. Snails and self-loops do not create
    /// bridges and stay configurable through [`Self::snails`] and [`Self::self_loops`]. Every
    /// other field keeps its [`TopologyRules::default`] value.
    ///
    /// The restriction applies at every loop order, including tree-level exchanges. Use
    /// [`Bridges::OnePIInLoops`] instead to keep tree exchange channels in mixed
    /// tree-and-loop amplitude intervals that start at zero loops. Forward cross-section
    /// graphs for a two-particle final state already have a loop at tree level, so
    /// [`Bridges::OnePIInLoops`] can remove their physical s-channel bridges too; keep
    /// [`Bridges::Any`] (or an explicit [`Bridges::AtMost`]) for unrestricted cross sections.
    ///
    /// ```
    /// use feynkit_generator::{Bridges, TopologyRules, Veto};
    /// let rules = TopologyRules::one_pi().with_snails(Veto::massless());
    /// assert_eq!(rules.bridges, Bridges::OnePI);
    /// assert_eq!(rules.snails, Veto::massless());
    /// assert_eq!(rules.self_energies, Veto::default());
    /// ```
    pub fn one_pi() -> Self {
        Self {
            bridges: Bridges::OnePI,
            ..Self::default()
        }
    }
    /// QGRAF `options` keywords that [`Self::from_qgraf`] translates into topology rules.
    ///
    /// ```
    /// use feynkit_generator::TopologyRules;
    /// for option in TopologyRules::QGRAF_OPTIONS {
    ///     assert!(TopologyRules::from_qgraf([option]).is_ok());
    /// }
    /// ```
    pub const QGRAF_OPTIONS: [&'static str; 4] = ["onepi", "onshell", "notadpole", "nosnail"];
    /// Translate QGRAF `options` keywords into topology rules, starting from
    /// [`TopologyRules::default`]; [`Self::with_qgraf`] applies them to other rules.
    ///
    /// | QGRAF option | Topology rule |
    /// | --- | --- |
    /// | `onepi` | [`Self::bridges`] becomes [`Bridges::OnePI`] |
    /// | `onshell` | [`Self::leg_insertions`] becomes [`Veto::all`] |
    /// | `notadpole` | [`Self::tadpoles`] becomes [`Veto::all`] |
    /// | `nosnail` | [`Self::snails`] and [`Self::tadpoles`] become [`Veto::all`] |
    ///
    /// Options commute, and repeating one has no further effect. QGRAF's `onshell` removes
    /// every loop insertion on an external leg, snails and tadpoles cut off with the leg
    /// included, which is [`Self::leg_insertions`]; [`Self::self_energies`] keeps GammaLoop's
    /// narrower insertions whose cycle carries the leg momentum. QGRAF counts a tadpole as a
    /// snail at the end of its stem, so `nosnail` vetoes both. Neither veto removes the
    /// internal two-point subgraphs that QGRAF's `nosigma` also vetoes. QGRAF's `floop` vetoes
    /// fermion loops with an odd number of vertices (Furry's theorem), which a bound on the
    /// total [`Self::fermion_loops`] cannot express.
    ///
    /// Compare QGRAF's counts with [`Self::zero_flow_edges`] enabled, since QGRAF keeps the
    /// zero-momentum stems of tadpoles. The counts then agree for processes with two or more
    /// external legs, and for `onshell` and `onepi` in one-point functions too. In a one-point
    /// function the external momentum flows through every propagator, so FeynKit finds no
    /// tadpoles there and classifies snails differently: `notadpole` keeps every diagram, and
    /// `nosnail` removes the one-loop self-loop at the vertex of the leg, which QGRAF keeps.
    ///
    /// # Errors
    ///
    /// Returns [`GenerationError::UnsupportedQgrafOption`], naming an alternative, for a QGRAF
    /// 3.6 option without a topology-rule equivalent: `nosigma`, `sigma`, `onepr`, `offshell`,
    /// `tadpole`, `snail`, `floop`, `notfloop`, `simple`, `notsimple`, `bipart`, `nonbipart`,
    /// `cycli`, `cyclr` or `topol`. Any other keyword returns
    /// [`GenerationError::UnknownQgrafOption`], which lists [`Self::QGRAF_OPTIONS`].
    ///
    /// ```
    /// use feynkit_generator::{Bridges, GenerationError, TopologyRules, Veto};
    /// let rules = TopologyRules::from_qgraf(["onepi", "notadpole", "nosnail"])?;
    /// assert_eq!(rules.bridges, Bridges::OnePI);
    /// assert_eq!(rules.tadpoles, Veto::all());
    /// assert_eq!(rules.snails, Veto::all());
    /// assert_eq!(rules, TopologyRules::from_qgraf(["onepi", "nosnail"])?);
    /// for unsupported in ["nosigma", "floop"] {
    ///     assert!(matches!(
    ///         TopologyRules::from_qgraf([unsupported]),
    ///         Err(GenerationError::UnsupportedQgrafOption { .. })
    ///     ));
    /// }
    /// # Ok::<(), GenerationError>(())
    /// ```
    pub fn from_qgraf<'a>(
        options: impl IntoIterator<Item = &'a str>,
    ) -> Result<Self, GenerationError> {
        Self::default().with_qgraf(options)
    }
    /// Apply QGRAF `options` keywords to these rules, as [`Self::from_qgraf`] does to the
    /// defaults: each option sets its own field and every other field keeps its value.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::from_qgraf`], for the first option without a topology rule.
    ///
    /// ```
    /// use feynkit_generator::{Bridges, GenerationError, TopologyRules, Veto};
    /// let rules = TopologyRules::default()
    ///     .with_max_vertices(4)
    ///     .with_qgraf(["onepi", "nosnail"])?;
    /// assert_eq!(rules.bridges, Bridges::OnePI);
    /// assert_eq!(rules.snails, Veto::all());
    /// assert_eq!(rules.tadpoles, Veto::all());
    /// assert_eq!(rules.max_vertices, Some(4));
    /// # Ok::<(), GenerationError>(())
    /// ```
    pub fn with_qgraf<'a>(
        self,
        options: impl IntoIterator<Item = &'a str>,
    ) -> Result<Self, GenerationError> {
        options.into_iter().try_fold(self, Self::with_qgraf_option)
    }
    /// Apply one QGRAF `options` keyword; see [`Self::from_qgraf`].
    fn with_qgraf_option(mut self, option: &str) -> Result<Self, GenerationError> {
        match option {
            "onepi" => self.bridges = Bridges::OnePI,
            "onshell" => self.leg_insertions = Veto::all(),
            "notadpole" => self.tadpoles = Veto::all(),
            // QGRAF's snails include the tadpoles, snails at the end of a stem
            "nosnail" => {
                self.snails = Veto::all();
                self.tadpoles = Veto::all();
            }
            _ => return Err(qgraf_option_error(option)),
        }
        Ok(self)
    }
    /// Whether an accepted graph may contain a self-loop. A self-loop is always a vacuum
    /// cycle, a snail or a tadpole, so vetoing both on every mass leaves none to search for.
    pub(crate) fn admits_self_loops(&self) -> bool {
        self.self_loops && !(self.snails == Veto::all() && self.tadpoles == Veto::all())
    }
    pub fn with_bridges(mut self, v: Bridges) -> Self {
        self.bridges = v;
        self
    }
    pub fn with_self_loops(mut self, v: bool) -> Self {
        self.self_loops = v;
        self
    }
    pub fn with_zero_flow_edges(mut self, v: bool) -> Self {
        self.zero_flow_edges = v;
        self
    }
    pub fn with_max_vertices(mut self, v: usize) -> Self {
        self.max_vertices = Some(v);
        self
    }
    pub fn with_self_energies(mut self, v: Veto) -> Self {
        self.self_energies = v;
        self
    }
    pub fn with_leg_insertions(mut self, v: Veto) -> Self {
        self.leg_insertions = v;
        self
    }
    pub fn with_tadpoles(mut self, v: Veto) -> Self {
        self.tadpoles = v;
        self
    }
    pub fn with_snails(mut self, v: Veto) -> Self {
        self.snails = v;
        self
    }
    pub fn with_fermion_loops(mut self, v: impl Into<Range>) -> Self {
        self.fermion_loops = v.into();
        self
    }
    pub fn with_factorized_loops(mut self, v: impl Into<Range>) -> Self {
        self.factorized_loops = v.into();
        self
    }
}
/// Explain why a keyword outside [`TopologyRules::QGRAF_OPTIONS`] is rejected.
fn qgraf_option_error(option: &str) -> GenerationError {
    let guidance = match option {
        "nosigma" => {
            "QGRAF's 'nosigma' vetoes self-energy insertions both on external legs and on \
             internal propagators; the leg_insertions veto ('onshell') covers the external \
             legs only, so reject the internal two-point subgraphs with a custom \
             prune_skeletons, prune_dressings or select hook"
        }
        "sigma" => {
            "no topology rule requires a self-energy insertion, on an external leg or an \
             internal propagator; keep such diagrams with a custom prune_skeletons, \
             prune_dressings or select hook"
        }
        "onepr" => {
            "bridges bounds the number of bridges from above and cannot require one; keep \
             one-particle reducible diagrams with a custom prune_skeletons, prune_dressings or \
             select hook"
        }
        "offshell" => {
            "the leg_insertions veto ('onshell') cannot require an insertion on an external \
             leg; keep such diagrams with a custom prune_skeletons, prune_dressings or select \
             hook"
        }
        "tadpole" => {
            "the tadpoles veto ('notadpole') cannot require a tadpole; keep such diagrams \
             with a custom prune_skeletons, prune_dressings or select hook"
        }
        "snail" => {
            "the snails and tadpoles vetoes ('nosnail') cannot require a snail; keep such \
             diagrams with a custom prune_skeletons, prune_dressings or select hook"
        }
        "floop" => {
            "QGRAF's 'floop' vetoes fermion loops with an odd number of vertices (Furry's \
             theorem), which differs from bounding the total fermion_loops; reject them with a \
             custom prune_dressings or select hook, or forbid every fermion loop with \
             fermion_loops=0"
        }
        "notfloop" => {
            "no topology rule requires a fermion loop with an odd number of vertices; keep \
             such diagrams with a custom prune_dressings or select hook"
        }
        // QGRAF 3.6 graph properties without a topology rule
        "simple" | "notsimple" | "bipart" | "nonbipart" | "cycli" | "cyclr" => {
            "no topology rule tests this graph property; select such diagrams with a custom \
             prune_skeletons, prune_dressings or select hook"
        }
        "topol" => {
            "generate the diagrams and inspect their particle-agnostic skeletons instead, \
             such as request.generate().skeletons"
        }
        _ => {
            return GenerationError::UnknownQgrafOption {
                option: option.to_owned(),
            };
        }
    };
    GenerationError::UnsupportedQgrafOption {
        option: option.to_owned(),
        guidance,
    }
}
#[derive(
    Debug,
    Clone,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct CutAmplitude {
    pub orders: Orders,
    pub loops: Range,
}
#[derive(
    Debug,
    Clone,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct Cuts {
    pub amplitude: CutAmplitude,
    pub blobs: Range,
    pub spectators: Range,
    /// Veto cross-section graphs in which identifying each incoming external
    /// leg with its outgoing partner creates a tadpole that the unsewn graph
    /// lacks. `false` keeps them.
    pub sewn_tadpoles: bool,
    pub symmetrize_left_right: bool,
}
impl Cuts {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn with_cut_amplitude(mut self, v: CutAmplitude) -> Self {
        self.amplitude = v;
        self
    }
    pub fn with_blobs(mut self, v: impl Into<Range>) -> Self {
        self.blobs = v.into();
        self
    }
    pub fn with_spectators(mut self, v: impl Into<Range>) -> Self {
        self.spectators = v.into();
        self
    }
    pub fn with_sewn_tadpoles(mut self, v: bool) -> Self {
        self.sewn_tadpoles = v;
        self
    }
    pub fn with_symmetrize_left_right(mut self, v: bool) -> Self {
        self.symmetrize_left_right = v;
        self
    }
}
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct Symmetrize {
    pub initial: bool,
    pub final_state: bool,
    /// Include amplitude fermions and ghosts, the anticommuting legs, in the enabled
    /// external-state symmetry classes. Cross-section symmetry does not use it.
    pub external_fermions: bool,
    /// Amplitudes only, as on main: identify the symmetrized legs across the two states.
    /// External legs enter the graph as their incoming particle, so each symmetrized leg is
    /// interchangeable with every symmetrized leg entering as the same particle on either
    /// side: an outgoing gluon with an incoming one, an outgoing W- with an incoming W+. This
    /// is a crossing identification, not a symmetry of the amplitude at fixed kinematics; it
    /// keeps the sum of combinatorial graph weights. Generation requires both states to be
    /// symmetrized. Cross sections use [`Cuts::symmetrize_left_right`] instead.
    #[serde(default)]
    pub left_right: bool,
}
impl Symmetrize {
    pub const INITIAL: Self = Self {
        initial: true,
        final_state: false,
        external_fermions: false,
        left_right: false,
    };
    pub const FINAL: Self = Self {
        initial: false,
        final_state: true,
        external_fermions: false,
        left_right: false,
    };
    pub const EXTERNAL_FERMIONS: Self = Self {
        initial: false,
        final_state: false,
        external_fermions: true,
        left_right: false,
    };
    pub const LEFT_RIGHT: Self = Self {
        initial: false,
        final_state: false,
        external_fermions: false,
        left_right: true,
    };
}
impl BitOr for Symmetrize {
    type Output = Self;
    fn bitor(self, rhs: Self) -> Self {
        Self {
            initial: self.initial || rhs.initial,
            final_state: self.final_state || rhs.final_state,
            external_fermions: self.external_fermions || rhs.external_fermions,
            left_right: self.left_right || rhs.left_right,
        }
    }
}

type SkeletonCallback = Arc<dyn Fn(&GenerationSkeletonView<'_>) -> bool + Send + Sync + 'static>;
type DressingCallback = Arc<dyn Fn(&GenerationDressingView<'_>) -> bool + Send + Sync + 'static>;
type SelectionCallback = Arc<dyn Fn(&GenerationDiagramView<'_>) -> bool + Send + Sync + 'static>;
type DeferredDispatch = Arc<
    dyn Fn(Vec<batch::Request<ParticleId, ExternalLabel>>) -> ControlFlow<(), Vec<batch::Reply>>
        + Send
        + Sync
        + 'static,
>;
/// Persisted physical request. Callable hooks are deliberately omitted from serialization.
#[derive(Clone, Serialize, Deserialize)]
pub struct Request {
    pub(crate) process: Process,
    pub(crate) kind: GenerationType,
    pub(crate) loops: Loops,
    pub(crate) restrictions: Restrict,
    pub(crate) orders: Orders,
    pub(crate) topology: TopologyRules,
    pub(crate) cuts: Cuts,
    pub(crate) symmetrization: Symmetrize,
    #[serde(skip)]
    pub(crate) prune_skeletons: Option<SkeletonCallback>,
    #[serde(skip)]
    pub(crate) prune_dressings: Option<DressingCallback>,
    #[serde(skip)]
    pub(crate) class_dressings: bool,
    #[serde(skip)]
    pub(crate) select: Option<SelectionCallback>,
    #[serde(skip)]
    pub(crate) deferred_hooks: Option<(batch::HookMask, DeferredDispatch)>,
}
impl Request {
    fn new(process: Process, kind: GenerationType, loops: Loops) -> Self {
        Self {
            process,
            kind,
            loops,
            restrictions: Restrict::new(),
            orders: Orders::new(),
            topology: TopologyRules::default(),
            cuts: Cuts::new(),
            symmetrization: Symmetrize::default(),
            prune_skeletons: None,
            prune_dressings: None,
            class_dressings: false,
            select: None,
            deferred_hooks: None,
        }
    }
    pub fn amplitude(process: Process, loops: Loops) -> Self {
        Self::new(process, GenerationType::Amplitude, loops)
    }
    pub fn cross_section(process: Process, loops: Loops) -> Self {
        Self::new(process, GenerationType::CrossSection, loops)
    }
    pub fn process(&self) -> &Process {
        &self.process
    }
    pub fn kind(&self) -> GenerationType {
        self.kind
    }
    pub fn loops(&self) -> &Loops {
        &self.loops
    }
    pub fn orders(&self) -> &Orders {
        &self.orders
    }
    pub fn restrictions(&self) -> &Restrict {
        &self.restrictions
    }
    pub fn topology(&self) -> &TopologyRules {
        &self.topology
    }
    pub fn cuts(&self) -> &Cuts {
        &self.cuts
    }
    pub fn symmetrization(&self) -> Symmetrize {
        self.symmetrization
    }
    pub fn with_orders(mut self, v: Orders) -> Self {
        self.orders = self.orders.merge(v);
        self
    }
    pub fn with_restrict(mut self, v: Restrict) -> Self {
        self.restrictions = self.restrictions.merge(v);
        self
    }
    pub fn with_topology(mut self, v: TopologyRules) -> Self {
        self.topology = v;
        self
    }
    pub fn with_cuts(mut self, v: Cuts) -> Self {
        self.cuts = v;
        self
    }
    pub fn with_symmetrize(mut self, v: Symmetrize) -> Self {
        self.symmetrization = v;
        self
    }
    pub fn prune_skeletons(
        mut self,
        v: impl Fn(&GenerationSkeletonView<'_>) -> bool + Send + Sync + 'static,
    ) -> Self {
        self.prune_skeletons = Some(Arc::new(v));
        self
    }
    /// Register a hereditary particle predicate. States with unresolved class edges are
    /// skipped unless [`Self::with_class_dressings`] opts in; skipping only delays pruning.
    /// The hook still sees partial particle assignments and must keep undecided states.
    /// See [`Self::with_class_dressings`] for an example.
    pub fn prune_dressings(
        mut self,
        v: impl Fn(&GenerationDressingView<'_>) -> bool + Send + Sync + 'static,
    ) -> Self {
        self.prune_dressings = Some(Arc::new(v));
        self
    }
    /// Allow the dressing hook to inspect unresolved flavour classes (default: false).
    /// Rejection must be valid for every particle refinement. Applies to native and
    /// deferred hooks alike; this execution preference is not serialized.
    ///
    /// ```
    /// use feynkit_generator::{Loops, Process};
    /// let request = Process::new(["a"], ["a"])
    ///     .amplitude(Loops::total(1..=1))
    ///     .with_class_dressings(true)
    ///     .prune_dressings(|_| true);
    /// assert!(request.class_dressings());
    /// ```
    pub fn with_class_dressings(mut self, enabled: bool) -> Self {
        self.set_class_dressings(enabled);
        self
    }

    /// Update the class-state preference. See [`Self::with_class_dressings`].
    pub fn set_class_dressings(&mut self, enabled: bool) {
        self.class_dressings = enabled;
    }

    /// Whether dressing hooks opted into class states. See [`Self::with_class_dressings`].
    pub fn class_dressings(&self) -> bool {
        self.class_dressings
    }

    pub fn select(
        mut self,
        v: impl Fn(&GenerationDiagramView<'_>) -> bool + Send + Sync + 'static,
    ) -> Self {
        self.select = Some(Arc::new(v));
        self
    }
    #[doc(hidden)]
    pub fn deferred_hooks(
        mut self,
        mask: batch::HookMask,
        dispatch: impl Fn(
            Vec<batch::Request<ParticleId, ExternalLabel>>,
        ) -> ControlFlow<(), Vec<batch::Reply>>
        + Send
        + Sync
        + 'static,
    ) -> Self {
        self.deferred_hooks = Some((mask, Arc::new(dispatch)));
        self
    }
    /// Whether custom search hooks can remove individual symmetry partners.
    pub(crate) fn has_pruning_hooks(&self) -> bool {
        self.prune_skeletons.is_some()
            || self.prune_dressings.is_some()
            || self.select.is_some()
            || self
                .deferred_hooks
                .as_ref()
                .is_some_and(|(mask, _)| mask.skeletons || mask.dressings || mask.select)
    }

    /// Whether selection can remove diagrams within a complete covariant sector.
    /// Complete loop and coupling orders preserve the partner sum; restricting
    /// particles, vertices or topologies, bounding blobs and spectators, or a
    /// selection hook need not.
    pub fn may_filter_covariant_partners(&self) -> bool {
        let topology = &self.topology;
        self.restrictions != Restrict::default()
            || self.prune_skeletons.is_some()
            || self.prune_dressings.is_some()
            || self.select.is_some()
            || self.deferred_hooks.is_some()
            || topology.max_vertices.is_some()
            || topology.bridges != Bridges::Any
            || topology.self_energies.enabled()
            || topology.leg_insertions.enabled()
            || topology.tadpoles.enabled()
            || topology.snails.enabled()
            || topology.fermion_loops != Range::Unrestricted
            || topology.factorized_loops != Range::Unrestricted
            || self.cuts.blobs != Range::Unrestricted
            || self.cuts.spectators != Range::Unrestricted
            || self.cuts.sewn_tadpoles
    }
    /// Validate persisted semantics and model selectors without compiling a search plan.
    pub fn validate_in(&self, model: &Model) -> Result<(), GenerationError> {
        self.validate()?;
        self.process.validate_in(model)?;
        if self.kind == GenerationType::Amplitude && !self.orders.perturbative.is_empty() {
            return Err(GenerationError::InvalidRequest(
                "perturbative unresolved-cut orders require a cross section".into(),
            ));
        }
        self.restrictions.resolve(model)?;
        for name in self
            .orders
            .plain
            .keys()
            .chain(self.orders.squared.keys())
            .chain(self.orders.perturbative.keys())
            .chain(self.cuts.amplitude.orders.plain.keys())
        {
            model.order(name)?;
        }
        if let Some(order) = model.loop_counterterm_order()
            && self.orders.perturbative.contains_key(&order.name)
        {
            return Err(GenerationError::PerturbativeCountertermOrder {
                order: order.name.clone(),
            });
        }
        if !self.cuts.amplitude.orders.squared.is_empty()
            || !self.cuts.amplitude.orders.perturbative.is_empty()
        {
            return Err(GenerationError::InvalidRequest(
                "cut-amplitude orders accept plain bounds only".into(),
            ));
        }
        if self.kind == GenerationType::Amplitude && self.cuts != Cuts::default() {
            return Err(GenerationError::InvalidRequest(
                "physical cut options require a cross section".into(),
            ));
        }
        self.process
            .validate_covariant_cut_restrictions(model, &self.restrictions, self.kind)
    }
    /// Reject cross-section state requests that no Cutkosky cut can satisfy.
    ///
    /// Vacuum cross sections (no initial states) are generated without cut filtering, so a
    /// final state or a cut-amplitude filter would be silently ignored. Graph-scope ranges such
    /// as the blob and spectator ranges stay valid. With initial states, an empty final state
    /// matches only unresolved cut content, so perturbative orders must admit a particle.
    /// As on the stack, generation checks this, not request validation, so a request can
    /// still be parsed, named and stored.
    pub(crate) fn validate_cross_section_states(
        &self,
        model: &Model,
    ) -> Result<(), GenerationError> {
        if self.kind != GenerationType::CrossSection {
            return Ok(());
        }
        let empty_final_state = self
            .process
            .outgoing_alternatives()
            .iter()
            .all(Vec::is_empty);
        if self.process.incoming().is_empty() {
            if !empty_final_state {
                return Err(GenerationError::VacuumCrossSectionFinalState);
            }
            if self.cuts.amplitude != CutAmplitude::default() {
                return Err(GenerationError::VacuumCutAmplitudeFilters);
            }
        } else if empty_final_state
            && crate::generation::unresolved_cut_content(model, self)?.is_none_or(|unresolved| {
                unresolved.maximum_multiplicity == 0 || unresolved.particles.is_empty()
            })
        {
            return Err(GenerationError::EmptyCrossSectionFinalStates);
        }
        Ok(())
    }
    /// Reject amplitude left/right symmetrization unless both external states are
    /// symmetrized: it permutes legs across the two states, as on main. Like
    /// [`Self::validate_cross_section_states`], generation checks this, not request
    /// validation, so a one-sided request can still be parsed, named and stored.
    pub(crate) fn validate_amplitude_symmetrization(&self) -> Result<(), GenerationError> {
        let Symmetrize {
            initial,
            final_state,
            left_right,
            ..
        } = self.symmetrization;
        if self.kind == GenerationType::Amplitude && left_right && !(initial && final_state) {
            return Err(GenerationError::OneSidedLeftRightAmplitudeSymmetrization {
                initial,
                final_state,
            });
        }
        Ok(())
    }
    pub(crate) fn validate(&self) -> Result<(), GenerationError> {
        self.process.validate()?;
        let correct = matches!(
            (self.kind, &self.loops),
            (GenerationType::Amplitude, Loops::Total(_))
                | (GenerationType::CrossSection, Loops::Forward(_))
        );
        if !correct {
            return Err(GenerationError::InvalidRequest(
                "loop domain must be total for amplitudes and forward for cross sections".into(),
            ));
        }
        if self.loops.range().is_empty() {
            return Err(GenerationError::InvalidRequest(
                "loop range is empty".into(),
            ));
        }
        if self.kind == GenerationType::CrossSection && self.symmetrization.final_state {
            return Err(GenerationError::CrossSectionFinalStateSymmetrization);
        }
        if self.kind == GenerationType::CrossSection && self.symmetrization.left_right {
            return Err(GenerationError::InvalidRequest(
                "the amplitude left/right symmetrization requires an amplitude; cross sections \
                 use the left/right cut option"
                    .into(),
            ));
        }
        if self.kind == GenerationType::Amplitude && self.process.outgoing_alternatives().len() != 1
        {
            return Err(crate::ProcessError::MultipleAmplitudeFinalStates.into());
        }
        Ok(())
    }
}
impl fmt::Debug for Request {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Request")
            .field("process", &self.process)
            .field("kind", &self.kind)
            .field("loops", &self.loops)
            .field("restrictions", &self.restrictions)
            .field("orders", &self.orders)
            .field("topology", &self.topology)
            .field("cuts", &self.cuts)
            .field("symmetrization", &self.symmetrization)
            .field("prune_skeletons", &self.prune_skeletons.is_some())
            .field("prune_dressings", &self.prune_dressings.is_some())
            .field("class_dressings", &self.class_dressings)
            .field("select", &self.select.is_some())
            .finish()
    }
}
impl PartialEq for Request {
    fn eq(&self, other: &Self) -> bool {
        self.process == other.process
            && self.kind == other.kind
            && self.loops == other.loops
            && self.restrictions == other.restrictions
            && self.orders == other.orders
            && self.topology == other.topology
            && self.cuts == other.cuts
            && self.symmetrization == other.symmetrization
    }
}
impl Eq for Request {}
// Native field encoding deliberately excludes callable handles, including deferred transport.
impl bincode::Encode for Request {
    fn encode<E: bincode::enc::Encoder>(
        &self,
        e: &mut E,
    ) -> Result<(), bincode::error::EncodeError> {
        bincode::Encode::encode(
            &(
                &self.process,
                &self.kind,
                &self.loops,
                &self.restrictions,
                &self.orders,
                &self.topology,
                &self.cuts,
                &self.symmetrization,
            ),
            e,
        )
    }
}
impl<C> bincode::Decode<C> for Request {
    fn decode<D: bincode::de::Decoder<Context = C>>(
        d: &mut D,
    ) -> Result<Self, bincode::error::DecodeError> {
        let (process, kind, loops, restrictions, orders, topology, cuts, symmetrization) =
            bincode::Decode::decode(d)?;
        Ok(Self {
            process,
            kind,
            loops,
            restrictions,
            orders,
            topology,
            cuts,
            symmetrization,
            prune_skeletons: None,
            prune_dressings: None,
            class_dressings: false,
            select: None,
            deferred_hooks: None,
        })
    }
}
impl_borrow_decode!(Request);

/// Explicit naming demand; iteration and compact generation never introduce names.
#[derive(
    Debug,
    Clone,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum Naming {
    #[default]
    None,
    Named {
        prefix: String,
    },
}
impl Naming {
    pub fn prefix(prefix: impl Into<String>) -> Self {
        Self::Named {
            prefix: prefix.into(),
        }
    }
    pub fn named() -> Self {
        Self::prefix("GL")
    }
    /// The name of diagram `index` of `count`: the prefix and the zero-padded index.
    pub(crate) fn name(&self, index: usize, count: usize) -> Option<String> {
        match self {
            Self::None => None,
            Self::Named { prefix } => {
                let width = count.saturating_sub(1).to_string().len();
                Some(format!("{prefix}{index:0width$}"))
            }
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NumeratorOptions {
    pub prefactor: Atom,
    pub projector: Option<Atom>,
    pub naming: Naming,
    pub filter_zero_color: bool,
    pub loop_momentum_bases: BTreeMap<DiagramId, Vec<EdgeId>>,
    pub named_loop_momentum_bases: BTreeMap<String, Vec<EdgeId>>,
}
impl Default for NumeratorOptions {
    fn default() -> Self {
        Self {
            prefactor: Atom::one(),
            projector: None,
            naming: Naming::None,
            filter_zero_color: false,
            loop_momentum_bases: BTreeMap::new(),
            named_loop_momentum_bases: BTreeMap::new(),
        }
    }
}
impl NumeratorOptions {
    pub fn with_prefactor(mut self, v: Atom) -> Self {
        self.prefactor = v;
        self
    }
    /// Override the automatically generated external-state projector.
    ///
    /// Passing `1` explicitly disables external wavefunctions; leaving the
    /// option unset generates the physical wavefunction for every external leg.
    /// Wavefunction, momentum and represented index owners refer to process
    /// external-leg labels; local tensor slots use the native one-based UFO frame.
    pub fn with_projector(mut self, v: Atom) -> Self {
        self.projector = Some(v);
        self
    }
    pub fn with_naming(mut self, v: Naming) -> Self {
        self.naming = v;
        self
    }
    /// Remove exact zeros during numerator construction, after any routed selection.
    /// A matched name, pin or forced cut can consequently produce an empty built set.
    /// See [`crate::DiagramSet::route`] for selecting before construction.
    pub fn with_zero_color_filter(mut self, v: bool) -> Self {
        self.filter_zero_color = v;
        self
    }
    pub fn with_loop_momentum_basis(
        mut self,
        id: DiagramId,
        edges: impl IntoIterator<Item = EdgeId>,
    ) -> Self {
        self.loop_momentum_bases
            .insert(id, edges.into_iter().collect());
        self
    }
    /// Assign a basis by canonical name, optionally pinned to a finalized DiagramId prefix.
    /// For example, `GL06@838dac0d` fails if that name now denotes another edge frame.
    /// Complete builds reject unknown and ambiguous keys. Interrupted builds retain valid
    /// bases for built diagrams and defer keys whose source was not built.
    ///
    /// ```
    /// use feynkit_generator::{Naming, NumeratorOptions};
    /// use feynkit_graph::EdgeId;
    /// let options = NumeratorOptions::default().with_naming(Naming::named())
    ///     .with_named_loop_momentum_basis("GL06@838dac0d", [EdgeId(2)]);
    /// ```
    pub fn with_named_loop_momentum_basis(
        mut self,
        name: impl Into<String>,
        edges: impl IntoIterator<Item = EdgeId>,
    ) -> Self {
        self.named_loop_momentum_bases
            .insert(name.into(), edges.into_iter().collect());
        self
    }
}
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Selection {
    pub selected_diagram_ids: Option<BTreeSet<DiagramId>>,
    pub selected_diagram_names: Option<BTreeSet<String>>,
    pub vetoed_diagram_ids: BTreeSet<DiagramId>,
    pub vetoed_diagram_names: BTreeSet<String>,
    pub forced_cuts: Vec<BTreeSet<EdgeId>>,
}
impl Selection {
    pub fn new() -> Self {
        Self::default()
    }
    /// Select canonical names, accepting `name@DiagramId-prefix` pins.
    /// Complete sets reject unknown names or pins; moved pins report the current name of the
    /// requested diagram. Incomplete sets defer missing keys and remain incomplete after
    /// selection. An empty list explicitly selects nothing.
    ///
    /// ```
    /// use feynkit_generator::Selection;
    /// let selection = Selection::new().select_names(["GL06@838dac0d"]);
    /// ```
    pub fn select_names<S: Into<String>>(mut self, v: impl IntoIterator<Item = S>) -> Self {
        self.selected_diagram_names = Some(v.into_iter().map(Into::into).collect());
        self
    }
    pub fn select_ids(mut self, v: impl IntoIterator<Item = DiagramId>) -> Self {
        self.selected_diagram_ids = Some(v.into_iter().collect());
        self
    }
    pub fn veto_names<S: Into<String>>(mut self, v: impl IntoIterator<Item = S>) -> Self {
        self.vetoed_diagram_names
            .extend(v.into_iter().map(Into::into));
        self
    }
    pub fn veto_ids(mut self, v: impl IntoIterator<Item = DiagramId>) -> Self {
        self.vetoed_diagram_ids.extend(v);
        self
    }
    pub fn with_forced_cuts<I, C>(mut self, v: I) -> Self
    where
        I: IntoIterator<Item = C>,
        C: IntoIterator<Item = EdgeId>,
    {
        self.forced_cuts = v.into_iter().map(|cut| cut.into_iter().collect()).collect();
        self
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Stage {
    Skeletons,
    Dressing,
    Prepare,
    Routing,
    Numerators,
    Selection,
    ZeroColor,
    GroupingPreparation,
    GroupingSamples,
    GroupingComparison,
    Grouping,
    Done,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GenerationProgress {
    pub stage: Stage,
    pub completed: BigUint,
    pub total: Option<BigUint>,
    pub zero_numerator_count: BigUint,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenerationControl {
    Continue,
    Cancel,
}
#[derive(Debug, Clone, Default)]
pub struct CancellationToken(Arc<AtomicBool>);
impl CancellationToken {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Release)
    }
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Acquire)
    }
}
type ProgressCallback =
    Arc<dyn Fn(GenerationProgress) -> GenerationControl + Send + Sync + 'static>;
type CancellationCheck = Arc<dyn Fn() -> bool + Send + Sync + 'static>;

#[cfg(not(target_arch = "wasm32"))]
#[derive(Debug, Default)]
struct RunPool {
    initialized: OnceLock<Result<ThreadPool, Arc<ThreadPoolBuildError>>>,
    active: AtomicBool,
}

#[cfg(not(target_arch = "wasm32"))]
#[derive(Debug)]
struct PoolUse<'a>(&'a AtomicBool);

#[cfg(not(target_arch = "wasm32"))]
impl Drop for PoolUse<'_> {
    fn drop(&mut self) {
        self.0.store(false, Ordering::Release);
    }
}

/// Execution state is never serialized. Clones share cancellation and a lazy worker pool.
/// Native workers live until the last sharing Run is dropped; stages finish before returning.
/// Worker re-entry and overlapping external calls use separate temporary pools, so nested
/// executions do not depend on workers waiting for the outer callback to finish.
/// Shared-pool initialization errors are cached: use a fresh Run to retry resource exhaustion.
#[derive(Clone)]
pub struct Run {
    pub(crate) classes: Classes,
    pub(crate) threads: Option<usize>,
    #[cfg(not(target_arch = "wasm32"))]
    pool: Arc<RunPool>,
    pub(crate) parallel: bool,
    pub(crate) check_heredity: bool,
    pub(crate) cancellation: CancellationToken,
    pub(crate) cancellation_check: Option<CancellationCheck>,
    pub(crate) progress: Option<ProgressCallback>,
}
impl Default for Run {
    fn default() -> Self {
        Self {
            classes: Classes::Auto,
            threads: None,
            #[cfg(not(target_arch = "wasm32"))]
            pool: Arc::default(),
            parallel: true,
            check_heredity: false,
            cancellation: CancellationToken::new(),
            cancellation_check: None,
            progress: None,
        }
    }
}
impl fmt::Debug for Run {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Run")
            .field("classes", &self.classes)
            .field("threads", &self.threads)
            .field("parallel", &self.parallel)
            .field("check_heredity", &self.check_heredity)
            .field("cancelled", &self.cancellation.is_cancelled())
            .finish()
    }
}
impl Run {
    /// Run `work` in a pool of the requested threads, or on the caller for a single thread.
    pub(crate) fn in_pool<T: Send>(
        &self,
        work: impl FnOnce() -> T + Send,
    ) -> Result<T, GenerationError> {
        if self.threads == Some(0) {
            return Err(GenerationError::InvalidThreadCount(0));
        }
        #[cfg(not(target_arch = "wasm32"))]
        if self.threads != Some(1) {
            let pool = self
                .pool
                .initialized
                .get_or_init(|| self.build_pool().map_err(Arc::new))
                .as_ref()
                .map_err(|error| GenerationError::ThreadPool(Arc::clone(error)))?;
            if pool.current_thread_index().is_some() {
                // Other workers may be waiting for this worker's progress callback. A
                // nested execution must not depend on those occupied workers, for example
                // when its own callback broadcasts to every worker in its pool.
                return Ok(self.build_pool()?.install(work));
            }
            // A deferred callback runs outside Rayon while its coordinator waits inside it.
            // Queueing another external execution on that occupied pool can exhaust its
            // workers. Preserve independent pools for overlapping calls; only idle reuse
            // is needed to avoid rebuilding the pool between successive stages.
            if self
                .pool
                .active
                .compare_exchange(false, true, Ordering::Acquire, Ordering::Relaxed)
                .is_err()
            {
                return Ok(self.build_pool()?.install(work));
            }
            let _usage = PoolUse(&self.pool.active);
            return Ok(pool.install(work));
        }
        Ok(work())
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn build_pool(&self) -> Result<ThreadPool, ThreadPoolBuildError> {
        let mut builder = ThreadPoolBuilder::new();
        if let Some(threads) = self.threads {
            builder = builder.num_threads(threads);
        }
        builder.build()
    }

    /// Choose flavour-class refinement for this execution; it is not persisted in a request.
    /// The default remains [`Classes::Auto`].
    ///
    /// ```
    /// use feynkit_generator::{Classes, Run};
    /// let run = Run::default().classes(Classes::None);
    /// ```
    pub fn classes(mut self, classes: Classes) -> Self {
        self.classes = classes;
        self
    }
    /// Set the generation thread count. One runs serially on the calling thread,
    /// including numerator preparation and grouping, without creating a Rayon pool.
    /// Unchanged counts preserve the shared pool; changing the count detaches this Run.
    ///
    /// ```
    /// use feynkit_generator::Run;
    /// let run = Run::default().threads(8);
    /// let same_pool = run.clone().threads(8);
    /// let serial = run.clone().threads(1);
    /// ```
    pub fn threads(mut self, v: usize) -> Self {
        #[cfg(not(target_arch = "wasm32"))]
        if self.threads != Some(v) {
            self.pool = Arc::default();
        }
        self.threads = Some(v);
        self
    }
    pub fn parallel(mut self, v: bool) -> Self {
        self.parallel = v;
        self
    }
    pub fn check_heredity(mut self, v: bool) -> Self {
        self.check_heredity = v;
        self
    }
    pub fn cancellation(&self) -> &CancellationToken {
        &self.cancellation
    }
    pub fn cancellation_token(mut self, v: CancellationToken) -> Self {
        self.cancellation = v;
        self
    }
    pub fn cancellation_check(mut self, v: impl Fn() -> bool + Send + Sync + 'static) -> Self {
        self.cancellation_check = Some(Arc::new(v));
        self
    }
    pub fn progress(
        mut self,
        v: impl Fn(GenerationProgress) -> GenerationControl + Send + Sync + 'static,
    ) -> Self {
        self.progress = Some(Arc::new(v));
        self
    }
    /// Controls for a stage inside a composed operation: identical to this Run, except that
    /// the stage's terminal [`Stage::Done`] is withheld from the progress callback. The
    /// composed operation reports a single terminal notification from its last stage, so an
    /// intermediate Done can neither finish a caller's display nor cancel the next stage.
    pub(crate) fn intermediate_stage(&self) -> Self {
        match &self.progress {
            Some(callback) => {
                let callback = Arc::clone(callback);
                self.clone().progress(move |progress| {
                    if progress.stage == Stage::Done {
                        GenerationControl::Continue
                    } else {
                        callback(progress)
                    }
                })
            }
            None => self.clone(),
        }
    }
    /// Whether a progress callback observes this run, so building a report is worthwhile.
    pub(crate) fn has_progress(&self) -> bool {
        self.progress.is_some()
    }
    pub fn cancellation_requested(&self) -> bool {
        if !self.cancellation.is_cancelled()
            && self.cancellation_check.as_ref().is_some_and(|v| v())
        {
            self.cancellation.cancel()
        }
        self.cancellation.is_cancelled()
    }
    pub(crate) fn report_progress(
        &self,
        stage: Stage,
        completed: impl Into<BigUint>,
        total: Option<usize>,
    ) {
        self.report_progress_with_zero_count(stage, completed, total, 0usize)
    }
    pub(crate) fn report_progress_with_zero_count(
        &self,
        stage: Stage,
        completed: impl Into<BigUint>,
        total: Option<usize>,
        zero: impl Into<BigUint>,
    ) {
        if self.progress.as_ref().is_some_and(|cb| {
            cb(GenerationProgress {
                stage,
                completed: completed.into(),
                total: total.map(Into::into),
                zero_numerator_count: zero.into(),
            }) == GenerationControl::Cancel
        }) {
            self.cancellation.cancel()
        }
    }
}

impl bincode::Encode for Selection {
    fn encode<E: bincode::enc::Encoder>(
        &self,
        e: &mut E,
    ) -> Result<(), bincode::error::EncodeError> {
        let selected = self
            .selected_diagram_ids
            .as_ref()
            .map(|s| s.iter().map(|i| i.0).collect::<BTreeSet<_>>());
        let vetoed = self
            .vetoed_diagram_ids
            .iter()
            .map(|i| i.0)
            .collect::<BTreeSet<_>>();
        let cuts = self
            .forced_cuts
            .iter()
            .map(|s| s.iter().map(|i| i.0).collect::<BTreeSet<_>>())
            .collect::<Vec<_>>();
        bincode::Encode::encode(
            &(
                selected,
                &self.selected_diagram_names,
                vetoed,
                &self.vetoed_diagram_names,
                cuts,
            ),
            e,
        )
    }
}
impl<C> bincode::Decode<C> for Selection {
    fn decode<D: bincode::de::Decoder<Context = C>>(
        d: &mut D,
    ) -> Result<Self, bincode::error::DecodeError> {
        let (selected, selected_diagram_names, vetoed, vetoed_diagram_names, cuts): (
            Option<BTreeSet<u128>>,
            _,
            BTreeSet<u128>,
            _,
            Vec<BTreeSet<usize>>,
        ) = bincode::Decode::decode(d)?;
        Ok(Self {
            selected_diagram_ids: selected.map(|s| s.into_iter().map(DiagramId).collect()),
            selected_diagram_names,
            vetoed_diagram_ids: vetoed.into_iter().map(DiagramId).collect(),
            vetoed_diagram_names,
            forced_cuts: cuts
                .into_iter()
                .map(|s| s.into_iter().map(EdgeId).collect())
                .collect(),
        })
    }
}
impl_borrow_decode!(Selection);

#[derive(Serialize, Deserialize, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
struct NumeratorData {
    prefactor: String,
    projector: Option<String>,
    naming: Naming,
    filter_zero_color: bool,
    loop_momentum_bases: BTreeMap<u128, Vec<usize>>,
    named_loop_momentum_bases: BTreeMap<String, Vec<usize>>,
}
impl From<&NumeratorOptions> for NumeratorData {
    fn from(v: &NumeratorOptions) -> Self {
        Self {
            prefactor: v.prefactor.to_canonical_string(),
            projector: v.projector.as_ref().map(AtomCore::to_canonical_string),
            naming: v.naming.clone(),
            filter_zero_color: v.filter_zero_color,
            loop_momentum_bases: v
                .loop_momentum_bases
                .iter()
                .map(|(id, edges)| (id.0, edges.iter().map(|e| e.0).collect()))
                .collect(),
            named_loop_momentum_bases: v
                .named_loop_momentum_bases
                .iter()
                .map(|(name, edges)| (name.clone(), edges.iter().map(|e| e.0).collect()))
                .collect(),
        }
    }
}
impl TryFrom<NumeratorData> for NumeratorOptions {
    type Error = String;
    fn try_from(v: NumeratorData) -> Result<Self, Self::Error> {
        let parse = |text: &str| {
            symbols::parse_expression(text, "feynkit_generation_options", None)
                .map_err(|e| e.to_string())
        };
        Ok(Self {
            prefactor: parse(&v.prefactor)?,
            projector: v.projector.as_deref().map(parse).transpose()?,
            naming: v.naming,
            filter_zero_color: v.filter_zero_color,
            loop_momentum_bases: v
                .loop_momentum_bases
                .into_iter()
                .map(|(id, edges)| (DiagramId(id), edges.into_iter().map(EdgeId).collect()))
                .collect(),
            named_loop_momentum_bases: v
                .named_loop_momentum_bases
                .into_iter()
                .map(|(name, edges)| (name, edges.into_iter().map(EdgeId).collect()))
                .collect(),
        })
    }
}
impl Serialize for NumeratorOptions {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        NumeratorData::from(self).serialize(s)
    }
}
impl<'de> Deserialize<'de> for NumeratorOptions {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        NumeratorData::deserialize(d)?
            .try_into()
            .map_err(serde::de::Error::custom)
    }
}
impl bincode::Encode for NumeratorOptions {
    fn encode<E: bincode::enc::Encoder>(
        &self,
        e: &mut E,
    ) -> Result<(), bincode::error::EncodeError> {
        bincode::Encode::encode(&NumeratorData::from(self), e)
    }
}
impl<C> bincode::Decode<C> for NumeratorOptions {
    fn decode<D: bincode::de::Decoder<Context = C>>(
        d: &mut D,
    ) -> Result<Self, bincode::error::DecodeError> {
        NumeratorData::decode(d)?
            .try_into()
            .map_err(bincode::error::DecodeError::OtherString)
    }
}
impl_borrow_decode!(NumeratorOptions);

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(not(target_arch = "wasm32"))]
    use std::io::{Error as IoError, ErrorKind};
    #[cfg(not(target_arch = "wasm32"))]
    use std::sync::mpsc;
    #[cfg(not(target_arch = "wasm32"))]
    use std::thread;
    #[cfg(not(target_arch = "wasm32"))]
    use std::time::Duration;
    use symbolica::parse;
    use symbolica::parser::ParseSettings;

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn run_pool_is_shared_before_and_after_initialization_and_detaches_on_resize() {
        let run = Run::default().threads(2);
        let cloned = run.clone().threads(2);
        assert!(Arc::ptr_eq(&run.pool, &cloned.pool));
        thread::scope(|scope| {
            let first = scope.spawn(|| run.in_pool(rayon::current_num_threads).unwrap());
            let second = scope.spawn(|| cloned.in_pool(rayon::current_num_threads).unwrap());
            assert_eq!(first.join().unwrap(), 2);
            assert_eq!(second.join().unwrap(), 2);
        });
        assert!(Arc::ptr_eq(&run.pool, &run.clone().pool));
        let resized = cloned.threads(3);
        assert!(!Arc::ptr_eq(&run.pool, &resized.pool));
        assert_eq!(resized.in_pool(rayon::current_num_threads).unwrap(), 3);
        assert_eq!(run.in_pool(rayon::current_num_threads).unwrap(), 2);
        let weak = Arc::downgrade(&resized.pool);
        drop(resized);
        assert!(weak.upgrade().is_none());
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn run_pool_callbacks_can_reenter_and_cancel_shared_run() {
        let run = Run::default().threads(2);
        let nested = run.clone();
        let run = run.progress(move |_| {
            assert_eq!(nested.in_pool(rayon::current_num_threads).unwrap(), 2);
            GenerationControl::Cancel
        });
        run.in_pool(|| run.report_progress(Stage::Selection, 0usize, None))
            .unwrap();
        assert!(run.cancellation_requested());
        assert_eq!(run.in_pool(|| run.in_pool(|| 42).unwrap()).unwrap(), 42);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn run_pool_worker_reentry_does_not_depend_on_occupied_siblings() {
        let run = Run::default().threads(2);
        let nested = run.clone();
        let timeout = Duration::from_secs(5);
        let (started, ready) = mpsc::channel();
        let (release, reply) = mpsc::channel();
        let (released, sibling_completed) = run
            .in_pool(move || {
                rayon::join(
                    move || {
                        ready.recv_timeout(timeout).unwrap();
                        // Model a callback starting nested work while its sibling waits
                        // for that callback. Broadcasting on the outer pool would wait
                        // for the sibling until its bounded receive times out.
                        let workers = nested
                            .in_pool(|| rayon::broadcast(|_| thread::current().id()))
                            .unwrap();
                        assert_eq!(workers.len(), 2);
                        release.send(()).is_ok()
                    },
                    move || {
                        started.send(()).unwrap();
                        reply.recv_timeout(timeout).is_ok()
                    },
                )
            })
            .unwrap();
        assert!(
            sibling_completed,
            "nested execution waited for the occupied sibling"
        );
        assert!(released, "nested execution did not release its sibling");
        assert_eq!(run.in_pool(rayon::current_num_threads).unwrap(), 2);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn run_pool_external_callbacks_do_not_exhaust_shared_workers() {
        let run = Run::default().threads(2);
        let timeout = Duration::from_secs(5);
        let (outer_started, outer_ready) = mpsc::channel();
        let (outer_reply, outer_response) = mpsc::channel();
        let (nested_started, nested_ready) = mpsc::channel();
        let (nested_reply, nested_response) = mpsc::channel();
        thread::scope(|scope| {
            let outer_run = &run;
            let outer = scope.spawn(move || {
                outer_run
                    .in_pool(move || {
                        outer_started.send(()).unwrap();
                        outer_response.recv_timeout(timeout).is_ok()
                    })
                    .unwrap()
            });
            outer_ready.recv_timeout(timeout).unwrap();
            let nested_run = &run;
            let nested = scope.spawn(move || {
                nested_run
                    .in_pool(move || {
                        nested_started.send(()).unwrap();
                        nested_response.recv_timeout(timeout).is_ok()
                    })
                    .unwrap()
            });
            nested_ready.recv_timeout(timeout).unwrap();
            // Model the Python dispatcher: two coordinators await callbacks on external
            // threads, and the innermost callback starts another execution of the same Run.
            assert_eq!(run.in_pool(|| 42).unwrap(), 42);
            let replied_to_nested = nested_reply.send(()).is_ok();
            let replied_to_outer = outer_reply.send(()).is_ok();
            assert!(nested.join().unwrap(), "nested callback timed out");
            assert!(outer.join().unwrap(), "outer callback timed out");
            assert!(replied_to_nested && replied_to_outer);
        });
        assert!(!run.pool.active.load(Ordering::Acquire));
        assert_eq!(run.in_pool(rayon::current_num_threads).unwrap(), 2);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn run_pool_serial_and_invalid_counts_do_not_initialize_workers() {
        let run = Run::default().threads(1);
        assert_eq!(
            run.in_pool(|| thread::current().id()).unwrap(),
            thread::current().id()
        );
        assert!(run.pool.initialized.get().is_none());
        let run = run.threads(0);
        assert!(matches!(
            run.in_pool(|| panic!("invalid count ran work")),
            Err(GenerationError::InvalidThreadCount(0))
        ));
        assert!(run.pool.initialized.get().is_none());
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn run_pool_initialization_failure_is_shared_and_preserves_source() {
        let error = ThreadPoolBuilder::new()
            .num_threads(2)
            .spawn_handler(|_| Err(IoError::new(ErrorKind::WouldBlock, "worker unavailable")))
            .build()
            .unwrap_err();
        let run = Run::default().threads(2);
        let GenerationError::ThreadPool(error) = GenerationError::from(error) else {
            panic!("expected converted pool error");
        };
        run.pool.initialized.set(Err(error)).unwrap();
        let cloned = run.clone();
        let Err(GenerationError::ThreadPool(first)) =
            run.in_pool(|| panic!("failed pool ran work"))
        else {
            panic!("expected pool error");
        };
        let Err(GenerationError::ThreadPool(second)) = cloned.in_pool(|| ()) else {
            panic!("expected cached pool error");
        };
        assert!(Arc::ptr_eq(&first, &second));
        assert!(first.to_string().contains("worker unavailable"));
        assert!(cloned.threads(3).pool.initialized.get().is_none());
    }

    fn model() -> Model {
        Model::from_json(include_str!(
            "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
        ))
        .unwrap()
    }
    #[test]
    fn grouped_bounds_and_restrictions_intersect_after_alias_resolution() {
        let model = model();
        let id = model.particle_id("scalar_0").unwrap();
        let restriction = Restrict::new()
            .only_particles(["scalar_0"])
            .merge(Restrict::new().only_particles([ParticleSelector::by_id(&model, id).unwrap()]));
        assert!(restriction.resolve(&model).unwrap().particle(id));
        assert!(
            !restriction
                .merge(Restrict::new().exclude_particles([1000i64]))
                .resolve(&model)
                .unwrap()
                .particle(id)
        );
        assert!(
            !Restrict::new()
                .only_particles(std::iter::empty::<&str>())
                .resolve(&model)
                .unwrap()
                .particle(id)
        );
        let orders = Orders::new()
            .min("QCD", 3)
            .merge(Orders::new().max("QCD", 1));
        assert!(orders.plain["QCD"].is_empty());
        assert!(Range::Unrestricted.contains(usize::MAX));
    }
    #[test]
    fn persisted_request_and_build_options_drop_execution_hooks_only() {
        let request = Process::new(["scalar_0"], ["scalar_0"])
            .amplitude(Loops::total(0..=2))
            .with_restrict(Restrict::new().only_vertices(["V_3_SCALAR_000"]))
            .with_topology(TopologyRules::default().with_bridges(Bridges::OnePIInLoops))
            .prune_skeletons(|_| true)
            .prune_dressings(|_| true)
            .with_class_dressings(true)
            .select(|_| false);
        let decoded: Request =
            serde_json::from_str(&serde_json::to_string(&request).unwrap()).unwrap();
        assert_eq!(decoded, request);
        assert!(decoded.prune_skeletons.is_none() && decoded.select.is_none());
        assert!(decoded.prune_dressings.is_none() && !decoded.class_dressings());
        assert!(
            serde_json::to_value(&request)
                .unwrap()
                .get("classes")
                .is_none()
        );
        let encoded = bincode::encode_to_vec(&request, bincode::config::standard()).unwrap();
        let (decoded, n): (Request, usize) =
            bincode::decode_from_slice(&encoded, bincode::config::standard()).unwrap();
        assert_eq!(n, encoded.len());
        assert_eq!(decoded, request);
        assert!(decoded.prune_skeletons.is_none());
        assert!(decoded.prune_dressings.is_none() && !decoded.class_dressings());
        let atom = Atom::parse("(x+y)^3", "P7_wire", ParseSettings::default()).unwrap();
        let options = NumeratorOptions::default()
            .with_prefactor(atom.clone())
            .with_projector(atom)
            .with_naming(Naming::named())
            .with_loop_momentum_basis(DiagramId(u128::MAX), [EdgeId(9)]);
        let bytes = bincode::encode_to_vec(&options, bincode::config::standard()).unwrap();
        let (decoded, n): (NumeratorOptions, usize) =
            bincode::decode_from_slice(&bytes, bincode::config::standard()).unwrap();
        assert_eq!(n, bytes.len());
        assert_eq!(decoded, options);
        let decoded: NumeratorOptions =
            serde_json::from_str(&serde_json::to_string(&options).unwrap()).unwrap();
        assert_eq!(decoded, options);
    }

    #[test]
    fn numerator_options_parse_graph_heads_in_symbolic_inputs() {
        let mut input = serde_json::to_value(NumeratorOptions::default()).unwrap();
        input["prefactor"] = "weight * Q(1)".into();
        input["projector"] = "P(0) + experiment::P(0)".into();
        let options: NumeratorOptions = serde_json::from_value(input).unwrap();

        assert_eq!(
            options.prefactor,
            parse!("feynkit_generation_options::weight")
                * feynkit_kinematics::symbols::momentum().call(1),
        );
        assert_eq!(
            options.projector,
            Some(
                feynkit_kinematics::symbols::external_momentum().call(0)
                    + parse!("experiment::P(0)")
            ),
        );
    }
    #[test]
    fn covariant_partner_diagnostic_distinguishes_orders_from_subsets() {
        let complete = Process::new(["scalar_0"], ["scalar_0"])
            .cross_section(Loops::forward(0..=2))
            .with_orders(Orders::new().max("QCD", 2))
            .with_restrict(Restrict::new().exclude_particles(std::iter::empty::<&str>()))
            .with_topology(TopologyRules::new().with_self_energies(Veto::default()));
        assert!(!complete.may_filter_covariant_partners());
        for filtered in [
            complete
                .clone()
                .with_restrict(Restrict::new().only_vertices(std::iter::empty::<&str>())),
            complete
                .clone()
                .with_topology(TopologyRules::new().with_self_energies(Veto::all())),
            complete
                .clone()
                .with_topology(TopologyRules::new().with_max_vertices(3)),
            complete.clone().with_cuts(Cuts::new().with_blobs(1..=1)),
            complete.clone().select(|_| true),
        ] {
            assert!(filtered.may_filter_covariant_partners());
        }
    }
    #[test]
    fn one_pi_preset_only_forbids_bridges() {
        // Snails, self-loops and the redundant leg vetoes stay at their defaults.
        assert_eq!(
            TopologyRules::one_pi(),
            TopologyRules::default().with_bridges(Bridges::OnePI)
        );
    }
    #[test]
    fn qgraf_options_map_onto_topology_rules() {
        assert_eq!(
            TopologyRules::from_qgraf([]).unwrap(),
            TopologyRules::default()
        );
        for (option, expected) in [
            ("onepi", TopologyRules::one_pi()),
            (
                "onshell",
                TopologyRules::default().with_leg_insertions(Veto::all()),
            ),
            (
                "notadpole",
                TopologyRules::default().with_tadpoles(Veto::all()),
            ),
            // QGRAF's snails include the tadpoles
            (
                "nosnail",
                TopologyRules::default()
                    .with_snails(Veto::all())
                    .with_tadpoles(Veto::all()),
            ),
        ] {
            assert_eq!(TopologyRules::from_qgraf([option]).unwrap(), expected);
            // Repeating an option has no further effect.
            assert_eq!(
                TopologyRules::from_qgraf([option, option]).unwrap(),
                expected
            );
        }
        // QGRAF's usual amputated selection vetoes every leg insertion, not only the
        // self-energy insertions of the GammaLoop amputated preset; the options commute.
        let amputated = ["onshell", "notadpole", "nosnail"];
        let leg_amputated = TopologyRules::default()
            .with_leg_insertions(Veto::all())
            .with_tadpoles(Veto::all())
            .with_snails(Veto::all());
        assert_eq!(TopologyRules::from_qgraf(amputated).unwrap(), leg_amputated);
        assert_eq!(
            TopologyRules::from_qgraf(["nosnail", "onshell"]).unwrap(),
            leg_amputated
        );
        assert_eq!(
            TopologyRules::amputated().self_energies,
            Veto::all(),
            "the GammaLoop preset keeps its self-energy veto"
        );
        assert_eq!(TopologyRules::amputated().leg_insertions, Veto::default());
        let combined = TopologyRules::from_qgraf(["onepi", "nosnail"]).unwrap();
        assert_eq!(
            combined,
            TopologyRules::one_pi()
                .with_snails(Veto::all())
                .with_tadpoles(Veto::all())
        );
        assert_eq!(
            TopologyRules::from_qgraf(["nosnail", "onepi"]).unwrap(),
            combined
        );
        assert_eq!(
            TopologyRules::from_qgraf(TopologyRules::QGRAF_OPTIONS.iter().copied()).unwrap(),
            leg_amputated.with_bridges(Bridges::OnePI)
        );
    }
    #[test]
    fn qgraf_options_and_amputation_vetoes_extend_existing_rules() {
        let base = TopologyRules::default()
            .with_bridges(Bridges::AtMost(1))
            .with_self_loops(false)
            .with_max_vertices(5)
            .with_fermion_loops(Range::exact(0));
        // Options set only their own fields; everything else keeps the base value.
        let merged = base.clone().with_qgraf(["nosnail"]).unwrap();
        assert_eq!(
            merged,
            base.clone()
                .with_snails(Veto::all())
                .with_tadpoles(Veto::all())
        );
        assert_eq!(
            base.clone().with_qgraf(["onshell"]).unwrap(),
            base.clone().with_leg_insertions(Veto::all())
        );
        assert_eq!(
            base.clone().with_qgraf(["onepi"]).unwrap(),
            base.clone().with_bridges(Bridges::OnePI)
        );
        assert_eq!(base.clone().with_qgraf([]).unwrap(), base);
        assert!(matches!(
            base.clone().with_qgraf(["onepi", "floop"]),
            Err(GenerationError::UnsupportedQgrafOption { .. })
        ));
        let amputated = base.clone().with_amputated_vetoes();
        assert_eq!(
            amputated,
            base.with_self_energies(Veto::all())
                .with_tadpoles(Veto::all())
                .with_snails(Veto::all())
        );
        assert_eq!(
            amputated
                .clone()
                .with_qgraf(["notadpole", "nosnail"])
                .unwrap(),
            amputated
        );
        assert_eq!(
            amputated.clone().with_qgraf(["onshell"]).unwrap(),
            amputated.with_leg_insertions(Veto::all())
        );
    }
    #[test]
    fn qgraf_options_without_topology_rules_explain_the_alternative() {
        // The options QGRAF 3.6.10 accepts without a topology-rule equivalent.
        for (option, hint) in [
            ("nosigma", "internal two-point subgraphs"),
            ("sigma", "internal propagator"),
            ("onepr", "select hook"),
            ("offshell", "select hook"),
            ("tadpole", "select hook"),
            ("snail", "select hook"),
            ("floop", "odd number of vertices"),
            ("notfloop", "select hook"),
            ("simple", "graph property"),
            ("notsimple", "graph property"),
            ("bipart", "graph property"),
            ("nonbipart", "graph property"),
            ("cycli", "graph property"),
            ("cyclr", "graph property"),
            ("topol", "request.generate().skeletons"),
        ] {
            // A rejected option fails the whole translation, wherever it appears.
            let error = TopologyRules::from_qgraf(["onepi", option]).unwrap_err();
            assert!(
                matches!(
                    &error,
                    GenerationError::UnsupportedQgrafOption { option: rejected, .. }
                        if rejected == option
                ),
                "{option}: {error:?}"
            );
            let message = error.to_string();
            assert!(
                message.contains(&format!("QGRAF option '{option}'")) && message.contains(hint),
                "{option}: {message}"
            );
        }
        let nosigma = TopologyRules::from_qgraf(["nosigma"])
            .unwrap_err()
            .to_string();
        assert!(
            nosigma.contains("external legs and on internal propagators")
                && nosigma.contains("leg_insertions")
                && nosigma.contains("'onshell'"),
            "{nosigma}"
        );
        let floop = TopologyRules::from_qgraf(["floop"])
            .unwrap_err()
            .to_string();
        assert!(floop.contains("Furry") && floop.contains("fermion_loops=0"));
        // QGRAF's spellings are exact: abbreviations, invented converses and options that
        // QGRAF 3.6.10 rejects, such as 'noloop', are unknown.
        for option in [
            "nosuch", "ONEPI", " onepi", "", "notadpol", "tadpol", "nofloop", "noloop",
        ] {
            let error = TopologyRules::from_qgraf([option]).unwrap_err();
            assert!(
                matches!(
                    &error,
                    GenerationError::UnknownQgrafOption { option: rejected }
                        if rejected == option
                ),
                "{option}: {error:?}"
            );
            let message = error.to_string();
            for supported in TopologyRules::QGRAF_OPTIONS {
                assert!(message.contains(&format!("'{supported}'")), "{message}");
            }
        }
    }
    #[test]
    fn domains_are_explicit_and_perturbative_orders_remain_cross_section_only() {
        let model = model();
        let process = Process::new(["scalar_0"], ["scalar_0"]);
        assert!(
            process
                .clone()
                .amplitude(Loops::forward(1..=1))
                .validate_in(&model)
                .is_err()
        );
        assert!(
            process
                .clone()
                .cross_section(Loops::total(1..=1))
                .validate_in(&model)
                .is_err()
        );
        let request = process
            .amplitude(Loops::total(0..=0))
            .with_orders(Orders::new().perturbative("QCD", 2));
        assert!(request.validate_in(&model).is_err());
    }
}
