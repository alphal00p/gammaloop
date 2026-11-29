//! Declared field and vertex semantics of model format version 2.
//!
//! Version 1 files describe a particle only through its UFO spin, colour and
//! quantum numbers, and a vertex rule only through its couplings. Version 2
//! adds optional declarations that make the Grassmann parity, the kind of
//! field, the loop order and the role of a vertex explicit. Every declaration
//! has a default that reproduces the version-1 behaviour, so an absent field
//! never changes the meaning of a model.

use std::fmt::{Display, Formatter, Result as FmtResult};
use std::str::FromStr;

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Version of the model file format.
///
/// Version 1 is the original UFO-derived JSON format. Version 2 adds the
/// optional declarations documented in the model format specification. A
/// reader rejects versions above [`SchemaVersion::SUPPORTED`]; a file without
/// a `schema_version` field is a version-1 file.
///
/// # Examples
///
/// ```
/// use feynkit_model::SchemaVersion;
///
/// assert_eq!(SchemaVersion::default(), SchemaVersion::V1);
/// assert!(SchemaVersion::V2.declares_semantics());
/// assert!(!SchemaVersion::V1.declares_semantics());
/// assert!(SchemaVersion::new(3) > SchemaVersion::SUPPORTED);
/// assert_eq!(SchemaVersion::V2.to_string(), "2");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct SchemaVersion(u32);

impl SchemaVersion {
    /// The original format, without declared semantics.
    pub const V1: Self = Self(1);
    /// The format with declared statistics, vertex roles, Laurent couplings,
    /// Lorentz index spaces, regularisation and group metadata.
    pub const V2: Self = Self(2);
    /// The newest version this crate reads and writes.
    pub const SUPPORTED: Self = Self::V2;

    /// Wrap a raw version number without checking it.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::SchemaVersion;
    ///
    /// assert_eq!(SchemaVersion::new(2), SchemaVersion::V2);
    /// ```
    pub const fn new(version: u32) -> Self {
        Self(version)
    }

    /// The raw version number.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::SchemaVersion;
    ///
    /// assert_eq!(SchemaVersion::V2.get(), 2);
    /// ```
    pub const fn get(self) -> u32 {
        self.0
    }

    /// Whether files of this version carry the version-2 declarations.
    ///
    /// Version-1 readers ignored unknown keys, so a version-1 file may contain
    /// keys that look like version-2 declarations (for example annotations
    /// written by an older tool). They are ignored unless the file declares
    /// version 2.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::SchemaVersion;
    ///
    /// assert!(SchemaVersion::V2.declares_semantics());
    /// ```
    pub const fn declares_semantics(self) -> bool {
        self.0 >= 2
    }

    /// Whether this is version 1, the value omitted from serialised files.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::SchemaVersion;
    ///
    /// assert!(SchemaVersion::default().is_v1());
    /// ```
    pub fn is_v1(&self) -> bool {
        *self == Self::V1
    }
}

impl Default for SchemaVersion {
    fn default() -> Self {
        Self::V1
    }
}

impl Display for SchemaVersion {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        write!(formatter, "{}", self.0)
    }
}

/// Spin-independent Grassmann parity of a field.
///
/// The parity decides the signs of closed loops and of reordered external
/// legs. It is independent of the spin: BRST sources of spinors are commuting
/// spinors, and sources of scalars are anticommuting scalars.
///
/// # Examples
///
/// ```
/// use feynkit_model::Statistics;
///
/// assert!(Statistics::Fermionic.is_grassmann_odd());
/// assert!(!Statistics::Bosonic.is_grassmann_odd());
/// assert_eq!(Statistics::from_grassmann_odd(true), Statistics::Fermionic);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Statistics {
    /// Commuting (Grassmann-even) field.
    Bosonic,
    /// Anticommuting (Grassmann-odd) field.
    Fermionic,
}

impl Statistics {
    /// Whether the field anticommutes.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Statistics;
    ///
    /// assert!(Statistics::Fermionic.is_grassmann_odd());
    /// ```
    pub const fn is_grassmann_odd(self) -> bool {
        matches!(self, Self::Fermionic)
    }

    /// The statistics with the given Grassmann parity.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Statistics;
    ///
    /// assert_eq!(Statistics::from_grassmann_odd(false), Statistics::Bosonic);
    /// ```
    pub const fn from_grassmann_odd(odd: bool) -> Self {
        if odd { Self::Fermionic } else { Self::Bosonic }
    }

    /// The opposite statistics, that of a BRST source of a field.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Statistics;
    ///
    /// assert_eq!(Statistics::Bosonic.opposite(), Statistics::Fermionic);
    /// ```
    pub const fn opposite(self) -> Self {
        match self {
            Self::Bosonic => Self::Fermionic,
            Self::Fermionic => Self::Bosonic,
        }
    }
}

impl Display for Statistics {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(match self {
            Self::Bosonic => "bosonic",
            Self::Fermionic => "fermionic",
        })
    }
}

/// The role of a field in the quantised action.
///
/// # Examples
///
/// ```
/// use feynkit_model::FieldKind;
///
/// assert_eq!(FieldKind::Ghost.conjugate(), FieldKind::Antighost);
/// assert!(FieldKind::Antighost.is_ghost());
/// assert!(!FieldKind::BrstSource.is_ghost());
/// assert_eq!(FieldKind::default(), FieldKind::Field);
/// ```
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
#[serde(rename_all = "snake_case")]
pub enum FieldKind {
    /// A physical, gauge or sterile field with ghost number zero.
    #[default]
    Field,
    /// A Faddeev-Popov ghost (positive ghost number).
    Ghost,
    /// A Faddeev-Popov antighost (negative ghost number).
    Antighost,
    /// An external source of a BRST transformation. It never propagates.
    BrstSource,
    /// An auxiliary field, for example a Nakanishi-Lautrup field.
    Auxiliary,
}

impl FieldKind {
    /// Kind of the antiparticle: ghosts and antighosts are exchanged.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::FieldKind;
    ///
    /// assert_eq!(FieldKind::BrstSource.conjugate(), FieldKind::BrstSource);
    /// ```
    pub const fn conjugate(self) -> Self {
        match self {
            Self::Ghost => Self::Antighost,
            Self::Antighost => Self::Ghost,
            other => other,
        }
    }

    /// Whether this is a Faddeev-Popov ghost or antighost.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::FieldKind;
    ///
    /// assert!(FieldKind::Ghost.is_ghost());
    /// ```
    pub const fn is_ghost(self) -> bool {
        matches!(self, Self::Ghost | Self::Antighost)
    }
}

impl Display for FieldKind {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(match self {
            Self::Field => "field",
            Self::Ghost => "ghost",
            Self::Antighost => "antighost",
            Self::BrstSource => "brst_source",
            Self::Auxiliary => "auxiliary",
        })
    }
}

/// The part of the action a vertex rule belongs to.
///
/// - `Tree`: the tree-level action without BRST-source terms.
/// - `Source`: the BRST-source terms of the tree-level action.
/// - `CtSingular`: the singular (pole) counterterm of its loop order,
///   including evanescent operators.
/// - `CtFinite`: the finite symmetry-restoring counterterm of its loop order.
/// - `Breaking`: a vertex of the regularisation-induced breaking insertion
///   (ghost number one), used only in insertion graphs.
///
/// # Examples
///
/// ```
/// use feynkit_model::VertexRole;
///
/// assert!(VertexRole::CtFinite.is_counterterm());
/// assert!(!VertexRole::Breaking.is_counterterm());
/// assert!(VertexRole::default().is_tree());
/// assert_eq!(VertexRole::CtSingular.to_string(), "ct_singular");
/// assert_eq!("breaking".parse::<VertexRole>()?, VertexRole::Breaking);
/// # Ok::<(), feynkit_model::UnknownVertexRole>(())
/// ```
#[derive(
    Clone,
    Copy,
    Debug,
    Default,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum VertexRole {
    /// Tree-level action without sources.
    #[default]
    Tree,
    /// Singular counterterm.
    CtSingular,
    /// Finite symmetry-restoring counterterm.
    CtFinite,
    /// Breaking insertion.
    Breaking,
    /// BRST-source term of the tree-level action.
    Source,
}

impl VertexRole {
    /// Whether this is the default role, the value omitted from files.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::VertexRole;
    ///
    /// assert!(VertexRole::Tree.is_tree());
    /// ```
    pub fn is_tree(&self) -> bool {
        *self == Self::Tree
    }

    /// Whether this is a singular or finite counterterm.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::VertexRole;
    ///
    /// assert!(VertexRole::CtSingular.is_counterterm());
    /// ```
    pub const fn is_counterterm(self) -> bool {
        matches!(self, Self::CtSingular | Self::CtFinite)
    }

    /// Whether vertex rules of this role belong to the tree-level action, so
    /// that their loop order is zero.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::VertexRole;
    ///
    /// assert!(VertexRole::Source.is_tree_level());
    /// assert!(!VertexRole::Breaking.is_tree_level());
    /// ```
    pub const fn is_tree_level(self) -> bool {
        matches!(self, Self::Tree | Self::Source)
    }
}

impl VertexRole {
    /// Every role with its name in model files.
    const NAMES: [(Self, &'static str); 5] = [
        (Self::Tree, "tree"),
        (Self::CtSingular, "ct_singular"),
        (Self::CtFinite, "ct_finite"),
        (Self::Breaking, "breaking"),
        (Self::Source, "source"),
    ];
}

impl Display for VertexRole {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        let (_, name) = Self::NAMES
            .iter()
            .find(|(role, _)| role == self)
            .expect("every role has a name");
        formatter.write_str(name)
    }
}

/// A name that is not one of the vertex roles of the model format.
///
/// # Examples
///
/// ```
/// use feynkit_model::VertexRole;
///
/// let error = "counterterm".parse::<VertexRole>().unwrap_err();
/// assert!(error.to_string().contains("counterterm"));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Error)]
#[error(
    "unknown vertex role '{0}'; expected 'tree', 'ct_singular', 'ct_finite', 'breaking' or 'source'"
)]
pub struct UnknownVertexRole(pub String);

impl FromStr for VertexRole {
    type Err = UnknownVertexRole;

    fn from_str(name: &str) -> Result<Self, Self::Err> {
        Self::NAMES
            .iter()
            .find(|(_, known)| *known == name)
            .map(|(role, _)| *role)
            .ok_or_else(|| UnknownVertexRole(name.to_owned()))
    }
}

/// What a coupling order counts.
///
/// Diagram selection works on coupling orders. A kind other than `Coupling`
/// ties an order to the declared vertex semantics; version-2 validation then
/// checks every coupling of every vertex rule against it:
///
/// - `LoopCounterterm`: the power equals the vertex rule's `loop_order`.
/// - `Insertion`: the power is one on `breaking` rules and zero elsewhere.
/// - `Source`: the power equals the number of BRST-source legs.
/// - `Role`: the power is one on rules with the order's `role` and zero
///   elsewhere.
///
/// # Examples
///
/// ```
/// use feynkit_model::OrderKind;
///
/// assert!(OrderKind::default().is_coupling());
/// assert_eq!(OrderKind::LoopCounterterm.to_string(), "loop_counterterm");
/// ```
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
#[serde(rename_all = "snake_case")]
pub enum OrderKind {
    /// An ordinary power-counting order of a coupling constant.
    #[default]
    Coupling,
    /// Counts the loop order of counterterm and breaking vertices.
    LoopCounterterm,
    /// Counts breaking-insertion vertices.
    Insertion,
    /// Counts BRST-source legs.
    Source,
    /// Marks the vertices of one role.
    Role,
}

impl OrderKind {
    /// Whether this is the default kind, the value omitted from files.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::OrderKind;
    ///
    /// assert!(OrderKind::Coupling.is_coupling());
    /// ```
    pub fn is_coupling(&self) -> bool {
        *self == Self::Coupling
    }
}

impl Display for OrderKind {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(match self {
            Self::Coupling => "coupling",
            Self::LoopCounterterm => "loop_counterterm",
            Self::Insertion => "insertion",
            Self::Source => "source",
            Self::Role => "role",
        })
    }
}
