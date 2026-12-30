use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fs,
    path::Path,
    sync::OnceLock,
};

use linnet::half_edge::{
    HedgeGraph,
    algorithms::{DirectionBasis, topological_order::TopoError},
    builder::HedgeGraphBuilder,
    involution::Orientation,
};
use serde::{Deserialize, Deserializer, Serialize, Serializer, de};
use serde_json::Value;
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
    id::{Pattern, Replacement},
    parser::ParseSettings,
    printer::CanonicalOrderingSettings,
    symbol,
};

use crate::{
    ComplexValue, EntityKind, EvaluatedValues, EvaluationRequest, ModelError, ModelEvaluator,
    ModelExpression, ModelValidationError, ParameterCard, RecomputeError,
};

mod builtins;
mod declarations;
mod declared_semantics;
mod index_space;
mod known_keys;
mod laurent;
mod line_form;
mod parameter_print;
mod quantum_number;
mod semantics;

pub use declarations::{
    CountertermConvention, CountertermVertexNormalization, Flavour, FlavourMatrix, GaugeGroup,
    GaugeGroupKind, LoopFactorConvention, Multiplet, NativeIndexSpace, Operator, Regularization,
    RegularizationScheme, RenormalizationScheme,
};
use declarations::{
    FlavourDefinition, FlavourMatrixDefinition, GaugeGroupDefinition, OperatorDefinition,
    RegularizationDefinition,
};
pub use index_space::IndexSpace;
use laurent::LaurentDefinition;
pub use laurent::{LaurentError, LaurentSeries};
pub use line_form::{LineForm, UnreadNumerator};
pub use semantics::{
    FieldKind, OrderKind, SchemaVersion, Statistics, UnknownVertexRole, VertexRole,
};

const fn default_true() -> bool {
    true
}

fn parse_expression(
    kind: EntityKind,
    name: &str,
    field: &'static str,
    expression: &str,
) -> Result<Atom, ModelError> {
    let normalized = expression
        .replace("**", "^")
        .replace("cmath.sqrt", "sqrt")
        .replace("cmath.pi", "pi")
        .replace("math.sqrt", "sqrt")
        .replace("math.pi", "pi");
    Atom::parse(&normalized, "UFO", ParseSettings::default()).map_err(|message| {
        ModelError::SymbolicParse {
            kind,
            name: name.to_owned(),
            field,
            expression: expression.to_owned(),
            message,
        }
    })
}

/// Export an expression in the UFO interchange syntax.
///
/// Model symbols use Symbolica's `UFO` namespace, which is implicit at the
/// UFO JSON and evaluator boundaries. Preserve other namespaces so user
/// parameters and tensor functions retain their identities when reloaded.
/// Keeping that conversion in one place also gives every exported expression
/// a deterministic ordering.
fn export_expression(expression: &Atom) -> String {
    expression.to_canonically_ordered_string(
        CanonicalOrderingSettings::new()
            .include_namespace(true)
            .include_attributes(false)
            .hide_namespace(Some("UFO")),
    )
}

/// The UFO convention stores twice the spin plus one (scalar = 1, spinor = 2,
/// vector = 3, and tensor = 5).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(crate) struct ParticleDefinition {
    pub pdg_code: i64,
    pub name: String,
    pub antiname: String,
    pub spin: i64,
    pub color: i64,
    pub mass: String,
    /// Squared-mass parameter of a particle whose `mass` is `ZERO` (version 2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_squared: Option<String>,
    pub width: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chemical_potential: Option<String>,
    pub texname: String,
    pub antitexname: String,
    /// Native Typst math source (without dollar delimiters).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub typstname: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub antitypstname: Option<String>,
    #[serde(with = "quantum_number")]
    pub charge: Rational,
    pub ghost_number: i64,
    pub lepton_number: i64,
    /// Hypercharge in Q = T3 + Y/2; the left-handed component for fermions.
    #[serde(default, with = "quantum_number::optional")]
    pub y_charge: Option<Rational>,
    /// Right-handed fermion hypercharge. None means absent or unspecified.
    #[serde(default, with = "quantum_number::optional")]
    pub y_charge_right: Option<Rational>,
    #[serde(default = "default_true")]
    pub propagating: bool,
    #[serde(
        default,
        rename = "goldstoneboson",
        alias = "goldstone",
        alias = "GoldstoneBoson"
    )]
    pub goldstone: bool,
    #[serde(default)]
    pub propagator: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub statistics: Option<Statistics>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub field_kind: Option<FieldKind>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_of: Option<String>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub representations: BTreeMap<String, String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub multiplet: Option<Multiplet>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(crate) struct PropagatorDefinition {
    pub name: String,
    pub particle: String,
    pub numerator: String,
    pub denominator: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(crate) struct LorentzStructureDefinition {
    pub name: String,
    pub spins: Vec<i64>,
    pub structure: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(crate) struct CouplingDefinition {
    pub name: String,
    pub expression: String,
    #[serde(with = "vectorize")]
    pub orders: BTreeMap<String, usize>,
    #[serde(default, with = "crate::card::optional_complex")]
    pub value: Option<ComplexValue>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub laurent: Option<LaurentDefinition>,
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ParameterNature {
    #[default]
    External,
    Internal,
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ParameterType {
    #[default]
    Real,
    Complex,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(crate) struct ParameterDefinition {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub texname: Option<String>,
    /// Native Typst math source (without dollar delimiters).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub typstname: Option<String>,
    pub lhablock: Option<String>,
    pub lhacode: Option<Vec<usize>>,
    pub nature: ParameterNature,
    pub parameter_type: ParameterType,
    #[serde(default, with = "crate::card::optional_complex")]
    pub value: Option<ComplexValue>,
    pub expression: Option<String>,
}

/// A coupling order: a counted quantity that diagram selection constrains.
///
/// `kind` and `role` are version-2 declarations; see [`OrderKind`].
///
/// # Examples
///
/// ```
/// use feynkit_model::{Model, OrderKind};
///
/// let model = Model::phi4();
/// let order = model.order("SCALAR")?;
/// assert_eq!(order.kind, OrderKind::Coupling);
/// assert!(order.role.is_none());
/// # Ok::<(), feynkit_model::ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Order {
    pub name: String,
    pub expansion_order: i64,
    pub hierarchy: i64,
    /// What the order counts (version 2; default [`OrderKind::Coupling`]).
    #[serde(default, skip_serializing_if = "OrderKind::is_coupling")]
    pub kind: OrderKind,
    /// The marked role of an order of kind [`OrderKind::Role`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<VertexRole>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct VertexRuleDefinition {
    pub name: String,
    pub particles: Vec<String>,
    pub color_structures: Vec<String>,
    pub lorentz_structures: Vec<String>,
    pub couplings: Vec<Vec<Option<String>>>,
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub loop_order: u32,
    #[serde(default, skip_serializing_if = "VertexRole::is_tree")]
    pub role: VertexRole,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub operator: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grassmann_order: Option<Vec<usize>>,
}

fn is_zero_u32(value: &u32) -> bool {
    *value == 0
}

/// A callable function declared by a UFO model.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct ModelFunctionDefinition {
    pub name: String,
    #[serde(default)]
    pub arguments: Vec<String>,
    pub expression: Option<String>,
}

/// Metadata for a UFO form factor.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct ModelFormFactorDefinition {
    pub name: String,
    #[serde(rename = "type")]
    pub type_name: Option<String>,
    pub value: Option<String>,
}

/// Serializable data from which a validated [`Model`] is constructed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(crate) struct ModelDefinition {
    #[serde(default, skip_serializing_if = "SchemaVersion::is_v1")]
    pub schema_version: SchemaVersion,
    pub name: String,
    pub restriction: Option<String>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub covariant_cut_multiplets: BTreeMap<i64, [i64; 4]>,
    pub orders: Vec<Order>,
    pub parameters: Vec<ParameterDefinition>,
    pub particles: Vec<ParticleDefinition>,
    pub propagators: Vec<PropagatorDefinition>,
    pub lorentz_structures: Vec<LorentzStructureDefinition>,
    pub couplings: Vec<CouplingDefinition>,
    pub vertex_rules: Vec<VertexRuleDefinition>,
    #[serde(default)]
    pub functions: Vec<ModelFunctionDefinition>,
    #[serde(default)]
    pub form_factors: Vec<ModelFormFactorDefinition>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regularization: Option<RegularizationDefinition>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub gauge_groups: Vec<GaugeGroupDefinition>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flavour: Option<FlavourDefinition>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub operators: Vec<OperatorDefinition>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub extensions: BTreeMap<String, Value>,
}

impl ModelDefinition {
    /// Keys of the version-2 declarations, per JSON object.
    const DECLARED_MODEL_KEYS: [&str; 5] = [
        "regularization",
        "gauge_groups",
        "flavour",
        "operators",
        "extensions",
    ];
    /// The same in the entries of a list.
    const DECLARED_ENTRY_KEYS: [(&str, &[&str]); 4] = [
        (
            "particles",
            &[
                "mass_squared",
                "statistics",
                "field_kind",
                "source_of",
                "representations",
                "multiplet",
            ],
        ),
        ("orders", &["kind", "role"]),
        ("couplings", &["laurent"]),
        (
            "vertex_rules",
            &["loop_order", "role", "operator", "grassmann_order"],
        ),
    ];

    /// Read a definition from JSON according to its declared format version.
    ///
    /// A version-2 file with a key that version 2 does not have is refused, at
    /// every level except inside `extensions`
    /// ([`ModelValidationError::UnknownKey`]). A misspelt key, such as
    /// `grassman_order`, would otherwise be lost without a message.
    ///
    /// Version-1 readers ignored unknown keys, so version-1 files may carry
    /// keys spelled like version-2 declarations, in any shape (for example
    /// annotations written by an older tool). They keep their version-1
    /// meaning, none: they are removed before the typed definition is read.
    fn from_json_value(mut value: Value) -> Result<Self, ModelError> {
        let version = match value.get("schema_version") {
            None => SchemaVersion::V1,
            Some(version) => SchemaVersion::deserialize(version)?,
        };
        if version > SchemaVersion::SUPPORTED || version < SchemaVersion::V1 {
            return Err(ModelValidationError::UnsupportedSchemaVersion {
                found: version.get(),
                supported: SchemaVersion::SUPPORTED.get(),
            }
            .into());
        }
        if version.declares_semantics() {
            known_keys::check(&value)?;
        } else if let Value::Object(model) = &mut value {
            for key in Self::DECLARED_MODEL_KEYS {
                model.remove(key);
            }
            for (list, keys) in Self::DECLARED_ENTRY_KEYS {
                if let Some(Value::Array(entries)) = model.get_mut(list) {
                    for entry in entries.iter_mut().filter_map(Value::as_object_mut) {
                        for key in keys {
                            entry.remove(*key);
                        }
                    }
                }
            }
        }
        Ok(serde_json::from_value(value)?)
    }
}

macro_rules! entity_id {
    ($(#[$meta:meta])* $name:ident) => {
        $(#[$meta])*
        #[derive(
            Clone,
            Copy,
            Debug,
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
        pub struct $name(usize);

        impl $name {
            pub const fn from_index(index: usize) -> Self {
                Self(index)
            }

            pub const fn index(self) -> usize {
                self.0
            }
        }
    };
}

entity_id!(OrderId);
entity_id!(ParameterId);
entity_id!(ParticleId);
entity_id!(PropagatorId);
entity_id!(LorentzStructureId);
entity_id!(CouplingId);
entity_id!(VertexRuleId);
entity_id!(ModelFunctionId);
entity_id!(ModelFormFactorId);
entity_id!(
    /// Typed index of a [`GaugeGroup`] in its model.
    ///
    /// # Examples
    ///
    /// See [`Model::gauge_group_id`].
    ///
    /// ```
    /// use feynkit_model::GaugeGroupId;
    ///
    /// assert_eq!(GaugeGroupId::from_index(1).index(), 1);
    /// ```
    GaugeGroupId
);
entity_id!(
    /// Typed index of an [`Operator`] in its model.
    ///
    /// # Examples
    ///
    /// See [`Model::operator_id`].
    ///
    /// ```
    /// use feynkit_model::OperatorId;
    ///
    /// assert_eq!(OperatorId::from_index(0).index(), 0);
    /// ```
    OperatorId
);

/// Content identity of a validated model.
#[derive(
    Clone,
    Copy,
    Debug,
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
pub struct ModelFingerprint([u8; 32]);

impl ModelFingerprint {
    pub const fn as_bytes(&self) -> &[u8; 32] {
        &self.0
    }
}

impl std::fmt::Display for ModelFingerprint {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        for byte in self.0 {
            write!(formatter, "{byte:02x}")?;
        }
        Ok(())
    }
}

/// Line drawn for a particle by the shared physics renderer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LineKind {
    Plain,
    /// Scalars.
    Dashed,
    /// Ghosts.
    Dotted,
    /// Neutral colour-singlet vectors.
    Wave,
    /// Neutral colour-octet vectors.
    Coil,
    /// Other vectors.
    Zigzag,
}

/// A particle's drawing conventions: its line, accent paint when charged, a
/// heavier stroke when massive, and a particle-flow arrow for fermions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LineStyle {
    pub kind: LineKind,
    pub charged: bool,
    pub massive: bool,
    pub fermion_flow: bool,
}

/// A particle whose links into the model are stable typed identifiers.
#[derive(Clone, Debug, PartialEq)]
pub struct Particle {
    pub pdg_code: i64,
    pub name: String,
    pub antiparticle: ParticleId,
    pub spin: i64,
    pub color: i64,
    pub mass: ParameterId,
    /// Declared squared-mass parameter (version 2) of a particle whose `mass`
    /// is zero, for models that have no parameter for the mass itself (the
    /// Higgs doublet of the unbroken phase, `M^2 = m2`); see
    /// [`Particle::symbolic_mass_squared`].
    pub mass_squared: Option<ParameterId>,
    pub width: ParameterId,
    pub chemical_potential: Option<ParameterId>,
    pub texname: String,
    pub antitexname: String,
    /// Native Typst math source (without dollar delimiters).
    pub typstname: Option<String>,
    pub antitypstname: Option<String>,
    pub charge: Rational,
    pub ghost_number: i64,
    pub lepton_number: i64,
    /// Hypercharge in Q = T3 + Y/2; the left-handed component for fermions.
    pub y_charge: Option<Rational>,
    /// Right-handed fermion hypercharge. None means absent or unspecified.
    pub y_charge_right: Option<Rational>,
    pub propagating: bool,
    pub goldstone: bool,
    pub propagator: Option<PropagatorId>,
    /// Declared Grassmann parity (version 2); see [`Particle::statistics`].
    pub statistics: Option<Statistics>,
    /// Declared field kind (version 2); see [`Particle::field_kind`].
    pub field_kind: Option<FieldKind>,
    /// The field whose BRST transformation this source couples to.
    pub source_of: Option<ParticleId>,
    /// Representation label per gauge-group name (version-2 metadata). For a
    /// U(1) group the label is the charge `q` in `D = d - i g q A`.
    pub representations: BTreeMap<String, String>,
    /// The multiplet this particle is a component of (version-2 metadata).
    pub multiplet: Option<Multiplet>,
}

impl Particle {
    /// Native math label, with an escaped ordinary name for models without one.
    pub fn typst_label(&self) -> String {
        self.typstname
            .clone()
            .filter(|label| !label.trim().is_empty())
            .unwrap_or_else(|| format!("{:?}", self.name))
    }

    /// Signed physical charge Q e, inferred from the model's photon vertices.
    pub fn electric_charge(&self, model: &Model) -> Result<Atom, ModelError> {
        if self.charge.is_zero() {
            Ok(Atom::Zero)
        } else {
            Ok(Atom::num(self.charge.clone()) * model.unit_electric_charge()?)
        }
    }

    /// Symbolic UFO mass parameter, without substituting its numerical value.
    ///
    /// A particle that declares only a squared mass `m2` (version 2,
    /// [`Particle::mass_squared`]) has the mass `m2^(1/2)`.
    pub fn symbolic_mass(&self, model: &Model) -> Atom {
        if self.is_massless(model) {
            Atom::num(0)
        } else if let Some(squared) = self.declared_mass_squared(model) {
            squared.pow(Atom::num(1) / Atom::num(2))
        } else {
            let mass = model.parameter_by_id(self.mass).unwrap();
            Atom::var(symbol!(&format!("UFO::{}", mass.name)))
        }
    }

    /// Symbolic squared mass `M^2` of the particle's lines: the declared
    /// squared-mass parameter (version 2) if there is one, else the square of
    /// [`Particle::symbolic_mass`]. Line denominators are `P^2 - M^2`.
    ///
    /// ```rust
    /// # use feynkit_model::Model;
    /// # use symbolica::{atom::{Atom, AtomCore}, symbol};
    /// let model = Model::phi4();
    /// let phi = model.particle("phi").unwrap();
    /// let mass = Atom::var(symbol!("UFO::mass"));
    /// assert_eq!(phi.symbolic_mass_squared(&model), mass.pow(Atom::num(2)));
    /// ```
    pub fn symbolic_mass_squared(&self, model: &Model) -> Atom {
        match self.declared_mass_squared(model) {
            Some(squared) => squared,
            None => self.symbolic_mass(model).pow(Atom::num(2)),
        }
    }

    /// The declared squared-mass parameter as a symbol, unless absent or zero.
    fn declared_mass_squared(&self, model: &Model) -> Option<Atom> {
        let parameter = model.parameter_by_id(self.mass_squared?).unwrap();
        let zero = parameter.name == "ZERO"
            || (parameter.nature == ParameterNature::Internal
                && parameter.expression.as_ref().is_some_and(Atom::is_zero));
        (!zero).then(|| Atom::var(symbol!(&format!("UFO::{}", parameter.name))))
    }

    /// Third weak-isospin component, derived in the convention Q = T3 + Y/2.
    /// For fermions this is the left-handed component; missing metadata stays None.
    pub fn weak_isospin(&self) -> Option<Rational> {
        self.y_charge
            .as_ref()
            .map(|y| self.charge.clone() - y.clone() / Rational::from(2))
    }

    /// Third weak-isospin component of the right-handed fermion.
    pub fn weak_isospin_right(&self) -> Option<Rational> {
        self.y_charge_right
            .as_ref()
            .map(|y| self.charge.clone() - y.clone() / Rational::from(2))
    }

    /// Whether the model declares this particle's mass to be zero (and no
    /// non-zero squared mass, [`Particle::mass_squared`]).
    pub fn is_massless(&self, model: &Model) -> bool {
        let mass = model.parameter_by_id(self.mass).unwrap();
        let zero_mass = mass.name == "ZERO"
            || (mass.nature == ParameterNature::Internal
                && mass.expression.as_ref().is_some_and(Atom::is_zero));
        zero_mass && self.declared_mass_squared(model).is_none()
    }

    /// How the shared physics renderer draws this particle's line.
    pub fn line_style(&self, model: &Model) -> LineStyle {
        let neutral = self.charge.is_zero();
        let kind = if self.is_ghost() {
            LineKind::Dotted
        } else if self.is_vector() && neutral && self.color == 1 {
            LineKind::Wave
        } else if self.is_vector() && neutral && self.color == 8 {
            LineKind::Coil
        } else if self.is_vector() {
            LineKind::Zigzag
        } else if self.is_scalar() {
            LineKind::Dashed
        } else {
            LineKind::Plain
        };
        LineStyle {
            kind,
            charged: !neutral,
            massive: !self.is_massless(model),
            fermion_flow: self.is_fermion() && !self.is_ghost(),
        }
    }

    /// Particle styles consumed by the shared Typst physics renderer.
    pub fn generate_edge_typst_dict(&self, model: &Model) -> String {
        let style = self.line_style(model);
        let color = if style.charged {
            "palette.accent"
        } else {
            "palette.ink"
        };
        let thickness = if style.massive { "massive" } else { "massless" };
        let (dash, decoration) = match style.kind {
            LineKind::Plain => ("", ""),
            LineKind::Dashed => (", dash: dashed", ""),
            LineKind::Dotted => (", dash: dotted", ""),
            LineKind::Wave => ("", " + wave"),
            LineKind::Coil => ("", " + coil"),
            LineKind::Zigzag => ("", " + zigzag"),
        };
        let stroke =
            |half| format!("{half}-stroke(c: {color}, thickness: {thickness}{dash}){decoration}");
        format!(
            "(source:{}, sink:{}, label:$ {} $){}",
            stroke("source"),
            stroke("sink"),
            self.typst_label(),
            if style.fermion_flow {
                " + fermion-flow"
            } else {
                ""
            }
        )
    }

    pub fn is_antiparticle(&self) -> bool {
        self.pdg_code < 0
    }

    pub fn is_fermion(&self) -> bool {
        self.spin % 2 == 0
    }

    pub fn is_vector(&self) -> bool {
        self.spin == 3
    }

    pub fn is_tensor(&self) -> bool {
        self.spin == 5
    }

    pub fn is_scalar(&self) -> bool {
        self.spin == 1
    }

    pub fn is_spinor(&self) -> bool {
        self.spin == 2
    }

    /// The Grassmann parity: declared, or derived as fermionic for spinors
    /// and other even UFO spins and for a non-zero ghost number. The derived
    /// value is the version-1 parity of every model.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::{Model, Statistics};
    ///
    /// let model = Model::standard_model();
    /// assert_eq!(model.particle("e-")?.statistics(), Statistics::Fermionic);
    /// assert_eq!(model.particle("ghG")?.statistics(), Statistics::Fermionic);
    /// assert_eq!(model.particle("g")?.statistics(), Statistics::Bosonic);
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn statistics(&self) -> Statistics {
        self.statistics.unwrap_or_else(|| {
            Statistics::from_grassmann_odd(self.is_fermion() || self.ghost_number != 0)
        })
    }

    /// Whether the particle anticommutes; this drives loop and ordering signs.
    ///
    /// # Examples
    ///
    /// See [`Particle::statistics`].
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// assert!(Model::standard_model().particle("u")?.is_grassmann_odd());
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn is_grassmann_odd(&self) -> bool {
        self.statistics().is_grassmann_odd()
    }

    /// The field kind: declared, or derived from the ghost number (positive:
    /// ghost, negative: antighost, zero: field), which reproduces the
    /// version-1 ghost classification of every model.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::{FieldKind, Model};
    ///
    /// let model = Model::standard_model();
    /// assert_eq!(model.particle("ghG")?.field_kind(), FieldKind::Ghost);
    /// assert_eq!(model.particle("ghG~")?.field_kind(), FieldKind::Antighost);
    /// assert_eq!(model.particle("H")?.field_kind(), FieldKind::Field);
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn field_kind(&self) -> FieldKind {
        self.field_kind.unwrap_or(match self.ghost_number.signum() {
            1 => FieldKind::Ghost,
            -1 => FieldKind::Antighost,
            _ => FieldKind::Field,
        })
    }

    /// Whether the particle is a Faddeev-Popov ghost or antighost.
    ///
    /// # Examples
    ///
    /// See [`Particle::field_kind`].
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// assert!(Model::standard_model().particle("ghA")?.is_ghost());
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn is_ghost(&self) -> bool {
        self.field_kind().is_ghost()
    }

    /// Whether the particle is an external BRST source.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// assert!(!Model::standard_model().particle("ghA")?.is_brst_source());
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn is_brst_source(&self) -> bool {
        self.field_kind() == FieldKind::BrstSource
    }

    /// Whether the particle may appear only on external legs, never on an
    /// internal line: exactly the declared BRST sources (`field_kind:
    /// "brst_source"`, version 2), which must also say `propagating: false`.
    /// The UFO flag `propagating = False` alone does not make a particle
    /// external-only, so every model without declared field kinds generates
    /// as before (for example a background field that says
    /// `propagating: false`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// assert!(!Model::standard_model().particle("e-")?.is_external_only());
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn is_external_only(&self) -> bool {
        self.is_brst_source()
    }

    pub fn is_goldstone(&self) -> bool {
        self.goldstone
    }

    pub fn is_propagating(&self) -> bool {
        self.propagating
    }

    pub fn is_qcd_charged(&self) -> bool {
        self.color != 1
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Propagator {
    pub name: String,
    pub particle: ParticleId,
    pub numerator: Atom,
    pub denominator: Atom,
}

#[derive(Clone, Debug, PartialEq)]
pub struct LorentzStructure {
    pub name: String,
    pub spins: Vec<i64>,
    pub structure: Atom,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Coupling {
    pub name: String,
    pub expression: Atom,
    pub orders: BTreeMap<String, usize>,
    pub value: Option<ComplexValue>,
    /// The Laurent series of `expression` in the regulator (version 2).
    /// Validated to agree with `expression`.
    pub laurent: Option<LaurentSeries>,
    /// The values of the Laurent coefficients after the last recomputation,
    /// keyed by power; empty before it and for couplings without `laurent`.
    /// They play the role of `value` for a coupling with a pole and are
    /// written, like `value`, as the `values` of the `laurent` block.
    pub laurent_values: BTreeMap<i32, ComplexValue>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Parameter {
    pub name: String,
    /// Model-supplied LaTeX label, independent of the algebraic symbol name.
    pub texname: Option<String>,
    /// Native Typst math source (without dollar delimiters).
    pub typstname: Option<String>,
    pub lhablock: Option<String>,
    pub lhacode: Option<Vec<usize>>,
    pub nature: ParameterNature,
    pub parameter_type: ParameterType,
    pub value: Option<ComplexValue>,
    pub expression: Option<Atom>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct VertexRule {
    pub name: String,
    pub particles: Vec<ParticleId>,
    pub color_structures: Vec<Atom>,
    pub lorentz_structures: Vec<LorentzStructureId>,
    pub couplings: Vec<Vec<Option<CouplingId>>>,
    /// The loop order `l` of the rule's coefficient (version 2; 0 for tree
    /// rules).
    pub loop_order: u32,
    /// The part of the action the rule belongs to (version 2).
    pub role: VertexRole,
    /// The operator the rule is a Feynman rule of (version 2).
    pub operator: Option<OperatorId>,
    /// Declared order of the Grassmann-odd legs in the action monomial, as
    /// 0-based positions in `particles`; see [`VertexRule::odd_leg_order`].
    pub grassmann_order: Option<Vec<usize>>,
}

impl VertexRule {
    /// The order in which the Grassmann-odd fields of this rule stand in the
    /// action monomial that defines it, as 0-based leg positions.
    ///
    /// The declared `grassmann_order` if present, else
    /// [`VertexRule::undeclared_odd_leg_order`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// let model = Model::standard_model();
    /// let rule = model
    ///     .vertex_rules()
    ///     .iter()
    ///     .find(|rule| {
    ///         rule.particles.iter().map(|id| model.particle_by_id(*id).unwrap().name.as_str())
    ///             .eq(["e+", "e-", "a"])
    ///     })
    ///     .unwrap();
    /// assert_eq!(rule.odd_leg_order(&model), [0, 1]);
    /// ```
    pub fn odd_leg_order(&self, model: &Model) -> Vec<usize> {
        match &self.grassmann_order {
            Some(order) => order.clone(),
            None => self.undeclared_odd_leg_order(model),
        }
    }

    /// The order of the Grassmann-odd legs of a rule that declares none, as
    /// 0-based leg positions.
    ///
    /// If exactly two legs are odd, they are read in the order antiparticle
    /// (negative PDG code), self-conjugate, particle. For `psibar psi` and
    /// `cbar c` bilinears this is the UFO convention. The two need not be
    /// conjugate to each other: a charged current `ubar d W` and a ghost
    /// vertex `cbar_a c_b W` are read in the same way, and so are the vertices
    /// `psibar chi` and `chi psi` of a self-conjugate `chi`. Two legs of the
    /// same kind, and any other number of odd legs, keep the order of
    /// `particles`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// let model = Model::standard_model();
    /// // Two ghosts that are not conjugate to each other, the particle first
    /// // in the file.
    /// let rule = model
    ///     .vertex_rules()
    ///     .iter()
    ///     .find(|rule| {
    ///         rule.particles.iter().map(|id| model.particle_by_id(*id).unwrap().name.as_str())
    ///             .eq(["ghA", "ghWm~", "W-"])
    ///     })
    ///     .unwrap();
    /// assert_eq!(rule.undeclared_odd_leg_order(&model), [1, 0]);
    /// ```
    pub fn undeclared_odd_leg_order(&self, model: &Model) -> Vec<usize> {
        let particles = self
            .particles
            .iter()
            .map(|id| {
                model
                    .particle_by_id(*id)
                    .expect("vertex legs are model particles")
            })
            .collect::<Vec<_>>();
        let mut odd = particles
            .iter()
            .enumerate()
            .filter(|(_, particle)| particle.is_grassmann_odd())
            .map(|(position, _)| position)
            .collect::<Vec<_>>();
        if odd.len() == 2 {
            // Stable: two legs of the same kind keep their order.
            odd.sort_by_key(|position| {
                if model.particle_is_self_conjugate(self.particles[*position]) {
                    1
                } else if particles[*position].is_antiparticle() {
                    0
                } else {
                    2
                }
            });
        }
        odd
    }

    /// Whether a Lorentz structure of this rule has a hatted (evanescent)
    /// index. Only version-2 models declare index spaces.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// let model = Model::standard_model();
    /// assert!(model.vertex_rules().iter().all(|rule| !rule.is_evanescent(&model)));
    /// ```
    pub fn is_evanescent(&self, model: &Model) -> bool {
        model.schema_version().declares_semantics()
            && self.lorentz_structures.iter().any(|id| {
                model
                    .lorentz_structure_by_id(*id)
                    .is_ok_and(|structure| IndexSpace::Hat.occurs_in(&structure.structure))
            })
    }

    /// Return the largest power of every coupling order represented by an
    /// entry in this vertex's color/Lorentz coupling matrix.
    pub fn coupling_orders(&self, model: &Model) -> BTreeMap<String, usize> {
        let mut orders: BTreeMap<String, usize> = BTreeMap::new();
        for coupling in self.couplings.iter().flatten().flatten() {
            for (name, power) in &model.coupling_by_id(*coupling).unwrap().orders {
                orders
                    .entry(name.clone())
                    .and_modify(|current| *current = (*current).max(*power))
                    .or_insert(*power);
            }
        }
        orders
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ModelFunction {
    pub name: String,
    pub arguments: Vec<String>,
    pub expression: Option<Atom>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ModelFormFactor {
    pub name: String,
    pub type_name: Option<String>,
    pub value: Option<Atom>,
}

#[derive(Clone, Debug, Default)]
struct ModelIndexes {
    orders: HashMap<String, OrderId>,
    parameters: HashMap<String, ParameterId>,
    particles: HashMap<String, ParticleId>,
    particles_by_pdg: HashMap<i64, ParticleId>,
    propagators: HashMap<String, PropagatorId>,
    lorentz_structures: HashMap<String, LorentzStructureId>,
    couplings: HashMap<String, CouplingId>,
    vertex_rules: HashMap<String, VertexRuleId>,
    functions: HashMap<String, ModelFunctionId>,
    form_factors: HashMap<String, ModelFormFactorId>,
    gauge_groups: HashMap<String, GaugeGroupId>,
    operators: HashMap<String, OperatorId>,
}

/// A validated physics model with fallible, indexed lookups.
#[derive(Clone, Debug)]
pub struct Model {
    schema_version: SchemaVersion,
    covariant_cut_multiplets: BTreeMap<i64, [i64; 4]>,
    name: String,
    restriction: Option<String>,
    orders: Vec<Order>,
    parameters: Vec<Parameter>,
    particles: Vec<Particle>,
    propagators: Vec<Propagator>,
    lorentz_structures: Vec<LorentzStructure>,
    couplings: Vec<Coupling>,
    vertex_rules: Vec<VertexRule>,
    functions: Vec<ModelFunction>,
    form_factors: Vec<ModelFormFactor>,
    regularization: Option<Regularization>,
    gauge_groups: Vec<GaugeGroup>,
    flavour: Option<Flavour>,
    operators: Vec<Operator>,
    extensions: BTreeMap<String, Value>,
    indexes: ModelIndexes,
    coupling_replacement_rules: OnceLock<Vec<Replacement>>,
    fingerprint: OnceLock<ModelFingerprint>,
}

// Model interchange contains symbolic expressions and validated name-based
// references. Keep binary persistence on the same reconstruction boundary.
impl bincode::Encode for Model {
    fn encode<E: bincode::enc::Encoder>(
        &self,
        encoder: &mut E,
    ) -> Result<(), bincode::error::EncodeError> {
        let json = self
            .to_json()
            .map_err(|error| bincode::error::EncodeError::OtherString(error.to_string()))?;
        bincode::Encode::encode(&json, encoder)
    }
}

impl<Context> bincode::Decode<Context> for Model {
    fn decode<D: bincode::de::Decoder<Context = Context>>(
        decoder: &mut D,
    ) -> Result<Self, bincode::error::DecodeError> {
        let json = <String as bincode::Decode<Context>>::decode(decoder)?;
        Self::from_json(&json)
            .map_err(|error| bincode::error::DecodeError::OtherString(error.to_string()))
    }
}

impl Model {
    /// Construct an empty, validated model for application state that has not
    /// loaded a physics model yet.
    pub fn empty(name: impl Into<String>) -> Self {
        Self::new(ModelDefinition {
            schema_version: SchemaVersion::V1,
            name: name.into(),
            restriction: None,
            covariant_cut_multiplets: BTreeMap::new(),
            orders: Vec::new(),
            parameters: Vec::new(),
            particles: Vec::new(),
            propagators: Vec::new(),
            lorentz_structures: Vec::new(),
            couplings: Vec::new(),
            vertex_rules: Vec::new(),
            functions: Vec::new(),
            form_factors: Vec::new(),
            regularization: None,
            gauge_groups: Vec::new(),
            flavour: None,
            operators: Vec::new(),
            extensions: BTreeMap::new(),
        })
        .expect("an empty model definition is valid")
    }

    fn new(definition: ModelDefinition) -> Result<Self, ModelError> {
        let indexes = ModelIndexes::build(&definition)?;
        // Declare every parameter before parsing any expression: a parameter
        // can reference a later entry, and Symbolica fixes printers at creation.
        for parameter in &definition.parameters {
            Self::register_parameter_symbol(
                &parameter.name,
                parameter.texname.as_deref(),
                parameter.typstname.as_deref(),
            )?;
        }
        let mut parameters = definition
            .parameters
            .iter()
            .map(|parameter| {
                Ok(Parameter {
                    name: parameter.name.clone(),
                    texname: parameter.texname.clone(),
                    typstname: parameter.typstname.clone(),
                    lhablock: parameter.lhablock.clone(),
                    lhacode: parameter.lhacode.clone(),
                    nature: parameter.nature.clone(),
                    parameter_type: parameter.parameter_type.clone(),
                    value: parameter.value,
                    expression: parameter
                        .expression
                        .as_deref()
                        .map(|expression| {
                            parse_expression(
                                EntityKind::Parameter,
                                &parameter.name,
                                "expression",
                                expression,
                            )
                        })
                        .transpose()?,
                })
            })
            .collect::<Result<Vec<_>, ModelError>>()?;
        // Structural zeros come only from exact internal expressions. External
        // parameters remain adjustable even when their current value is zero.
        let mut zero_parameters = BTreeSet::from(["ZERO".to_owned()]);
        loop {
            let previous_len = zero_parameters.len();
            let replacements = zero_parameters
                .iter()
                .map(|name| literal_replacement(name, Atom::Zero))
                .collect::<Vec<_>>();
            zero_parameters.extend(
                parameters
                    .iter()
                    .filter(|parameter| {
                        parameter.nature == ParameterNature::Internal
                            && parameter.expression.as_ref().is_some_and(|expression| {
                                expression.replace_multiple(&replacements).is_zero()
                            })
                    })
                    .map(|parameter| parameter.name.clone()),
            );
            if zero_parameters.len() == previous_len {
                break;
            }
        }
        // A declared ZERO supplies the canonical mass/medium identity below.
        // Keep other parameter expressions intact, including width aliases.
        // Without that identity, retain the exact zero proof on the parameter.
        if !indexes.parameters.contains_key("ZERO") {
            for parameter in &mut parameters {
                if parameter.nature == ParameterNature::Internal
                    && parameter.expression.is_some()
                    && zero_parameters.contains(&parameter.name)
                {
                    parameter.expression = Some(Atom::Zero);
                }
            }
        }
        let zero_mass_replacements = definition
            .particles
            .iter()
            .flat_map(|particle| std::iter::once(&particle.mass).chain(&particle.mass_squared))
            .filter(|mass| zero_parameters.contains(*mass))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .map(|name| literal_replacement(name, Atom::Zero))
            .collect::<Vec<_>>();
        // A mass, a squared mass or a medium parameter that is exactly zero becomes `ZERO`, if the model has that
        // parameter; otherwise it keeps its own, whose expression is zero. So the particle and the propagator above agree.
        let or_zero = |name: &String| {
            zero_parameters
                .contains(name)
                .then(|| indexes.parameters.get("ZERO").copied())
                .flatten()
                .unwrap_or(indexes.parameters[name])
        };
        let particles = definition
            .particles
            .iter()
            .map(|particle| Particle {
                pdg_code: particle.pdg_code,
                name: particle.name.clone(),
                antiparticle: indexes.particles[&particle.antiname],
                spin: particle.spin,
                color: particle.color,
                mass: or_zero(&particle.mass),
                mass_squared: particle.mass_squared.as_ref().map(or_zero),
                width: indexes.parameters[&particle.width],
                chemical_potential: particle.chemical_potential.as_ref().map(or_zero),
                texname: particle.texname.clone(),
                antitexname: particle.antitexname.clone(),
                typstname: particle.typstname.clone(),
                antitypstname: particle.antitypstname.clone(),
                charge: particle.charge.clone(),
                ghost_number: particle.ghost_number,
                lepton_number: particle.lepton_number,
                y_charge: particle.y_charge.clone(),
                y_charge_right: particle.y_charge_right.clone(),
                propagating: particle.propagating,
                goldstone: particle.goldstone,
                propagator: particle
                    .propagator
                    .as_ref()
                    .map(|name| indexes.propagators[name]),
                statistics: particle.statistics,
                field_kind: particle.field_kind,
                source_of: particle
                    .source_of
                    .as_ref()
                    .map(|name| indexes.particles[name]),
                representations: particle.representations.clone(),
                multiplet: particle.multiplet.clone(),
            })
            .collect();
        let propagators = definition
            .propagators
            .iter()
            .map(|propagator| {
                Ok(Propagator {
                    name: propagator.name.clone(),
                    particle: indexes.particles[&propagator.particle],
                    numerator: parse_expression(
                        EntityKind::Propagator,
                        &propagator.name,
                        "numerator",
                        &propagator.numerator,
                    )?
                    .replace_multiple(&zero_mass_replacements),
                    denominator: parse_expression(
                        EntityKind::Propagator,
                        &propagator.name,
                        "denominator",
                        &propagator.denominator,
                    )?
                    .replace_multiple(&zero_mass_replacements),
                })
            })
            .collect::<Result<Vec<_>, ModelError>>()?;
        let lorentz_structures = definition
            .lorentz_structures
            .iter()
            .map(|lorentz| {
                Ok(LorentzStructure {
                    name: lorentz.name.clone(),
                    spins: lorentz.spins.clone(),
                    structure: parse_expression(
                        EntityKind::LorentzStructure,
                        &lorentz.name,
                        "structure",
                        &lorentz.structure,
                    )?,
                })
            })
            .collect::<Result<Vec<_>, ModelError>>()?;
        let couplings = definition
            .couplings
            .iter()
            .map(|coupling| {
                Ok(Coupling {
                    name: coupling.name.clone(),
                    expression: parse_expression(
                        EntityKind::Coupling,
                        &coupling.name,
                        "expression",
                        &coupling.expression,
                    )?,
                    orders: coupling.orders.clone(),
                    value: coupling.value,
                    laurent: coupling
                        .laurent
                        .as_ref()
                        .map(|laurent| LaurentSeries::from_definition(&coupling.name, laurent))
                        .transpose()?,
                    laurent_values: coupling
                        .laurent
                        .as_ref()
                        .map(|laurent| laurent.values.clone())
                        .unwrap_or_default(),
                })
            })
            .collect::<Result<Vec<_>, ModelError>>()?;
        let vertex_rules = definition
            .vertex_rules
            .iter()
            .map(|vertex| {
                Ok(VertexRule {
                    name: vertex.name.clone(),
                    particles: vertex
                        .particles
                        .iter()
                        .map(|name| indexes.particles[name])
                        .collect(),
                    color_structures: vertex
                        .color_structures
                        .iter()
                        .map(|expression| {
                            parse_expression(
                                EntityKind::VertexRule,
                                &vertex.name,
                                "color_structures",
                                expression,
                            )
                        })
                        .collect::<Result<Vec<_>, _>>()?,
                    lorentz_structures: vertex
                        .lorentz_structures
                        .iter()
                        .map(|name| indexes.lorentz_structures[name])
                        .collect(),
                    couplings: vertex
                        .couplings
                        .iter()
                        .map(|row| {
                            row.iter()
                                .map(|name| name.as_ref().map(|name| indexes.couplings[name]))
                                .collect()
                        })
                        .collect(),
                    loop_order: vertex.loop_order,
                    role: vertex.role,
                    operator: vertex.operator.as_ref().map(|name| indexes.operators[name]),
                    grassmann_order: vertex.grassmann_order.clone(),
                })
            })
            .collect::<Result<Vec<_>, ModelError>>()?;
        let functions = definition
            .functions
            .iter()
            .map(|function| {
                Ok(ModelFunction {
                    name: function.name.clone(),
                    arguments: function.arguments.clone(),
                    expression: function
                        .expression
                        .as_deref()
                        .map(|expression| {
                            parse_expression(
                                EntityKind::ModelFunction,
                                &function.name,
                                "expression",
                                expression,
                            )
                        })
                        .transpose()?,
                })
            })
            .collect::<Result<Vec<_>, ModelError>>()?;
        let form_factors = definition
            .form_factors
            .iter()
            .map(|form_factor| {
                Ok(ModelFormFactor {
                    name: form_factor.name.clone(),
                    type_name: form_factor.type_name.clone(),
                    value: form_factor
                        .value
                        .as_deref()
                        .map(|value| {
                            parse_expression(
                                EntityKind::FormFactor,
                                &form_factor.name,
                                "value",
                                value,
                            )
                        })
                        .transpose()?,
                })
            })
            .collect::<Result<Vec<_>, ModelError>>()?;
        let regularization = definition
            .regularization
            .as_ref()
            .map(Regularization::from_definition)
            .transpose()?;
        let gauge_groups = definition
            .gauge_groups
            .iter()
            .map(|group| GaugeGroup {
                name: group.name.clone(),
                kind: group.kind,
                n: group.n,
                coupling: group.coupling.as_ref().map(|name| indexes.parameters[name]),
                native: group.native,
            })
            .collect();
        let flavour = definition.flavour.as_ref().map(|flavour| Flavour {
            families: flavour.families,
            matrices: flavour
                .matrices
                .iter()
                .map(|matrix| FlavourMatrix {
                    name: matrix.name.clone(),
                    rows: matrix.rows,
                    cols: matrix.cols,
                    entries: matrix
                        .entries
                        .iter()
                        .map(|row| {
                            row.iter()
                                .map(|name| name.as_ref().map(|name| indexes.parameters[name]))
                                .collect()
                        })
                        .collect(),
                })
                .collect(),
        });
        let operators = definition
            .operators
            .iter()
            .map(|operator| Operator {
                name: operator.name.clone(),
                loop_order: operator.loop_order,
                role: operator.role,
                description: operator.description.clone(),
                definition: operator.definition.clone(),
            })
            .collect();
        let model = Self {
            schema_version: definition.schema_version,
            covariant_cut_multiplets: definition.covariant_cut_multiplets,
            name: definition.name,
            restriction: definition.restriction,
            orders: definition.orders,
            parameters,
            particles,
            propagators,
            lorentz_structures,
            couplings,
            vertex_rules,
            functions,
            form_factors,
            regularization,
            gauge_groups,
            flavour,
            operators,
            extensions: definition.extensions,
            indexes,
            coupling_replacement_rules: OnceLock::new(),
            fingerprint: OnceLock::new(),
        };
        model.validate_covariant_cut_multiplets()?;
        if model.schema_version.declares_semantics() {
            model.validate_declared_semantics(&definition.operators)?;
        }
        Ok(model)
    }

    /// Physical vector PDG -> [vector, Goldstone, ghost, antighost]. Equal masses do not infer a quartet.
    pub fn covariant_cut_multiplets(&self) -> &BTreeMap<i64, [i64; 4]> {
        &self.covariant_cut_multiplets
    }

    /// Invalidate the model identity before editing its covariant partner declarations.
    /// Call [`Self::validate_covariant_cut_multiplets`] after editing.
    pub fn covariant_cut_multiplets_mut(&mut self) -> &mut BTreeMap<i64, [i64; 4]> {
        self.fingerprint.take();
        &mut self.covariant_cut_multiplets
    }

    pub fn validate_covariant_cut_multiplets(&self) -> Result<(), ModelError> {
        let mut declared = BTreeSet::new();
        for (&physical, members) in &self.covariant_cut_multiplets {
            let invalid = |reason: &str| ModelValidationError::CovariantCutMultiplet {
                physical,
                reason: reason.to_owned(),
            };
            let particles = members
                .iter()
                .map(|pdg| self.particle_by_pdg(*pdg))
                .collect::<Result<Vec<_>, _>>()?;
            let vector = particles[0];
            let denominator = |particle: &Particle| -> Result<&Atom, ModelError> {
                let id = self.particle_id(&particle.name)?;
                let propagator = match particle.propagator {
                    Some(id) => self.propagator_by_id(id)?,
                    None => self
                        .propagators
                        .iter()
                        .find(|p| p.particle == id)
                        .ok_or_else(|| invalid("a quartet member has no propagator"))?,
                };
                Ok(&propagator.denominator)
            };
            let pole = denominator(vector)?;
            // Structural masslessness governs graph construction. A declared
            // massive quartet additionally needs a nonzero evaluated pole for
            // its physical longitudinal state, even when its mass is adjustable.
            let zero_pole = self
                .parameter_by_id(vector.mass)?
                .value
                .is_some_and(|mass| mass.re == 0.0 && mass.im == 0.0);
            if members[0] != physical
                || !vector.is_vector()
                || vector.is_massless(self)
                || zero_pole
                || vector.ghost_number != 0
                || particles[1].spin != 1
                || !particles[1].is_goldstone()
                || particles[1].ghost_number != 0
                || particles[2].spin != -1
                || particles[2].ghost_number != 1
                || particles[3].spin != -1
                || particles[3].ghost_number != -1
                || particles.iter().any(|p| {
                    p.mass != vector.mass || p.charge != vector.charge || p.color != vector.color
                })
                || members.iter().any(|pdg| !declared.insert(*pdg))
            {
                return Err(invalid("must contain one massive vector, its Goldstone, ghost and antighost with the same symbolic pole mass, charge and color").into());
            }
            for particle in &particles {
                if denominator(particle)? != pole {
                    return Err(invalid("members must have the same propagator denominator").into());
                }
            }
            let conjugate_vector = self.antiparticle(vector)?.pdg_code;
            let mut conjugate_members = particles
                .iter()
                .map(|p| self.antiparticle(p).map(|p| p.pdg_code))
                .collect::<Result<Vec<_>, _>>()?;
            conjugate_members.sort_unstable();
            let conjugate = self
                .covariant_cut_multiplets
                .get(&conjugate_vector)
                .map(|m| {
                    let mut m = m.to_vec();
                    m.sort_unstable();
                    m
                });
            if conjugate != Some(conjugate_members) {
                return Err(invalid("is not closed under particle conjugation").into());
            }
        }
        Ok(())
    }

    /// Covariant completeness acts on whole final-state multisets. Mixed
    /// vector/Goldstone states and the two ghost charges remain distinct;
    /// graph automorphisms supply their symmetry factors exactly once.
    pub fn covariant_cut_states(&self, states: &[Vec<i64>]) -> Result<Vec<Vec<i64>>, ModelError> {
        self.validate_covariant_cut_multiplets()?;
        if !states
            .iter()
            .flatten()
            .any(|pdg| self.covariant_cut_multiplets.contains_key(pdg))
        {
            return Ok(states.to_vec());
        }
        let mut expanded = BTreeSet::new();
        for state in states {
            let mut products = vec![Vec::new()];
            for pdg in state {
                let members = self
                    .covariant_cut_multiplets
                    .get(pdg)
                    .map_or_else(|| std::slice::from_ref(pdg), |members| members.as_slice());
                products = products
                    .into_iter()
                    .flat_map(|prefix| {
                        members.iter().map(move |member| {
                            let mut next = prefix.clone();
                            next.push(*member);
                            next
                        })
                    })
                    .collect();
            }
            for mut members in products {
                members.sort_unstable();
                expanded.insert(members);
            }
        }
        Ok(expanded.into_iter().collect())
    }

    /// What a JSON model has beyond version 1 of the model format: a
    /// `schema_version` other than 1, or else the first key of a version-2
    /// declaration. `None` for a model of version 1.
    ///
    /// A tool that knows only version 1 loses these parts without a message;
    /// it can ask here first.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    /// use serde_json::{Value, json};
    ///
    /// let mut model: Value = serde_json::from_str(&Model::phi4().to_json()?).unwrap();
    /// assert_eq!(Model::beyond_version_one(&model), None);
    /// model["vertex_rules"][0]["loop_order"] = json!(1);
    /// assert_eq!(
    ///     Model::beyond_version_one(&model).unwrap(),
    ///     "the key 'loop_order' in 'vertex_rules'"
    /// );
    /// model["schema_version"] = json!(2);
    /// assert_eq!(Model::beyond_version_one(&model).unwrap(), "'schema_version' 2");
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn beyond_version_one(model: &Value) -> Option<String> {
        match model.get("schema_version") {
            Some(version) if version.as_i64() != Some(1) => {
                return Some(format!("'schema_version' {version}"));
            }
            _ => {}
        }
        if let Some(key) = ModelDefinition::DECLARED_MODEL_KEYS
            .iter()
            .find(|key| model.get(**key).is_some())
        {
            return Some(format!("the key '{key}'"));
        }
        ModelDefinition::DECLARED_ENTRY_KEYS
            .iter()
            .find_map(|(list, keys)| {
                let entries = model.get(*list)?.as_array()?;
                let key = keys
                    .iter()
                    .find(|key| entries.iter().any(|entry| entry.get(**key).is_some()))?;
                Some(format!("the key '{key}' in '{list}'"))
            })
    }

    pub fn from_json(json: &str) -> Result<Self, ModelError> {
        Self::new(ModelDefinition::from_json_value(serde_json::from_str(
            json,
        )?)?)
    }

    pub fn from_path(path: impl AsRef<Path>) -> Result<Self, ModelError> {
        let path = path.as_ref();
        let json = fs::read_to_string(path).map_err(|source| ModelError::Read {
            path: path.to_path_buf(),
            source,
        })?;
        Self::from_json(&json)
    }

    pub fn to_json(&self) -> Result<String, ModelError> {
        Ok(serde_json::to_string(self)?)
    }

    pub fn to_json_pretty(&self) -> Result<String, ModelError> {
        Ok(serde_json::to_string_pretty(self)?)
    }

    pub fn write_json(&self, path: impl AsRef<Path>) -> Result<(), ModelError> {
        let path = path.as_ref();
        fs::write(path, self.to_json_pretty()?).map_err(|source| ModelError::Write {
            path: path.to_path_buf(),
            source,
        })
    }

    fn definition(&self) -> ModelDefinition {
        ModelDefinition {
            schema_version: self.schema_version,
            name: self.name.clone(),
            restriction: self.restriction.clone(),
            covariant_cut_multiplets: self.covariant_cut_multiplets.clone(),
            orders: self.orders.clone(),
            parameters: self
                .parameters
                .iter()
                .map(|parameter| ParameterDefinition {
                    name: parameter.name.clone(),
                    texname: parameter.texname.clone(),
                    typstname: parameter.typstname.clone(),
                    lhablock: parameter.lhablock.clone(),
                    lhacode: parameter.lhacode.clone(),
                    nature: parameter.nature.clone(),
                    parameter_type: parameter.parameter_type.clone(),
                    value: parameter.value,
                    expression: parameter.expression.as_ref().map(export_expression),
                })
                .collect(),
            particles: self
                .particles
                .iter()
                .map(|particle| ParticleDefinition {
                    pdg_code: particle.pdg_code,
                    name: particle.name.clone(),
                    antiname: self.particles[particle.antiparticle.index()].name.clone(),
                    spin: particle.spin,
                    color: particle.color,
                    mass: self.parameters[particle.mass.index()].name.clone(),
                    mass_squared: particle
                        .mass_squared
                        .map(|id| self.parameters[id.index()].name.clone()),
                    width: self.parameters[particle.width.index()].name.clone(),
                    chemical_potential: particle
                        .chemical_potential
                        .map(|id| self.parameters[id.index()].name.clone()),
                    texname: particle.texname.clone(),
                    antitexname: particle.antitexname.clone(),
                    typstname: particle.typstname.clone(),
                    antitypstname: particle.antitypstname.clone(),
                    charge: particle.charge.clone(),
                    ghost_number: particle.ghost_number,
                    lepton_number: particle.lepton_number,
                    y_charge: particle.y_charge.clone(),
                    y_charge_right: particle.y_charge_right.clone(),
                    propagating: particle.propagating,
                    goldstone: particle.goldstone,
                    propagator: particle
                        .propagator
                        .map(|id| self.propagators[id.index()].name.clone()),
                    statistics: particle.statistics,
                    field_kind: particle.field_kind,
                    source_of: particle
                        .source_of
                        .map(|id| self.particles[id.index()].name.clone()),
                    representations: particle.representations.clone(),
                    multiplet: particle.multiplet.clone(),
                })
                .collect(),
            propagators: self
                .propagators
                .iter()
                .map(|propagator| PropagatorDefinition {
                    name: propagator.name.clone(),
                    particle: self.particles[propagator.particle.index()].name.clone(),
                    numerator: export_expression(&propagator.numerator),
                    denominator: export_expression(&propagator.denominator),
                })
                .collect(),
            lorentz_structures: self
                .lorentz_structures
                .iter()
                .map(|lorentz| LorentzStructureDefinition {
                    name: lorentz.name.clone(),
                    spins: lorentz.spins.clone(),
                    structure: export_expression(&lorentz.structure),
                })
                .collect(),
            couplings: self
                .couplings
                .iter()
                .map(|coupling| CouplingDefinition {
                    name: coupling.name.clone(),
                    expression: export_expression(&coupling.expression),
                    orders: coupling.orders.clone(),
                    value: coupling.value,
                    laurent: coupling
                        .laurent
                        .as_ref()
                        .map(|laurent| laurent.definition(&coupling.laurent_values)),
                })
                .collect(),
            vertex_rules: self
                .vertex_rules
                .iter()
                .map(|vertex| VertexRuleDefinition {
                    name: vertex.name.clone(),
                    particles: vertex
                        .particles
                        .iter()
                        .map(|id| self.particles[id.index()].name.clone())
                        .collect(),
                    color_structures: vertex
                        .color_structures
                        .iter()
                        .map(export_expression)
                        .collect(),
                    lorentz_structures: vertex
                        .lorentz_structures
                        .iter()
                        .map(|id| self.lorentz_structures[id.index()].name.clone())
                        .collect(),
                    couplings: vertex
                        .couplings
                        .iter()
                        .map(|row| {
                            row.iter()
                                .map(|id| id.map(|id| self.couplings[id.index()].name.clone()))
                                .collect()
                        })
                        .collect(),
                    loop_order: vertex.loop_order,
                    role: vertex.role,
                    operator: vertex
                        .operator
                        .map(|id| self.operators[id.index()].name.clone()),
                    grassmann_order: vertex.grassmann_order.clone(),
                })
                .collect(),
            functions: self
                .functions
                .iter()
                .map(|function| ModelFunctionDefinition {
                    name: function.name.clone(),
                    arguments: function.arguments.clone(),
                    expression: function.expression.as_ref().map(export_expression),
                })
                .collect(),
            form_factors: self
                .form_factors
                .iter()
                .map(|form_factor| ModelFormFactorDefinition {
                    name: form_factor.name.clone(),
                    type_name: form_factor.type_name.clone(),
                    value: form_factor.value.as_ref().map(export_expression),
                })
                .collect(),
            regularization: self.regularization.as_ref().map(Regularization::definition),
            gauge_groups: self
                .gauge_groups
                .iter()
                .map(|group| GaugeGroupDefinition {
                    name: group.name.clone(),
                    kind: group.kind,
                    n: group.n,
                    coupling: group
                        .coupling
                        .map(|id| self.parameters[id.index()].name.clone()),
                    native: group.native,
                })
                .collect(),
            flavour: self.flavour.as_ref().map(|flavour| FlavourDefinition {
                families: flavour.families,
                matrices: flavour
                    .matrices
                    .iter()
                    .map(|matrix| FlavourMatrixDefinition {
                        name: matrix.name.clone(),
                        rows: matrix.rows,
                        cols: matrix.cols,
                        entries: matrix
                            .entries
                            .iter()
                            .map(|row| {
                                row.iter()
                                    .map(|id| id.map(|id| self.parameters[id.index()].name.clone()))
                                    .collect()
                            })
                            .collect(),
                    })
                    .collect(),
            }),
            operators: self
                .operators
                .iter()
                .enumerate()
                .map(|(index, operator)| OperatorDefinition {
                    name: operator.name.clone(),
                    loop_order: operator.loop_order,
                    role: operator.role,
                    description: operator.description.clone(),
                    definition: operator.definition.clone(),
                    vertex_rules: self
                        .operator_vertex_rules(OperatorId(index))
                        .map(|id| self.vertex_rules[id.index()].name.clone())
                        .collect(),
                })
                .collect(),
            extensions: self.extensions.clone(),
        }
    }

    #[cfg(test)]
    pub(crate) fn into_definition(self) -> ModelDefinition {
        self.definition()
    }

    pub fn fingerprint(&self) -> ModelFingerprint {
        *self.fingerprint.get_or_init(|| {
            let bytes = serde_json::to_vec(&self.definition())
                .expect("canonical model definitions are always JSON serializable");
            ModelFingerprint(*blake3::hash(&bytes).as_bytes())
        })
    }

    /// Remove parameters and interactions that evaluate to zero, rebuilding
    /// all typed identifiers atomically after compaction.
    pub fn simplify_zero_values(&mut self) -> Result<(), ModelError> {
        let mut definition = self.definition();
        for parameter in &mut definition.parameters {
            if parameter.nature == ParameterNature::External
                && parameter
                    .value
                    .is_some_and(|value| value.re == 0.0 && value.im == 0.0)
            {
                parameter.nature = ParameterNature::Internal;
                parameter.expression = Some("0".to_owned());
            }
        }
        let zero_couplings = self
            .couplings()
            .iter()
            .filter(|coupling| {
                coupling
                    .value
                    .is_some_and(|value| value.re == 0.0 && value.im == 0.0)
            })
            .map(|coupling| coupling.name.clone())
            .collect::<BTreeSet<_>>();
        for vertex in &mut definition.vertex_rules {
            for coupling in vertex.couplings.iter_mut().flatten() {
                if coupling
                    .as_ref()
                    .is_some_and(|name| zero_couplings.contains(name))
                {
                    *coupling = None;
                }
            }
        }
        definition
            .vertex_rules
            .retain(|vertex| vertex.couplings.iter().flatten().any(Option::is_some));
        definition
            .couplings
            .retain(|coupling| !zero_couplings.contains(&coupling.name));
        *self = Self::new(definition)?;
        Ok(())
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn restriction(&self) -> Option<&str> {
        self.restriction.as_deref()
    }

    /// Return an independently validated model with updated restriction metadata.
    ///
    /// The original model is left unchanged, and the returned model has its own
    /// canonical fingerprint. This keeps restriction changes from bypassing the
    /// model's validation and indexing boundary.
    pub fn with_restriction(&self, restriction: Option<String>) -> Result<Self, ModelError> {
        let mut definition = self.definition();
        definition.restriction = restriction;
        Self::new(definition)
    }

    pub fn orders(&self) -> &[Order] {
        &self.orders
    }

    pub fn parameters(&self) -> &[Parameter] {
        &self.parameters
    }

    pub fn particles(&self) -> &[Particle] {
        &self.particles
    }

    pub fn propagators(&self) -> &[Propagator] {
        &self.propagators
    }

    pub fn lorentz_structures(&self) -> &[LorentzStructure] {
        &self.lorentz_structures
    }

    pub fn couplings(&self) -> &[Coupling] {
        &self.couplings
    }

    pub fn vertex_rules(&self) -> &[VertexRule] {
        &self.vertex_rules
    }

    pub fn functions(&self) -> &[ModelFunction] {
        &self.functions
    }

    pub fn form_factors(&self) -> &[ModelFormFactor] {
        &self.form_factors
    }

    /// The format version the model was read with or will be written as.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::{Model, SchemaVersion};
    ///
    /// assert_eq!(Model::standard_model().schema_version(), SchemaVersion::V1);
    /// ```
    pub fn schema_version(&self) -> SchemaVersion {
        self.schema_version
    }

    /// The declared regulator and conventions, if any.
    ///
    /// # Examples
    ///
    /// See [`Regularization`].
    ///
    /// ```
    /// assert!(feynkit_model::Model::phi4().regularization().is_none());
    /// ```
    pub fn regularization(&self) -> Option<&Regularization> {
        self.regularization.as_ref()
    }

    /// The declared gauge groups.
    ///
    /// # Examples
    ///
    /// See [`GaugeGroup`].
    ///
    /// ```
    /// assert!(feynkit_model::Model::phi4().gauge_groups().is_empty());
    /// ```
    pub fn gauge_groups(&self) -> &[GaugeGroup] {
        &self.gauge_groups
    }

    /// The typed index of a gauge group.
    ///
    /// # Errors
    ///
    /// Returns [`ModelError::NotFound`] for an undeclared name.
    ///
    /// # Examples
    ///
    /// See [`GaugeGroup`].
    ///
    /// ```
    /// assert!(feynkit_model::Model::phi4().gauge_group_id("SU3C").is_err());
    /// ```
    pub fn gauge_group_id(&self, name: &str) -> Result<GaugeGroupId, ModelError> {
        self.lookup_id(EntityKind::GaugeGroup, name, &self.indexes.gauge_groups)
    }

    /// The gauge group with the given name.
    ///
    /// # Errors
    ///
    /// Returns [`ModelError::NotFound`] for an undeclared name.
    ///
    /// # Examples
    ///
    /// See [`GaugeGroup`].
    ///
    /// ```
    /// assert!(feynkit_model::Model::phi4().gauge_group("SU3C").is_err());
    /// ```
    pub fn gauge_group(&self, name: &str) -> Result<&GaugeGroup, ModelError> {
        self.gauge_group_by_id(self.gauge_group_id(name)?)
    }

    /// The gauge group with the given typed index.
    ///
    /// # Errors
    ///
    /// Returns [`ModelError::NotFound`] for an index outside the model.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::{GaugeGroupId, Model};
    ///
    /// assert!(Model::phi4().gauge_group_by_id(GaugeGroupId::from_index(0)).is_err());
    /// ```
    pub fn gauge_group_by_id(&self, id: GaugeGroupId) -> Result<&GaugeGroup, ModelError> {
        self.gauge_groups
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::GaugeGroup, &id.index().to_string()))
    }

    /// The declared family structure, if any.
    ///
    /// # Examples
    ///
    /// See [`Flavour`].
    ///
    /// ```
    /// assert!(feynkit_model::Model::phi4().flavour().is_none());
    /// ```
    pub fn flavour(&self) -> Option<&Flavour> {
        self.flavour.as_ref()
    }

    /// The declared operators.
    ///
    /// # Examples
    ///
    /// See [`Operator`].
    ///
    /// ```
    /// assert!(feynkit_model::Model::phi4().operators().is_empty());
    /// ```
    pub fn operators(&self) -> &[Operator] {
        &self.operators
    }

    /// The typed index of an operator.
    ///
    /// # Errors
    ///
    /// Returns [`ModelError::NotFound`] for an undeclared name.
    ///
    /// # Examples
    ///
    /// See [`Operator`].
    ///
    /// ```
    /// assert!(feynkit_model::Model::phi4().operator_id("phi4").is_err());
    /// ```
    pub fn operator_id(&self, name: &str) -> Result<OperatorId, ModelError> {
        self.lookup_id(EntityKind::Operator, name, &self.indexes.operators)
    }

    /// The operator with the given name.
    ///
    /// # Errors
    ///
    /// Returns [`ModelError::NotFound`] for an undeclared name.
    ///
    /// # Examples
    ///
    /// See [`Operator`].
    ///
    /// ```
    /// assert!(feynkit_model::Model::phi4().operator("phi4").is_err());
    /// ```
    pub fn operator(&self, name: &str) -> Result<&Operator, ModelError> {
        self.operator_by_id(self.operator_id(name)?)
    }

    /// The operator with the given typed index.
    ///
    /// # Errors
    ///
    /// Returns [`ModelError::NotFound`] for an index outside the model.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::{Model, OperatorId};
    ///
    /// assert!(Model::phi4().operator_by_id(OperatorId::from_index(0)).is_err());
    /// ```
    pub fn operator_by_id(&self, id: OperatorId) -> Result<&Operator, ModelError> {
        self.operators
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::Operator, &id.index().to_string()))
    }

    /// The vertex rules that name `operator`, in model order.
    ///
    /// # Examples
    ///
    /// See [`Operator`].
    ///
    /// ```
    /// use feynkit_model::{Model, OperatorId};
    ///
    /// assert_eq!(Model::phi4().operator_vertex_rules(OperatorId::from_index(0)).count(), 0);
    /// ```
    pub fn operator_vertex_rules(
        &self,
        operator: OperatorId,
    ) -> impl Iterator<Item = VertexRuleId> + '_ {
        self.vertex_rules
            .iter()
            .enumerate()
            .filter(move |(_, rule)| rule.operator == Some(operator))
            .map(|(index, _)| VertexRuleId(index))
    }

    /// Tool-owned annotations, preserved verbatim and never interpreted.
    ///
    /// Keys name the tool that wrote them (for example `hepkit_renorm`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// let mut value: serde_json::Value = serde_json::from_str(&Model::phi4().to_json()?).unwrap();
    /// value["schema_version"] = 2.into();
    /// value["extensions"] = serde_json::json!({"writer": {"run": 7}});
    /// let model = Model::from_json(&value.to_string())?;
    /// assert_eq!(model.extensions()["writer"]["run"], 7);
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn extensions(&self) -> &BTreeMap<String, Value> {
        &self.extensions
    }

    /// Extract e from minimally coupled photon–matter vertices. No parameter or
    /// vertex names are assumed: normalize the full Lorentz coefficient by i Q.
    fn unit_electric_charge(&self) -> Result<Atom, ModelError> {
        let mut result: Option<Atom> = None;
        for vertex in &self.vertex_rules {
            if vertex.particles.len() != 3 {
                continue;
            }
            let particles: Vec<_> = vertex
                .particles
                .iter()
                .map(|id| &self.particles[id.index()])
                .collect();
            let Some(photon) = particles
                .iter()
                .position(|p| p.pdg_code == 22 && p.spin == 3 && p.charge.is_zero())
            else {
                continue;
            };
            let Some(matter) = particles.iter().position(|p| {
                p.pdg_code > 0
                    && !p.charge.is_zero()
                    && p.ghost_number == 0
                    && matches!(p.spin, 1 | 2)
            }) else {
                continue;
            };
            let anti = 3 - photon - matter;
            if particles[matter].antiparticle != vertex.particles[anti] {
                continue;
            }
            let parse = |expression: &str| {
                parse_expression(
                    EntityKind::VertexRule,
                    &vertex.name,
                    "structure",
                    expression,
                )
            };
            let (a, p, v) = (anti + 1, matter + 1, photon + 1);
            let reference = if particles[matter].spin == 2 {
                parse(&format!("Gamma(idx(1,{v}),idx(1,{a}),idx(1,{p}))"))?
            } else {
                parse(&format!("P(idx(1,{v}),idx(1,{p}))"))?
            };
            let structure = if particles[matter].spin == 2 {
                reference.clone()
            } else {
                &reference - parse(&format!("P(idx(1,{v}),idx(1,{a}))"))?
            };
            let colors = if particles[matter].color == 1 {
                vec![Atom::num(1)]
            } else {
                vec![
                    parse(&format!("Identity({a},{p})"))?,
                    parse(&format!("Identity({p},{a})"))?,
                ]
            };
            // Only the color identity is part of an electromagnetic vertex.
            // Keep all Lorentz components together, including split projectors.
            if !vertex
                .color_structures
                .iter()
                .all(|color| colors.contains(color))
            {
                continue;
            }
            let mut interaction = Atom::Zero;
            for row in &vertex.couplings {
                for (lorentz, coupling) in vertex.lorentz_structures.iter().zip(row) {
                    if let Some(coupling) = coupling {
                        interaction += &self.lorentz_structures[lorentz.index()].structure
                            * &self.couplings[coupling.index()].expression;
                    }
                }
            }
            // `psibar gamma psi` has the antiparticle first. The coupling of a
            // rule that declares the particle first belongs to the monomial of
            // the other sign.
            if vertex.odd_leg_order(self) == [matter, anti] {
                interaction = -interaction;
            }
            let interaction = interaction.expand();
            let coefficient = interaction.coefficient(&reference);
            if coefficient.is_zero() || !(interaction - &coefficient * structure).expand().is_zero()
            {
                continue;
            }
            let candidate = (coefficient
                / (parse("1𝑖")? * Atom::num(particles[matter].charge.clone())))
            .together();
            if let Some(previous) = &result {
                if !(&candidate - previous).together().is_zero() {
                    return Err(ModelError::InconsistentElectricCharge {
                        model: self.name.clone(),
                    });
                }
            } else {
                result = Some(candidate);
            }
        }
        result.ok_or_else(|| ModelError::MissingElectricCharge {
            model: self.name.clone(),
        })
    }

    pub fn particle_id(&self, name: &str) -> Result<ParticleId, ModelError> {
        self.indexes
            .particles
            .get(name)
            .copied()
            .ok_or_else(|| self.not_found(EntityKind::Particle, name))
    }

    pub fn particle_id_by_pdg(&self, pdg: i64) -> Result<ParticleId, ModelError> {
        self.indexes
            .particles_by_pdg
            .get(&pdg)
            .copied()
            .ok_or_else(|| self.not_found(EntityKind::Particle, &pdg.to_string()))
    }

    pub fn particle(&self, name: &str) -> Result<&Particle, ModelError> {
        self.particle_by_id(self.particle_id(name)?)
    }

    pub fn particle_by_pdg(&self, pdg: i64) -> Result<&Particle, ModelError> {
        self.particle_by_id(self.particle_id_by_pdg(pdg)?)
    }

    pub fn particle_by_id(&self, id: ParticleId) -> Result<&Particle, ModelError> {
        self.particles
            .get(id.0)
            .ok_or_else(|| self.not_found(EntityKind::Particle, &id.0.to_string()))
    }

    pub fn particle_id_at(&self, index: usize) -> Result<ParticleId, ModelError> {
        self.particle_by_id(ParticleId(index))?;
        Ok(ParticleId(index))
    }

    pub fn antiparticle(&self, particle: &Particle) -> Result<&Particle, ModelError> {
        self.particle_by_id(particle.antiparticle)
    }

    pub fn particle_is_self_conjugate(&self, particle: ParticleId) -> bool {
        self.particle_by_id(particle)
            .is_ok_and(|record| record.antiparticle == particle)
    }

    pub fn particle_mass(&self, particle: ParticleId) -> Result<&Parameter, ModelError> {
        let particle = self.particle_by_id(particle)?;
        self.parameter_by_id(particle.mass)
    }

    pub fn particle_width(&self, particle: ParticleId) -> Result<&Parameter, ModelError> {
        let particle = self.particle_by_id(particle)?;
        self.parameter_by_id(particle.width)
    }

    pub fn particle_is_massless(&self, particle: ParticleId) -> bool {
        self.particle_by_id(particle)
            .is_ok_and(|particle| particle.is_massless(self))
    }

    pub fn parameter_id(&self, name: &str) -> Result<ParameterId, ModelError> {
        self.lookup_id(EntityKind::Parameter, name, &self.indexes.parameters)
    }

    pub fn parameter(&self, name: &str) -> Result<&Parameter, ModelError> {
        self.parameter_by_id(self.parameter_id(name)?)
    }

    pub fn parameter_by_id(&self, id: ParameterId) -> Result<&Parameter, ModelError> {
        self.parameters
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::Parameter, &id.index().to_string()))
    }

    pub fn coupling_id(&self, name: &str) -> Result<CouplingId, ModelError> {
        self.lookup_id(EntityKind::Coupling, name, &self.indexes.couplings)
    }

    pub fn coupling(&self, name: &str) -> Result<&Coupling, ModelError> {
        self.coupling_by_id(self.coupling_id(name)?)
    }

    pub fn coupling_by_id(&self, id: CouplingId) -> Result<&Coupling, ModelError> {
        self.couplings
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::Coupling, &id.index().to_string()))
    }

    /// Replace named UFO vertex coefficients by their analytic model expressions.
    ///
    /// Generated diagrams deliberately retain symbols such as `UFO::GC_11` so
    /// numerical consumers can use the model's precomputed coupling values.
    /// This non-mutating expansion is the explicit boundary for symbolic
    /// inspection and algebra in terms of the underlying model parameters.
    pub fn expand_couplings(&self, expression: &Atom) -> Atom {
        expression.replace_multiple(self.coupling_replacement_rules())
    }

    /// Expand internal analytic parameter definitions to their external inputs.
    ///
    /// Linnet orders the definitions by their dependencies, and Symbolica performs
    /// the exact substitutions. External parameters and internal parameters with
    /// only numerical values remain symbolic: this never reads a parameter card
    /// or converts binary64 defaults into symbolic constants.
    ///
    /// All internal analytic definitions must be acyclic, including unused ones.
    /// The cycle error lists definitions still blocked by a cycle, which may
    /// include definitions depending on that cycle. The model and input expression
    /// are unchanged, and applying this expansion twice gives the same result.
    pub fn expand_parameters(&self, expression: &Atom) -> Result<Atom, ModelError> {
        let mut builder = HedgeGraphBuilder::<(), _>::new();
        let definitions = self
            .parameters
            .iter()
            .filter(|parameter| parameter.nature == ParameterNature::Internal)
            .filter_map(|parameter| {
                parameter.expression.as_ref().map(|definition| {
                    let name = symbol!(&format!("UFO::{}", parameter.name));
                    (name, (builder.add_node(parameter), definition))
                })
            })
            .collect::<BTreeMap<_, _>>();
        for (node, definition) in definitions.values() {
            for dependency in definition.get_all_symbols(false) {
                if let Some((dependency_node, _)) = definitions.get(&dependency) {
                    builder.add_edge(*dependency_node, *node, (), Orientation::Default);
                }
            }
        }
        let graph: HedgeGraph<(), &Parameter> = builder.build();
        let order = graph.topo_sort_kahn(DirectionBasis::Underlying).map_err(
            |TopoError::NotDag {
                 remaining_nodes, ..
             }| {
                let mut parameters = remaining_nodes
                    .into_iter()
                    .map(|(node, _)| graph[node].name.clone())
                    .collect::<Vec<_>>();
                parameters.sort();
                ModelError::CyclicParameterDefinitions { parameters }
            },
        )?;
        let mut replacements = Vec::with_capacity(order.len());
        for node in order {
            let parameter = graph[node];
            let definition = parameter
                .expression
                .as_ref()
                .expect("dependency nodes contain analytic definitions");
            let expanded = definition.replace_multiple(&replacements);
            replacements.push(Replacement::new(
                Pattern::Literal(Atom::var(symbol!(&format!("UFO::{}", parameter.name)))),
                Pattern::Literal(expanded),
            ));
        }
        Ok(expression.replace_multiple(&replacements))
    }

    /// The rules [`Self::expand_couplings`] applies (a fixed, deterministic
    /// substitution list; the two-point rows of the beta ladder map their
    /// coefficients by it).
    pub fn coupling_replacement_rules(&self) -> &[Replacement] {
        self.coupling_replacement_rules.get_or_init(|| {
            self.couplings
                .iter()
                .map(|coupling| literal_replacement(&coupling.name, coupling.expression.clone()))
                .collect()
        })
    }

    pub fn order_id(&self, name: &str) -> Result<OrderId, ModelError> {
        self.lookup_id(EntityKind::Order, name, &self.indexes.orders)
    }

    pub fn order(&self, name: &str) -> Result<&Order, ModelError> {
        self.order_by_id(self.order_id(name)?)
    }

    pub fn order_by_id(&self, id: OrderId) -> Result<&Order, ModelError> {
        self.orders
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::Order, &id.index().to_string()))
    }

    pub fn propagator_id(&self, name: &str) -> Result<PropagatorId, ModelError> {
        self.lookup_id(EntityKind::Propagator, name, &self.indexes.propagators)
    }

    pub fn propagator(&self, name: &str) -> Result<&Propagator, ModelError> {
        self.propagator_by_id(self.propagator_id(name)?)
    }

    pub fn propagator_by_id(&self, id: PropagatorId) -> Result<&Propagator, ModelError> {
        self.propagators
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::Propagator, &id.index().to_string()))
    }

    /// Resolve a particle's explicit or default propagator, then its antiparticle's.
    /// The boolean records whether the template belongs to the antiparticle:
    /// it is then read on the reversed line, with its numerator slots swapped
    /// and the edge momentum negated during instantiation.
    pub fn particle_propagator(
        &self,
        particle: &Particle,
    ) -> Result<Option<(PropagatorId, bool)>, ModelError> {
        for (candidate, reversed) in [(particle, false), (self.antiparticle(particle)?, true)] {
            if let Some(id) = candidate.propagator {
                return Ok(Some((id, reversed)));
            }
            let particle_id = self.particle_id(&candidate.name)?;
            if let Some(index) = self
                .propagators
                .iter()
                .position(|p| p.particle == particle_id)
            {
                return Ok(Some((PropagatorId(index), reversed)));
            }
        }
        Ok(None)
    }

    pub fn propagator_id_at(&self, index: usize) -> Result<PropagatorId, ModelError> {
        self.propagator_by_id(PropagatorId(index))?;
        Ok(PropagatorId(index))
    }

    pub fn lorentz_structure_id(&self, name: &str) -> Result<LorentzStructureId, ModelError> {
        self.lookup_id(
            EntityKind::LorentzStructure,
            name,
            &self.indexes.lorentz_structures,
        )
    }

    pub fn lorentz_structure(&self, name: &str) -> Result<&LorentzStructure, ModelError> {
        self.lorentz_structure_by_id(self.lorentz_structure_id(name)?)
    }

    pub fn lorentz_structure_by_id(
        &self,
        id: LorentzStructureId,
    ) -> Result<&LorentzStructure, ModelError> {
        self.lorentz_structures
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::LorentzStructure, &id.index().to_string()))
    }

    pub fn vertex_rule_id(&self, name: &str) -> Result<VertexRuleId, ModelError> {
        self.indexes
            .vertex_rules
            .get(name)
            .copied()
            .ok_or_else(|| self.not_found(EntityKind::VertexRule, name))
    }

    pub fn vertex_rule(&self, name: &str) -> Result<&VertexRule, ModelError> {
        self.vertex_rule_by_id(self.vertex_rule_id(name)?)
    }

    pub fn vertex_rule_by_id(&self, id: VertexRuleId) -> Result<&VertexRule, ModelError> {
        self.vertex_rules
            .get(id.0)
            .ok_or_else(|| self.not_found(EntityKind::VertexRule, &id.0.to_string()))
    }

    pub fn vertex_rule_id_at(&self, index: usize) -> Result<VertexRuleId, ModelError> {
        self.vertex_rule_by_id(VertexRuleId(index))?;
        Ok(VertexRuleId(index))
    }

    pub fn function(&self, name: &str) -> Result<&ModelFunction, ModelError> {
        self.function_by_id(self.function_id(name)?)
    }

    pub fn function_id(&self, name: &str) -> Result<ModelFunctionId, ModelError> {
        self.lookup_id(EntityKind::ModelFunction, name, &self.indexes.functions)
    }

    pub fn function_by_id(&self, id: ModelFunctionId) -> Result<&ModelFunction, ModelError> {
        self.functions
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::ModelFunction, &id.index().to_string()))
    }

    pub fn form_factor(&self, name: &str) -> Result<&ModelFormFactor, ModelError> {
        self.form_factor_by_id(self.form_factor_id(name)?)
    }

    pub fn form_factor_id(&self, name: &str) -> Result<ModelFormFactorId, ModelError> {
        self.lookup_id(EntityKind::FormFactor, name, &self.indexes.form_factors)
    }

    pub fn form_factor_by_id(&self, id: ModelFormFactorId) -> Result<&ModelFormFactor, ModelError> {
        self.form_factors
            .get(id.index())
            .ok_or_else(|| self.not_found(EntityKind::FormFactor, &id.index().to_string()))
    }

    pub fn default_parameter_card(&self) -> Result<ParameterCard, ModelError> {
        self.parameters
            .iter()
            .filter(|parameter| parameter.nature == ParameterNature::External)
            .map(|parameter| {
                parameter
                    .value
                    .map(|value| (parameter.name.clone(), value))
                    .ok_or_else(|| ModelError::MissingCardValue {
                        name: parameter.name.clone(),
                    })
            })
            .collect()
    }

    /// Apply a parameter card atomically and invalidate dependent values not
    /// explicitly supplied by the card.
    ///
    /// Use [`Self::apply_parameter_card_with`] to recompute those values in the
    /// same atomic operation.
    pub fn apply_parameter_card(&mut self, card: &ParameterCard) -> Result<(), ModelError> {
        let updates =
            card.iter()
                .map(|(name, value)| {
                    let index =
                        self.indexes.parameters.get(name).copied().ok_or_else(|| {
                            ModelError::UnknownCardParameter { name: name.clone() }
                        })?;
                    Ok((index, *value))
                })
                .collect::<Result<Vec<_>, ModelError>>()?;

        if updates.is_empty() {
            return Ok(());
        }
        self.fingerprint.take();
        for parameter in &mut self.parameters {
            if parameter.nature == ParameterNature::Internal && parameter.expression.is_some() {
                parameter.value = None;
            }
        }
        for coupling in &mut self.couplings {
            coupling.value = None;
            coupling.laurent_values.clear();
        }
        for (index, value) in updates {
            self.parameters[index.index()].value = Some(value);
        }
        Ok(())
    }

    /// Recompute all expression-backed parameters and couplings atomically.
    pub fn recompute_with<E>(&mut self, evaluator: &mut E) -> Result<(), RecomputeError<E::Error>>
    where
        E: ModelEvaluator,
    {
        self.recompute_with_overrides(evaluator, &BTreeSet::new())
    }

    fn recompute_with_overrides<E>(
        &mut self,
        evaluator: &mut E,
        overrides: &BTreeSet<String>,
    ) -> Result<(), RecomputeError<E::Error>>
    where
        E: ModelEvaluator,
    {
        let request = self.evaluation_request(overrides);
        let evaluated = evaluator
            .evaluate(request)
            .map_err(RecomputeError::Evaluator)?;
        self.validate_evaluated_values(&evaluated, overrides)?;

        self.fingerprint.take();
        for parameter in &mut self.parameters {
            if parameter.nature == ParameterNature::Internal
                && parameter.expression.is_some()
                && !overrides.contains(&parameter.name)
            {
                parameter.value = evaluated.internal_parameters.get(&parameter.name).copied();
            }
        }
        for coupling in &mut self.couplings {
            coupling.value = evaluated.couplings.get(&coupling.name).copied();
            coupling.laurent_values = evaluated
                .laurent_couplings
                .get(&coupling.name)
                .cloned()
                .unwrap_or_default();
        }
        Ok(())
    }

    /// Apply parameter values and recompute all dependents as one atomic model
    /// update.
    pub fn apply_parameter_card_with<E>(
        &mut self,
        card: &ParameterCard,
        evaluator: &mut E,
    ) -> Result<(), RecomputeError<E::Error>>
    where
        E: ModelEvaluator,
    {
        let mut updated = self.clone();
        let overrides = card
            .keys()
            .filter(|name| {
                updated.indexes.parameters.get(*name).is_some_and(|index| {
                    let parameter = &updated.parameters[index.index()];
                    parameter.nature == ParameterNature::Internal && parameter.expression.is_some()
                })
            })
            .cloned()
            .collect();
        updated.apply_parameter_card(card)?;
        updated.recompute_with_overrides(evaluator, &overrides)?;
        *self = updated;
        Ok(())
    }

    fn evaluation_request(&self, overrides: &BTreeSet<String>) -> EvaluationRequest {
        let known_parameters = self
            .parameters
            .iter()
            .filter(|parameter| {
                parameter.nature == ParameterNature::External
                    || parameter.expression.is_none()
                    || overrides.contains(&parameter.name)
            })
            .filter_map(|parameter| parameter.value.map(|value| (parameter.name.clone(), value)))
            .collect();
        let internal_parameters = self
            .parameters
            .iter()
            .filter(|parameter| {
                parameter.nature == ParameterNature::Internal
                    && !overrides.contains(&parameter.name)
            })
            .filter_map(|parameter| {
                parameter
                    .expression
                    .as_ref()
                    .map(|expression| ModelExpression {
                        name: parameter.name.clone(),
                        expression: export_expression(expression),
                    })
            })
            .collect();
        let couplings = self
            .couplings
            .iter()
            .map(|coupling| ModelExpression {
                name: coupling.name.clone(),
                expression: export_expression(&coupling.expression),
            })
            .collect();
        EvaluationRequest {
            known_parameters,
            internal_parameters,
            couplings,
            functions: self
                .functions
                .iter()
                .map(|function| crate::EvaluationFunction {
                    name: function.name.clone(),
                    arguments: function.arguments.clone(),
                    expression: function.expression.as_ref().map(export_expression),
                })
                .collect(),
            form_factors: self
                .form_factors
                .iter()
                .map(|form_factor| crate::EvaluationFormFactor {
                    name: form_factor.name.clone(),
                    type_name: form_factor.type_name.clone(),
                    value: form_factor.value.as_ref().map(export_expression),
                })
                .collect(),
        }
    }

    fn validate_evaluated_values<E>(
        &self,
        evaluated: &EvaluatedValues,
        overrides: &BTreeSet<String>,
    ) -> Result<(), RecomputeError<E>>
    where
        E: std::error::Error + 'static,
    {
        for parameter in self.parameters.iter().filter(|parameter| {
            parameter.nature == ParameterNature::Internal
                && parameter.expression.is_some()
                && !overrides.contains(&parameter.name)
        }) {
            if !evaluated.internal_parameters.contains_key(&parameter.name) {
                return Err(RecomputeError::MissingValue {
                    kind: EntityKind::Parameter,
                    name: parameter.name.clone(),
                });
            }
        }
        for name in evaluated.internal_parameters.keys() {
            let Some(index) = self.indexes.parameters.get(name) else {
                return Err(RecomputeError::UnexpectedValue {
                    kind: EntityKind::Parameter,
                    name: name.clone(),
                });
            };
            let parameter = &self.parameters[index.index()];
            if parameter.nature != ParameterNature::Internal
                || parameter.expression.is_none()
                || overrides.contains(name)
            {
                return Err(RecomputeError::UnexpectedValue {
                    kind: EntityKind::Parameter,
                    name: name.clone(),
                });
            }
        }
        // A Laurent coupling has a pole: its coefficients may replace its value.
        for coupling in &self.couplings {
            if !evaluated.couplings.contains_key(&coupling.name)
                && !(coupling.laurent.is_some()
                    && evaluated.laurent_couplings.contains_key(&coupling.name))
            {
                return Err(RecomputeError::MissingValue {
                    kind: EntityKind::Coupling,
                    name: coupling.name.clone(),
                });
            }
        }
        // Coefficients belong to couplings with a Laurent series. Their
        // powers may differ from the stored ones when the evaluator reads
        // the evanescent tag as the regulator.
        for name in evaluated.laurent_couplings.keys() {
            if !self
                .indexes
                .couplings
                .get(name)
                .is_some_and(|index| self.couplings[index.index()].laurent.is_some())
            {
                return Err(RecomputeError::UnexpectedValue {
                    kind: EntityKind::Coupling,
                    name: name.clone(),
                });
            }
        }
        for name in evaluated.couplings.keys() {
            if !self.indexes.couplings.contains_key(name) {
                return Err(RecomputeError::UnexpectedValue {
                    kind: EntityKind::Coupling,
                    name: name.clone(),
                });
            }
        }
        Ok(())
    }

    fn lookup_id<I: Copy>(
        &self,
        kind: EntityKind,
        name: &str,
        index: &HashMap<String, I>,
    ) -> Result<I, ModelError> {
        index
            .get(name)
            .copied()
            .ok_or_else(|| self.not_found(kind, name))
    }

    fn not_found(&self, kind: EntityKind, key: &str) -> ModelError {
        ModelError::NotFound {
            model: self.name.clone(),
            kind,
            key: key.to_owned(),
        }
    }
}

impl Serialize for Model {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        self.definition().serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for Model {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let definition = ModelDefinition::from_json_value(Value::deserialize(deserializer)?)
            .map_err(de::Error::custom)?;
        Self::new(definition).map_err(de::Error::custom)
    }
}

impl ModelIndexes {
    fn build(definition: &ModelDefinition) -> Result<Self, ModelValidationError> {
        if definition.name.trim().is_empty() {
            return Err(ModelValidationError::EmptyModelName);
        }

        let orders = typed_index(
            EntityKind::Order,
            &definition.orders,
            |value| &value.name,
            OrderId,
        )?;
        let parameters = typed_index(
            EntityKind::Parameter,
            &definition.parameters,
            |value| &value.name,
            ParameterId,
        )?;
        let particles = typed_index(
            EntityKind::Particle,
            &definition.particles,
            |value| &value.name,
            ParticleId,
        )?;
        let propagators = typed_index(
            EntityKind::Propagator,
            &definition.propagators,
            |value| &value.name,
            PropagatorId,
        )?;
        let lorentz_structures = typed_index(
            EntityKind::LorentzStructure,
            &definition.lorentz_structures,
            |value| &value.name,
            LorentzStructureId,
        )?;
        let couplings = typed_index(
            EntityKind::Coupling,
            &definition.couplings,
            |value| &value.name,
            CouplingId,
        )?;
        let vertex_rules = typed_index(
            EntityKind::VertexRule,
            &definition.vertex_rules,
            |value| &value.name,
            VertexRuleId,
        )?;
        let functions = typed_index(
            EntityKind::ModelFunction,
            &definition.functions,
            |value| &value.name,
            ModelFunctionId,
        )?;
        let form_factors = typed_index(
            EntityKind::FormFactor,
            &definition.form_factors,
            |value| &value.name,
            ModelFormFactorId,
        )?;
        let gauge_groups = typed_index(
            EntityKind::GaugeGroup,
            &definition.gauge_groups,
            |value| &value.name,
            GaugeGroupId,
        )?;
        let operators = typed_index(
            EntityKind::Operator,
            &definition.operators,
            |value| &value.name,
            OperatorId,
        )?;

        let mut particles_by_pdg = HashMap::new();
        for (index, particle) in definition.particles.iter().enumerate() {
            if particles_by_pdg
                .insert(particle.pdg_code, ParticleId(index))
                .is_some()
            {
                return Err(ModelValidationError::DuplicatePdg {
                    pdg: particle.pdg_code,
                });
            }
        }

        validate_parameters(&definition.parameters)?;
        validate_couplings(&definition.couplings, &orders)?;
        validate_particles(
            &definition.particles,
            &parameters,
            &particles,
            &definition.propagators,
            &propagators,
        )?;
        validate_propagators(&definition.propagators, &particles)?;
        validate_vertices(
            &definition.vertex_rules,
            &definition.particles,
            &particles,
            &definition.lorentz_structures,
            &lorentz_structures,
            &couplings,
        )?;
        validate_declaration_references(
            definition,
            &parameters,
            &particles,
            &vertex_rules,
            &operators,
        )?;

        Ok(Self {
            orders,
            parameters,
            particles,
            particles_by_pdg,
            propagators,
            lorentz_structures,
            couplings,
            vertex_rules,
            functions,
            form_factors,
            gauge_groups,
            operators,
        })
    }
}

/// Name references of the version-2 declarations. Empty for version-1
/// definitions, whose declarations were dropped before indexing.
fn validate_declaration_references(
    definition: &ModelDefinition,
    parameters: &HashMap<String, ParameterId>,
    particles: &HashMap<String, ParticleId>,
    vertex_rules: &HashMap<String, VertexRuleId>,
    operators: &HashMap<String, OperatorId>,
) -> Result<(), ModelValidationError> {
    for particle in &definition.particles {
        if let Some(target) = &particle.source_of {
            reference(
                EntityKind::Particle,
                &particle.name,
                "source_of",
                EntityKind::Particle,
                target,
                particles,
            )?;
        }
    }
    for vertex in &definition.vertex_rules {
        if let Some(operator) = &vertex.operator {
            reference(
                EntityKind::VertexRule,
                &vertex.name,
                "operator",
                EntityKind::Operator,
                operator,
                operators,
            )?;
        }
    }
    for operator in &definition.operators {
        for vertex in &operator.vertex_rules {
            reference(
                EntityKind::Operator,
                &operator.name,
                "vertex_rules",
                EntityKind::VertexRule,
                vertex,
                vertex_rules,
            )?;
        }
    }
    for group in &definition.gauge_groups {
        if let Some(coupling) = &group.coupling {
            reference(
                EntityKind::GaugeGroup,
                &group.name,
                "coupling",
                EntityKind::Parameter,
                coupling,
                parameters,
            )?;
        }
    }
    if let Some(flavour) = &definition.flavour {
        for matrix in &flavour.matrices {
            for entry in matrix.entries.iter().flatten().flatten() {
                reference(
                    EntityKind::Flavour,
                    &matrix.name,
                    "entries",
                    EntityKind::Parameter,
                    entry,
                    parameters,
                )?;
            }
        }
    }
    Ok(())
}

fn typed_index<T, I: Copy>(
    kind: EntityKind,
    values: &[T],
    name: impl Fn(&T) -> &str,
    id: impl Fn(usize) -> I,
) -> Result<HashMap<String, I>, ModelValidationError> {
    let mut result = HashMap::with_capacity(values.len());
    for (index, value) in values.iter().enumerate() {
        let name = name(value);
        if result.insert(name.to_owned(), id(index)).is_some() {
            return Err(ModelValidationError::DuplicateName {
                kind,
                name: name.to_owned(),
            });
        }
    }
    Ok(result)
}

fn validate_parameters(parameters: &[ParameterDefinition]) -> Result<(), ModelValidationError> {
    for parameter in parameters {
        match parameter.nature {
            ParameterNature::External if parameter.value.is_none() => {
                return Err(ModelValidationError::ExternalParameterWithoutValue {
                    name: parameter.name.clone(),
                });
            }
            ParameterNature::Internal
                if parameter.value.is_none() && parameter.expression.is_none() =>
            {
                return Err(ModelValidationError::UnresolvedInternalParameter {
                    name: parameter.name.clone(),
                });
            }
            ParameterNature::External | ParameterNature::Internal => {}
        }
    }
    Ok(())
}

fn validate_couplings(
    couplings: &[CouplingDefinition],
    orders: &HashMap<String, OrderId>,
) -> Result<(), ModelValidationError> {
    for coupling in couplings {
        for order in coupling.orders.keys() {
            reference(
                EntityKind::Coupling,
                &coupling.name,
                "orders",
                EntityKind::Order,
                order,
                orders,
            )?;
        }
    }
    Ok(())
}

fn validate_particles(
    particles: &[ParticleDefinition],
    parameters: &HashMap<String, ParameterId>,
    particle_names: &HashMap<String, ParticleId>,
    propagator_definitions: &[PropagatorDefinition],
    propagators: &HashMap<String, PropagatorId>,
) -> Result<(), ModelValidationError> {
    for particle in particles {
        reference(
            EntityKind::Particle,
            &particle.name,
            "mass",
            EntityKind::Parameter,
            &particle.mass,
            parameters,
        )?;
        reference(
            EntityKind::Particle,
            &particle.name,
            "width",
            EntityKind::Parameter,
            &particle.width,
            parameters,
        )?;
        if let Some(name) = &particle.mass_squared {
            reference(
                EntityKind::Particle,
                &particle.name,
                "mass_squared",
                EntityKind::Parameter,
                name,
                parameters,
            )?;
        }
        if let Some(name) = &particle.chemical_potential {
            reference(
                EntityKind::Particle,
                &particle.name,
                "chemical_potential",
                EntityKind::Parameter,
                name,
                parameters,
            )?;
        }
        let antiparticle_id = *reference(
            EntityKind::Particle,
            &particle.name,
            "antiname",
            EntityKind::Particle,
            &particle.antiname,
            particle_names,
        )?;
        let antiparticle = &particles[antiparticle_id.0];
        if antiparticle.antiname != particle.name {
            return Err(ModelValidationError::NonReciprocalAntiparticle {
                particle: particle.name.clone(),
                antiparticle: antiparticle.name.clone(),
                actual_antiparticle: antiparticle.antiname.clone(),
            });
        }
        if let Some(propagator) = &particle.propagator {
            let propagator_index = *reference(
                EntityKind::Particle,
                &particle.name,
                "propagator",
                EntityKind::Propagator,
                propagator,
                propagators,
            )?;
            let propagator_definition = &propagator_definitions[propagator_index.index()];
            if propagator_definition.particle != particle.name {
                return Err(ModelValidationError::PropagatorParticleMismatch {
                    particle: particle.name.clone(),
                    propagator: propagator.clone(),
                    propagator_particle: propagator_definition.particle.clone(),
                });
            }
        }
    }
    Ok(())
}

fn validate_propagators(
    propagators: &[PropagatorDefinition],
    particles: &HashMap<String, ParticleId>,
) -> Result<(), ModelValidationError> {
    for propagator in propagators {
        reference(
            EntityKind::Propagator,
            &propagator.name,
            "particle",
            EntityKind::Particle,
            &propagator.particle,
            particles,
        )?;
    }
    Ok(())
}

fn validate_vertices(
    vertices: &[VertexRuleDefinition],
    particle_definitions: &[ParticleDefinition],
    particles: &HashMap<String, ParticleId>,
    lorentz_definitions: &[LorentzStructureDefinition],
    lorentz_structures: &HashMap<String, LorentzStructureId>,
    couplings: &HashMap<String, CouplingId>,
) -> Result<(), ModelValidationError> {
    for vertex in vertices {
        let mut particle_spins = Vec::with_capacity(vertex.particles.len());
        for particle in &vertex.particles {
            let particle_id = *reference(
                EntityKind::VertexRule,
                &vertex.name,
                "particles",
                EntityKind::Particle,
                particle,
                particles,
            )?;
            particle_spins.push(particle_definitions[particle_id.0].spin);
        }
        for lorentz_structure in &vertex.lorentz_structures {
            let lorentz_index = *reference(
                EntityKind::VertexRule,
                &vertex.name,
                "lorentz_structures",
                EntityKind::LorentzStructure,
                lorentz_structure,
                lorentz_structures,
            )?;
            let lorentz_spins = &lorentz_definitions[lorentz_index.index()].spins;
            if lorentz_spins != &particle_spins {
                return Err(ModelValidationError::LorentzSpinMismatch {
                    vertex: vertex.name.clone(),
                    lorentz_structure: lorentz_structure.clone(),
                    particle_spins,
                    lorentz_spins: lorentz_spins.clone(),
                });
            }
        }
        if vertex.couplings.len() != vertex.color_structures.len() {
            return Err(ModelValidationError::CouplingRowCount {
                name: vertex.name.clone(),
                expected: vertex.color_structures.len(),
                actual: vertex.couplings.len(),
            });
        }
        for (row, entries) in vertex.couplings.iter().enumerate() {
            if entries.len() != vertex.lorentz_structures.len() {
                return Err(ModelValidationError::CouplingColumnCount {
                    name: vertex.name.clone(),
                    row,
                    expected: vertex.lorentz_structures.len(),
                    actual: entries.len(),
                });
            }
            for coupling in entries.iter().flatten() {
                reference(
                    EntityKind::VertexRule,
                    &vertex.name,
                    "couplings",
                    EntityKind::Coupling,
                    coupling,
                    couplings,
                )?;
            }
        }
    }
    Ok(())
}

fn reference<'a, V>(
    kind: EntityKind,
    name: &str,
    field: &'static str,
    target_kind: EntityKind,
    target: &str,
    index: &'a HashMap<String, V>,
) -> Result<&'a V, ModelValidationError> {
    index
        .get(target)
        .ok_or_else(|| ModelValidationError::UnknownReference {
            kind,
            name: name.to_owned(),
            field,
            target_kind,
            target: target.to_owned(),
        })
}

/// The replacement of the parameter or the coupling `name` by `value`. The name stands for itself also if it ends in `_`,
/// where a pattern would take it for a wildcard.
fn literal_replacement(name: &str, value: Atom) -> Replacement {
    Replacement::new(
        Pattern::Literal(Atom::var(symbol!(&format!("UFO::{name}")))),
        Pattern::Literal(value),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model_json(coupling_name: &str) -> String {
        format!(
            r#"{{
                "name": "scalar",
                "restriction": null,
                "orders": [{{"name":"QED","expansion_order":99,"hierarchy":1}}],
                "parameters": [{{
                    "name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal",
                    "parameter_type":"real","value":[0.0,0.0],"expression":null
                }},{{
                    "name":"mass","lhablock":"MASS","lhacode":[1],"nature":"external",
                    "parameter_type":"real","value":[1.0,0.0],"expression":null
                }},{{
                    "name":"double_mass","lhablock":null,"lhacode":null,"nature":"internal",
                    "parameter_type":"real","value":[2.0,0.0],"expression":"2*mass"
                }}],
                "particles": [{{
                    "pdg_code":1,"name":"s","antiname":"s","spin":1,"color":1,
                    "mass":"mass","width":"ZERO","texname":"s","antitexname":"s",
                    "charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0,
                    "propagating":false,"goldstoneboson":true,"propagator":"s_prop"
                }}],
                "propagators": [{{
                    "name":"s_prop","particle":"s","numerator":"1","denominator":"P^2-mass^2"
                }}],
                "lorentz_structures": [{{"name":"L1","spins":[1,1,1],"structure":"1"}}],
                "couplings": [{{"name":"GC1","expression":"double_mass","orders":[["QED",1]],"value":[2.0,0.0]}}],
                "vertex_rules": [{{
                    "name":"V1","particles":["s","s","s"],"color_structures":["1"],
                    "lorentz_structures":["L1"],"couplings":[["{coupling_name}"]]
                }}],
                "functions":[{{"name":"twice","arguments":["x"],"expression":"2*x"}}],
                "form_factors":[{{"name":"FF1","type":"complex","value":"twice(P(1)^2)"}}]
            }}"#
        )
    }

    #[test]
    fn binary_roundtrip_preserves_canonical_records_and_identity() {
        let model = Model::from_json(&model_json("GC1")).unwrap();
        let bytes = bincode::encode_to_vec(&model, bincode::config::standard()).unwrap();
        let (decoded, consumed): (Model, _) =
            bincode::decode_from_slice(&bytes, bincode::config::standard()).unwrap();
        assert_eq!(consumed, bytes.len());
        assert_eq!(decoded.fingerprint(), model.fingerprint());
        assert_eq!(decoded.to_json().unwrap(), model.to_json().unwrap());
        assert_eq!(decoded.particle("s").unwrap(), model.particle("s").unwrap());
    }

    #[test]
    fn chemical_potentials_preserve_adjustable_zeros_and_follow_exact_restrictions() {
        let mut definition: serde_json::Value = serde_json::from_str(&model_json("GC1")).unwrap();
        definition["parameters"][1]["value"] = serde_json::json!([0.0, 0.0]);
        definition["particles"][0]["chemical_potential"] = serde_json::json!("double_mass");
        let mut model = Model::from_json(&definition.to_string()).unwrap();
        let particle = model.particle("s").unwrap();
        assert!(!particle.symbolic_mass(&model).is_zero());
        assert!(!particle.is_massless(&model));
        assert_eq!(
            particle.chemical_potential,
            Some(model.parameter_id("double_mass").unwrap())
        );

        let bytes = bincode::encode_to_vec(&model, bincode::config::standard()).unwrap();
        let (restored, _): (Model, _) =
            bincode::decode_from_slice(&bytes, bincode::config::standard()).unwrap();
        assert_eq!(
            restored.particle("s").unwrap().chemical_potential,
            particle.chemical_potential
        );

        model.simplify_zero_values().unwrap();
        let particle = model.particle("s").unwrap();
        let zero = model.parameter_id("ZERO").unwrap();
        assert_eq!(particle.mass, zero);
        assert_eq!(particle.chemical_potential, Some(zero));
        assert!(particle.symbolic_mass(&model).is_zero());
        assert!(particle.is_massless(&model));
        assert_eq!(
            model.propagator("s_prop").unwrap().denominator,
            Atom::var(symbol!("UFO::P")).pow(2)
        );
    }

    #[test]
    fn rejects_unknown_chemical_potential_parameters() {
        let mut definition: serde_json::Value = serde_json::from_str(&model_json("GC1")).unwrap();
        definition["particles"][0]["chemical_potential"] = serde_json::json!("missing_mu");
        let error = Model::from_json(&definition.to_string())
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("chemical_potential") && error.contains("missing_mu"),
            "{error}"
        );
    }

    #[test]
    fn parses_ufo_json_and_builds_typed_indexes() {
        let model = Model::from_json(&model_json("GC1")).unwrap();

        let particle_id = model.particle_id_by_pdg(1).unwrap();
        assert_eq!(model.particle_by_id(particle_id).unwrap().name, "s");
        assert_eq!(
            model
                .antiparticle(model.particle("s").unwrap())
                .unwrap()
                .name,
            "s"
        );
        assert!(model.particle("s").unwrap().is_scalar());
        assert!(!model.particle("s").unwrap().is_propagating());
        assert!(model.particle("s").unwrap().is_goldstone());
        assert_eq!(
            model.particle("s").unwrap().propagator.map(|id| model
                .propagator_by_id(id)
                .unwrap()
                .name
                .as_str()),
            Some("s_prop")
        );
        assert_eq!(model.coupling("GC1").unwrap().orders["QED"], 1);
        assert_eq!(model.function("twice").unwrap().arguments, ["x"]);
        assert_eq!(
            model.form_factor("FF1").unwrap().type_name.as_deref(),
            Some("complex")
        );

        assert_eq!(
            model.order_by_id(model.order_id("QED").unwrap()).unwrap(),
            model.order("QED").unwrap()
        );
        assert_eq!(
            model
                .parameter_by_id(model.parameter_id("mass").unwrap())
                .unwrap(),
            model.parameter("mass").unwrap()
        );
        assert_eq!(
            model
                .propagator_by_id(model.propagator_id("s_prop").unwrap())
                .unwrap(),
            model.propagator("s_prop").unwrap()
        );
        assert_eq!(
            model
                .lorentz_structure_by_id(model.lorentz_structure_id("L1").unwrap())
                .unwrap(),
            model.lorentz_structure("L1").unwrap()
        );
        assert_eq!(
            model
                .coupling_by_id(model.coupling_id("GC1").unwrap())
                .unwrap(),
            model.coupling("GC1").unwrap()
        );
        assert_eq!(
            model
                .vertex_rule_by_id(model.vertex_rule_id("V1").unwrap())
                .unwrap(),
            model.vertex_rule("V1").unwrap()
        );
        assert_eq!(
            model
                .function_by_id(model.function_id("twice").unwrap())
                .unwrap(),
            model.function("twice").unwrap()
        );
        assert_eq!(
            model
                .form_factor_by_id(model.form_factor_id("FF1").unwrap())
                .unwrap(),
            model.form_factor("FF1").unwrap()
        );
    }

    #[test]
    fn fingerprints_are_independent_of_symbol_registration_order() {
        const ORDER: &str = "FEYNKIT_MODEL_FINGERPRINT_TEST_ORDER";
        if let Ok(order) = std::env::var(ORDER) {
            let names = if order == "forward" {
                ["Gamma", "Gamma5"]
            } else {
                ["Gamma5", "Gamma"]
            };
            for name in names {
                let _ = symbol!(&format!("UFO::{name}"));
            }
            let model = Model::standard_model();
            let restored = Model::from_json(&model.to_json().unwrap()).unwrap();
            assert_eq!(model.fingerprint(), restored.fingerprint());
            println!("MODEL_FINGERPRINT={}", model.fingerprint());
            return;
        }
        let fingerprints = ["forward", "reverse"].map(|order| {
            let result = std::process::Command::new(std::env::current_exe().unwrap())
                .args([
                    "--exact",
                    "model::tests::fingerprints_are_independent_of_symbol_registration_order",
                    "--nocapture",
                ])
                .env(ORDER, order)
                .output()
                .unwrap();
            assert!(
                result.status.success(),
                "{}",
                String::from_utf8_lossy(&result.stderr)
            );
            String::from_utf8(result.stdout)
                .unwrap()
                .lines()
                .find_map(|line| line.strip_prefix("MODEL_FINGERPRINT=").map(str::to_owned))
                .expect("the child must report the model fingerprint")
        });
        assert_eq!(fingerprints[0], fingerprints[1]);
    }

    #[test]
    fn model_round_trip_preserves_non_ufo_namespaces() {
        let mut definition = Model::from_json(&model_json("GC1")).unwrap().definition();
        definition.propagators[0].numerator =
            "mass+custom_model::mass+spenso::dot(custom_model::p,custom_model::p)".to_owned();
        let model = Model::new(definition).unwrap();
        let serialized = model.to_json().unwrap();
        let restored = Model::from_json(&serialized).unwrap();

        assert!(!serialized.contains("UFO::"));
        assert_eq!(restored.propagators(), model.propagators());
        assert_eq!(restored.fingerprint(), model.fingerprint());
        assert_eq!(
            model
                .with_restriction(Some("custom".to_owned()))
                .unwrap()
                .propagators(),
            model.propagators()
        );
    }

    #[test]
    fn fingerprints_distinguish_identical_names_in_different_namespaces() {
        let mut definition = Model::from_json(&model_json("GC1")).unwrap().definition();
        definition.propagators[0].numerator = "gauge_a::xi".to_owned();
        let first = Model::new(definition.clone()).unwrap();
        definition.propagators[0].numerator = "gauge_b::xi".to_owned();
        let second = Model::new(definition).unwrap();

        assert_ne!(first.propagators(), second.propagators());
        assert_ne!(first.fingerprint(), second.fingerprint());
    }

    #[test]
    fn fingerprints_follow_parameter_updates_and_recomputation() {
        let original = Model::from_json(&model_json("GC1")).unwrap();
        let original_fingerprint = original.fingerprint();
        let mut updated = original.clone();
        updated
            .apply_parameter_card(&ParameterCard::from_iter([(
                "mass".to_owned(),
                ComplexValue::new(3.0, 0.0),
            )]))
            .unwrap();
        let pending_fingerprint = updated.fingerprint();
        assert_ne!(pending_fingerprint, original_fingerprint);
        assert_eq!(
            pending_fingerprint,
            Model::from_json(&updated.to_json().unwrap())
                .unwrap()
                .fingerprint()
        );

        updated
            .recompute_with(&mut |_| {
                Ok::<_, std::convert::Infallible>(EvaluatedValues {
                    internal_parameters: BTreeMap::from([(
                        "double_mass".to_owned(),
                        ComplexValue::new(6.0, 0.0),
                    )]),
                    couplings: BTreeMap::from([("GC1".to_owned(), ComplexValue::new(6.0, 0.0))]),
                    laurent_couplings: Default::default(),
                })
            })
            .unwrap();
        assert_ne!(updated.fingerprint(), pending_fingerprint);
        assert_eq!(
            updated.fingerprint(),
            Model::from_json(&updated.to_json().unwrap())
                .unwrap()
                .fingerprint()
        );
        assert_eq!(original.fingerprint(), original_fingerprint);
    }

    #[test]
    fn fingerprints_follow_covariant_multiplet_edits() {
        let original = Model::standard_model();
        let original_fingerprint = original.fingerprint();
        let mut updated = original.clone();
        assert!(!updated.covariant_cut_multiplets().is_empty());
        updated.covariant_cut_multiplets_mut().clear();
        updated.validate_covariant_cut_multiplets().unwrap();
        assert_ne!(updated.fingerprint(), original_fingerprint);
        assert_eq!(
            updated.fingerprint(),
            Model::from_json(&updated.to_json().unwrap())
                .unwrap()
                .fingerprint()
        );
        assert_eq!(original.fingerprint(), original_fingerprint);
    }

    #[test]
    fn massive_covariant_multiplet_rejects_a_zero_evaluated_pole() {
        let mut model = Model::standard_model();
        model.validate_covariant_cut_multiplets().unwrap();
        model
            .apply_parameter_card(&ParameterCard::from_iter([(
                "MZ".to_owned(),
                ComplexValue::new(0.0, 0.0),
            )]))
            .unwrap();
        assert!(!model.particle_by_pdg(23).unwrap().is_massless(&model));
        assert!(model.validate_covariant_cut_multiplets().is_err());
        model
            .apply_parameter_card(&ParameterCard::from_iter([(
                "MZ".to_owned(),
                ComplexValue::new(3.0, 0.0),
            )]))
            .unwrap();
        model.validate_covariant_cut_multiplets().unwrap();
    }

    #[test]
    fn expands_named_couplings_without_mutating_the_source_expression() {
        let model = Model::from_json(&model_json("GC1")).unwrap();
        let named_coupling = Atom::var(symbol!("UFO::GC1"));
        let unknown_coupling = Atom::var(symbol!("UFO::GC_UNKNOWN"));
        let source = named_coupling.clone() * 2 + unknown_coupling.clone();

        let expanded = model.expand_couplings(&source);
        let expected = model.coupling("GC1").unwrap().expression.clone() * 2 + unknown_coupling;

        assert_eq!(expanded, expected);
        assert_eq!(
            source,
            named_coupling * 2 + Atom::var(symbol!("UFO::GC_UNKNOWN"))
        );
        assert_eq!(model.expand_couplings(&expanded), expanded);
    }

    #[test]
    fn expands_parameters_transitively_in_dependency_order_without_numeric_defaults() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        let mut derived = definition.parameters[2].clone();
        derived.name = "derived_mass".to_owned();
        derived.expression = Some("double_mass^2/3+mass".to_owned());
        // Put the dependent definition before its dependency deliberately.
        definition.parameters.insert(0, derived);
        let model = Model::from_json(&serde_json::to_string(&definition).unwrap()).unwrap();
        let fingerprint = model.fingerprint();
        let source = Atom::var(symbol!("UFO::derived_mass"))
            + Atom::var(symbol!("UFO::ZERO"))
            + Atom::var(symbol!("other_model::mass"));
        let original = source.clone();
        let mass = Atom::var(symbol!("UFO::mass"));
        let expected = (&mass * 2).pow(2) / 3
            + mass
            + Atom::var(symbol!("UFO::ZERO"))
            + Atom::var(symbol!("other_model::mass"));

        let expanded = model.expand_parameters(&source).unwrap();
        assert_eq!(expanded, expected);
        assert_eq!(model.expand_parameters(&expanded).unwrap(), expanded);
        assert_eq!(source, original);
        assert_eq!(model.fingerprint(), fingerprint);
        assert_eq!(
            model
                .expand_parameters(&model.expand_couplings(&Atom::var(symbol!("UFO::GC1"))))
                .unwrap(),
            Atom::var(symbol!("UFO::mass")) * 2
        );
    }

    #[test]
    fn parameter_expansion_rejects_self_cycles_even_for_unused_definitions() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        definition.parameters[2].expression = Some("double_mass".to_owned());
        let model = Model::from_json(&serde_json::to_string(&definition).unwrap()).unwrap();

        assert!(matches!(
            model.expand_parameters(&Atom::num(1)),
            Err(ModelError::CyclicParameterDefinitions { parameters })
                if parameters == ["double_mass"]
        ));
    }

    #[test]
    fn parameter_expansion_treats_trailing_underscores_as_literal_names() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        let mut external = definition.parameters[1].clone();
        external.name = "external_".to_owned();
        external.lhacode = Some(vec![999]);
        let mut derived = definition.parameters[2].clone();
        derived.name = "derived_".to_owned();
        derived.expression = Some("2*external_".to_owned());
        definition.parameters[2].expression = Some("derived_+mass".to_owned());
        definition.parameters.extend([external, derived]);
        let model = Model::from_json(&serde_json::to_string(&definition).unwrap()).unwrap();
        let unrelated = Atom::var(symbol!("other_model::unrelated_"));
        let source = Atom::var(symbol!("UFO::double_mass")) + &unrelated;
        let expected =
            Atom::var(symbol!("UFO::external_")) * 2 + Atom::var(symbol!("UFO::mass")) + unrelated;
        let expanded = model.expand_parameters(&source).unwrap();
        assert_eq!(expanded, expected);
        assert_eq!(model.expand_parameters(&expanded).unwrap(), expanded);
    }

    #[test]
    fn coupling_expansion_treats_trailing_underscores_as_literal_names() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC_")).unwrap();
        definition.couplings[0].name = "GC_".to_owned();
        let model = Model::from_json(&serde_json::to_string(&definition).unwrap()).unwrap();
        let mass = Atom::var(symbol!("UFO::mass"));
        let source = Atom::var(symbol!("UFO::GC_")) * &mass;
        let expected = Atom::var(symbol!("UFO::double_mass")) * &mass;
        assert_eq!(model.expand_couplings(&source), expected);
    }

    #[test]
    fn parameter_expansion_reports_cycles_and_definitions_blocked_by_them() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        definition.parameters[2].expression = Some("cycle_peer+mass".to_owned());
        let mut peer = definition.parameters[2].clone();
        peer.name = "cycle_peer".to_owned();
        peer.expression = Some("double_mass/2".to_owned());
        let mut dependent = peer.clone();
        dependent.name = "dependent".to_owned();
        dependent.expression = Some("cycle_peer^2".to_owned());
        definition.parameters.extend([peer, dependent]);
        let model = Model::from_json(&serde_json::to_string(&definition).unwrap()).unwrap();

        assert!(matches!(
            model.expand_parameters(&Atom::var(symbol!("UFO::dependent"))),
            Err(ModelError::CyclicParameterDefinitions { parameters })
                if parameters == ["cycle_peer", "dependent", "double_mass"]
        ));
    }

    #[test]
    fn restriction_updates_are_immutable_and_revalidated() {
        let model = Model::from_json(&model_json("GC1")).unwrap();
        let original_fingerprint = model.fingerprint();

        let restricted = model.with_restriction(Some("massless".to_owned())).unwrap();

        assert_eq!(model.restriction(), None);
        assert_eq!(model.fingerprint(), original_fingerprint);
        assert_eq!(restricted.restriction(), Some("massless"));
        assert_ne!(restricted.fingerprint(), original_fingerprint);
        assert_eq!(
            restricted.particle_id("s").unwrap(),
            model.particle_id("s").unwrap()
        );
    }

    #[test]
    fn rejects_unknown_vertex_couplings_with_context() {
        let error = Model::from_json(&model_json("missing")).unwrap_err();

        assert!(matches!(
            error,
            ModelError::Validation(ModelValidationError::UnknownReference {
                kind: EntityKind::VertexRule,
                target_kind: EntityKind::Coupling,
                ref name,
                ref target,
                ..
            }) if name == "V1" && target == "missing"
        ));
    }

    #[test]
    fn rejects_nonreciprocal_antiparticle_mappings() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        let mut antiparticle = definition.particles[0].clone();
        antiparticle.pdg_code = -1;
        antiparticle.name = "s~".to_owned();
        antiparticle.antiname = "s~".to_owned();
        antiparticle.propagator = None;
        definition.particles[0].antiname = antiparticle.name.clone();
        definition.particles.push(antiparticle);

        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::NonReciprocalAntiparticle {
                    ref particle,
                    ref antiparticle,
                    ref actual_antiparticle,
                }
            )) if particle == "s" && antiparticle == "s~" && actual_antiparticle == "s~"
        ));
    }

    #[test]
    fn rejects_propagators_owned_by_another_particle() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        let mut owner = definition.particles[0].clone();
        owner.pdg_code = 2;
        owner.name = "other".to_owned();
        owner.antiname = owner.name.clone();
        owner.propagator = None;
        definition.particles.push(owner);
        definition.propagators[0].particle = "other".to_owned();

        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::PropagatorParticleMismatch {
                    ref particle,
                    ref propagator,
                    ref propagator_particle,
                }
            )) if particle == "s" && propagator == "s_prop" && propagator_particle == "other"
        ));
    }

    #[test]
    fn rejects_lorentz_spins_that_disagree_with_vertex_particles() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        definition.lorentz_structures[0].spins = vec![2, 2, 2];

        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::LorentzSpinMismatch {
                    ref vertex,
                    ref lorentz_structure,
                    ref particle_spins,
                    ref lorentz_spins,
                }
            )) if vertex == "V1"
                && lorentz_structure == "L1"
                && particle_spins.as_slice() == [1, 1, 1]
                && lorentz_spins.as_slice() == [2, 2, 2]
        ));
    }

    #[test]
    fn parameter_card_round_trips_and_applies_atomically() {
        let mut model = Model::from_json(&model_json("GC1")).unwrap();
        let card = ParameterCard::from_json(r#"{"mass":[2.5,0.25]}"#).unwrap();
        assert_eq!(card.to_json().unwrap(), r#"{"mass":[2.5,0.25]}"#);

        model.apply_parameter_card(&card).unwrap();
        assert_eq!(
            model.parameter("mass").unwrap().value,
            Some(ComplexValue::new(2.5, 0.25))
        );
        assert_eq!(model.parameter("double_mass").unwrap().value, None);
        assert_eq!(model.coupling("GC1").unwrap().value, None);

        let normalized = ParameterCard::from_iter([
            ("mass".to_owned(), ComplexValue::new(3.0, 0.0)),
            ("double_mass".to_owned(), ComplexValue::new(6.0, 0.0)),
        ]);
        model.apply_parameter_card(&normalized).unwrap();
        assert_eq!(
            model.parameter("mass").unwrap().value,
            Some(ComplexValue::new(3.0, 0.0))
        );
        assert_eq!(
            model.parameter("double_mass").unwrap().value,
            Some(ComplexValue::new(6.0, 0.0))
        );
        assert_eq!(model.coupling("GC1").unwrap().value, None);

        let invalid = ParameterCard::from_iter([
            ("mass".to_owned(), ComplexValue::new(7.0, 0.0)),
            ("unknown".to_owned(), ComplexValue::new(0.0, 0.0)),
        ]);
        let before_invalid = model.to_json().unwrap();
        assert!(model.apply_parameter_card(&invalid).is_err());
        assert_eq!(model.to_json().unwrap(), before_invalid);
    }

    #[test]
    fn rejects_duplicate_function_and_form_factor_names() {
        let model = Model::from_json(&model_json("GC1")).unwrap();
        let mut definition = model.clone().into_definition();
        definition.functions.push(definition.functions[0].clone());
        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::DuplicateName {
                    kind: EntityKind::ModelFunction,
                    ref name,
                }
            )) if name == "twice"
        ));

        let mut definition = model.into_definition();
        definition
            .form_factors
            .push(definition.form_factors[0].clone());
        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::DuplicateName {
                    kind: EntityKind::FormFactor,
                    ref name,
                }
            )) if name == "FF1"
        ));
    }

    #[test]
    fn recomputes_card_updates_through_an_owned_evaluator_request() {
        let mut model = Model::from_json(&model_json("GC1")).unwrap();
        let card = ParameterCard::from_iter([("mass".to_owned(), ComplexValue::new(2.5, 0.25))]);
        let mut evaluator = |request: EvaluationRequest| {
            assert_eq!(
                request.known_parameters["mass"],
                ComplexValue::new(2.5, 0.25)
            );
            assert_eq!(
                request.known_parameters["ZERO"],
                ComplexValue::new(0.0, 0.0)
            );
            assert_eq!(
                request.internal_parameters,
                [ModelExpression {
                    name: "double_mass".to_owned(),
                    expression: "2*mass".to_owned(),
                }]
            );
            assert_eq!(
                request.couplings,
                [ModelExpression {
                    name: "GC1".to_owned(),
                    expression: "double_mass".to_owned(),
                }]
            );
            assert_eq!(
                request.functions,
                [crate::EvaluationFunction {
                    name: "twice".to_owned(),
                    arguments: vec!["x".to_owned()],
                    expression: Some("2*x".to_owned()),
                }]
            );
            assert_eq!(
                request.form_factors,
                [crate::EvaluationFormFactor {
                    name: "FF1".to_owned(),
                    type_name: Some("complex".to_owned()),
                    value: Some("twice((P(1))^2)".to_owned()),
                }]
            );
            Ok::<_, std::convert::Infallible>(EvaluatedValues {
                internal_parameters: BTreeMap::from([(
                    "double_mass".to_owned(),
                    ComplexValue::new(5.0, 0.5),
                )]),
                couplings: BTreeMap::from([("GC1".to_owned(), ComplexValue::new(5.0, 0.5))]),
                laurent_couplings: Default::default(),
            })
        };

        model
            .apply_parameter_card_with(&card, &mut evaluator)
            .unwrap();

        assert_eq!(
            model.parameter("mass").unwrap().value,
            Some(ComplexValue::new(2.5, 0.25))
        );
        assert_eq!(
            model.parameter("double_mass").unwrap().value,
            Some(ComplexValue::new(5.0, 0.5))
        );
        assert_eq!(
            model.coupling("GC1").unwrap().value,
            Some(ComplexValue::new(5.0, 0.5))
        );
    }

    #[test]
    fn normalized_internal_card_values_override_recomputation() {
        let mut model = Model::from_json(&model_json("GC1")).unwrap();
        let card = ParameterCard::from_iter([
            ("mass".to_owned(), ComplexValue::new(3.0, 0.0)),
            ("double_mass".to_owned(), ComplexValue::new(99.0, 0.0)),
        ]);
        let mut evaluator = |request: EvaluationRequest| {
            assert_eq!(
                request.known_parameters["double_mass"],
                ComplexValue::new(99.0, 0.0)
            );
            assert!(request.internal_parameters.is_empty());
            Ok::<_, std::convert::Infallible>(EvaluatedValues {
                internal_parameters: BTreeMap::new(),
                couplings: BTreeMap::from([("GC1".to_owned(), ComplexValue::new(99.0, 0.0))]),
                laurent_couplings: Default::default(),
            })
        };

        model
            .apply_parameter_card_with(&card, &mut evaluator)
            .unwrap();

        assert_eq!(
            model.parameter("double_mass").unwrap().value,
            Some(ComplexValue::new(99.0, 0.0))
        );
        assert_eq!(
            model.coupling("GC1").unwrap().value,
            Some(ComplexValue::new(99.0, 0.0))
        );
    }

    #[test]
    fn failed_recomputation_leaves_the_model_unchanged() {
        let mut model = Model::from_json(&model_json("GC1")).unwrap();
        let original = model.to_json().unwrap();
        let card = ParameterCard::from_iter([("mass".to_owned(), ComplexValue::new(7.0, 0.0))]);
        let mut evaluator = |_request: EvaluationRequest| {
            Err::<EvaluatedValues, _>(std::io::Error::other("evaluation failed"))
        };

        assert!(matches!(
            model.apply_parameter_card_with(&card, &mut evaluator),
            Err(RecomputeError::Evaluator(_))
        ));
        assert_eq!(model.to_json().unwrap(), original);

        let mut incomplete = |_request: EvaluationRequest| {
            Ok::<_, std::convert::Infallible>(EvaluatedValues {
                internal_parameters: BTreeMap::from([(
                    "double_mass".to_owned(),
                    ComplexValue::new(14.0, 0.0),
                )]),
                couplings: BTreeMap::new(),
                laurent_couplings: Default::default(),
            })
        };
        assert!(matches!(
            model.apply_parameter_card_with(&card, &mut incomplete),
            Err(RecomputeError::MissingValue {
                kind: EntityKind::Coupling,
                ref name,
            }) if name == "GC1"
        ));
        assert_eq!(model.to_json().unwrap(), original);
    }
}
