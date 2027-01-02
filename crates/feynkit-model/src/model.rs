use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::Path;
use std::sync::{LazyLock, OnceLock};

use linnet::half_edge::HedgeGraph;
use linnet::half_edge::algorithms::DirectionBasis;
use linnet::half_edge::algorithms::topological_order::TopoError;
use linnet::half_edge::builder::HedgeGraphBuilder;
use linnet::half_edge::involution::Orientation;
use linnet::permutation::Permutation;
use serde::de::IgnoredAny;
use serde::{Deserialize, Deserializer, Serialize, Serializer, de};
use symbolica::atom::{Atom, AtomCore, AtomView, NamespacedSymbol, Symbol, UserData};
use symbolica::domains::rational::Rational;
use symbolica::id::{Pattern, Replacement};
use symbolica::parser::ParseSettings;
use symbolica::printer::CanonicalOrderingSettings;
use symbolica::{function, symbol, try_symbol};
use symbolica_notation::MathMlSubset;

use crate::{
    ComplexValue, EntityKind, EvaluatedValues, EvaluationRequest, ModelError, ModelEvaluator,
    ModelExpression, ModelValidationError, ParameterCard, RecomputeError,
};

mod builtins;
mod format;
mod half_edge_index;
mod line_form;
mod parameter_print;
pub(crate) mod quantum_number;
mod quantum_number_token;
mod squared_mass;
mod tex_label;

use format::{FIRST_VERSION, Written};
pub use half_edge_index::{HalfEdgeIndexKind, HalfEdgeIndexSlot};
pub use line_form::LineForm;
use line_form::same_denominator;
pub use parameter_print::ParameterMathMl;
use tex_label::TexLabel;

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

impl Propagator {
    /// Whether the denominator is unchanged by reversing its momentum, written either as `P` or
    /// as `P(...)`.
    #[must_use]
    pub fn is_even_in_momentum(&self) -> bool {
        let momentum = Atom::var(symbol!("UFO::P"));
        let indexed = symbolica::function!(
            symbol!("UFO::P"),
            symbol!("feynkit_model::momentum_args___")
        );
        let reversed = self.denominator.replace_multiple(&[
            Replacement::new(momentum.to_pattern(), -&momentum),
            Replacement::new(indexed.to_pattern(), -&indexed),
        ]);
        same_denominator(&reversed, &self.denominator)
    }
}

/// The denominator `P^2 - squared_mass`.
fn standard_denominator(squared_mass: &Atom) -> Atom {
    function!(symbol!("UFO::P"), 1).pow(2) - squared_mass
}

/// The UFO convention stores twice the spin plus one (scalar = 1, spinor = 2,
/// vector = 3, and tensor = 5).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ParticleDefinition {
    pub pdg_code: i64,
    pub name: String,
    pub antiname: String,
    pub spin: i64,
    pub color: i64,
    pub mass: String,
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
    /// The parameter `X` of the denominator `P^2 - X`. See [`squared_mass`].
    #[serde(
        default,
        deserialize_with = "format::key_of_version_2",
        skip_serializing_if = "Option::is_none"
    )]
    pub mass_squared: Option<Option<String>>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct PropagatorDefinition {
    pub name: String,
    pub particle: String,
    pub numerator: String,
    pub denominator: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct LorentzStructureDefinition {
    pub name: String,
    pub spins: Vec<i64>,
    pub structure: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct CouplingDefinition {
    pub name: String,
    pub expression: String,
    #[serde(with = "vectorize")]
    pub orders: BTreeMap<String, usize>,
    #[serde(default, with = "crate::card::optional_complex")]
    pub value: Option<ComplexValue>,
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
#[serde(deny_unknown_fields)]
pub(crate) struct ParameterDefinition {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub texname: Option<String>,
    /// Native Typst math source (without dollar delimiters).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub typstname: Option<String>,
    /// Optional presentation MathML fragment for the symbolic parameter.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mathmlname: Option<String>,
    pub lhablock: Option<String>,
    pub lhacode: Option<Vec<usize>>,
    pub nature: ParameterNature,
    pub parameter_type: ParameterType,
    #[serde(default, with = "crate::card::optional_complex")]
    pub value: Option<ComplexValue>,
    pub expression: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Order {
    pub name: String,
    pub expansion_order: i64,
    pub hierarchy: i64,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct VertexRuleDefinition {
    pub name: String,
    pub particles: Vec<String>,
    pub color_structures: Vec<String>,
    pub lorentz_structures: Vec<String>,
    pub couplings: Vec<Vec<Option<String>>>,
    #[serde(
        default,
        deserialize_with = "format::key_of_version_2",
        skip_serializing_if = "Option::is_none"
    )]
    pub grassmann_order: Option<Option<Vec<usize>>>,
}

/// A callable function declared by a UFO model.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ModelFunctionDefinition {
    pub name: String,
    #[serde(default)]
    pub arguments: Vec<String>,
    pub expression: Option<String>,
}

/// Metadata for a UFO form factor.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ModelFormFactorDefinition {
    pub name: String,
    #[serde(rename = "type")]
    pub type_name: Option<String>,
    pub value: Option<String>,
}

/// Serializable data from which a validated [`Model`] is constructed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ModelDefinition {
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
    /// One of the supported versions. [`Written`] writes it if it is not the first one, so the
    /// output and the fingerprints of a version 1 model do not depend on it.
    #[serde(
        default = "format::first_version",
        deserialize_with = "format::supported_version",
        skip_serializing
    )]
    pub schema_version: u32,
    /// The original sources of a UFO model, which `ufo_model_loader` may add to its output.
    #[serde(default, skip_serializing)]
    pub raw_ufo: IgnoredAny,
    /// The reason for which `ufo_model_loader` could not add them.
    #[serde(default, skip_serializing)]
    pub raw_ufo_error: IgnoredAny,
}

macro_rules! entity_id {
    ($name:ident) => {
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
}

impl Particle {
    /// Native math label, with an escaped ordinary name for models without one.
    pub fn typst_label(&self) -> String {
        self.typstname
            .clone()
            .filter(|label| !label.trim().is_empty())
            .unwrap_or_else(|| format!("{:?}", self.name))
    }

    /// MathML label derived from the particle's LaTeX name, such as `e^-` or `\bar{\tilde{g}}`.
    ///
    /// Returns `None` for a missing name or one beyond the notation of ordinary UFO
    /// models, so that a renderer can show the escaped particle name instead.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    /// let model = Model::standard_model();
    /// let electron = model.particle("e-").expect("the model has electrons");
    /// let label = electron.mathml_label().expect("a supported LaTeX name");
    /// assert_eq!(label, "<mrow><msup><mi>e</mi><mo>−</mo></msup></mrow>");
    /// ```
    #[must_use]
    pub fn mathml_label(&self) -> Option<String> {
        TexLabel::parse(&self.texname).map(|label| label.mathml.to_mathml())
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
    pub fn symbolic_mass(&self, model: &Model) -> Atom {
        Self::symbolic_parameter(model, self.mass)
    }

    /// Symbolic UFO width parameter, without substituting its numerical value.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    /// let model = Model::standard_model();
    /// let width = |name| model.particle(name).map(|particle| particle.symbolic_width(&model));
    /// assert_eq!(width("Z").expect("a Z boson").to_string(), "WZ");
    /// assert!(width("a").expect("a photon").is_zero());
    /// ```
    pub fn symbolic_width(&self, model: &Model) -> Atom {
        Self::symbolic_parameter(model, self.width)
    }

    /// The denominator `P^2 - m^2` with the declared mass of this particle, which a line has
    /// when its energy is reconstructed from the mass. See [`Propagator::has_squared_mass`].
    pub fn standard_denominator(&self, model: &Model) -> Atom {
        standard_denominator(&self.symbolic_mass(model).pow(2))
    }

    /// The parameter's symbol, with the zero parameter represented as zero.
    fn symbolic_parameter(model: &Model, id: ParameterId) -> Atom {
        let parameter = model
            .parameter_by_id(id)
            .expect("particles refer to parameters of their own model");
        if parameter.is_zero() {
            Atom::num(0)
        } else {
            Atom::var(
                model
                    .parameter_symbol(id)
                    .expect("particles refer to parameters of their own model"),
            )
        }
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

    /// Whether the model declares this particle's mass to be zero.
    pub fn is_massless(&self, model: &Model) -> bool {
        model.parameter_by_id(self.mass).unwrap().is_zero()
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
    ///
    /// The dictionary also carries the UFO `spin` and `color` codes, from which
    /// the renderer derives half-edge tensor indices as
    /// [`Self::half_edge_tensor_indices`] does.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    /// let model = Model::standard_model();
    /// let gluon = model.particle("g").expect("the model has gluons");
    /// assert!(gluon.generate_edge_typst_dict(&model).contains("spin: 3, color: 8"));
    /// ```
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
            "(source:{}, sink:{}, label:$ {} $, spin: {}, color: {}){}",
            stroke("source"),
            stroke("sink"),
            self.typst_label(),
            self.spin,
            self.color,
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

    pub fn is_anticommutating(&self) -> bool {
        self.is_fermion() || self.is_ghost()
    }

    pub fn is_ghost(&self) -> bool {
        self.ghost_number != 0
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

/// Index, `idx` spelling of the leg and cofactor shared by the summands of
/// one vertex momentum combination.
type MomentumCombinationKey = (Atom, Option<Atom>, Atom);

static UFO_P: LazyLock<Symbol> = LazyLock::new(|| symbol!("UFO::P"));
static UFO_IDX: LazyLock<Symbol> = LazyLock::new(|| symbol!("UFO::idx"));

impl LorentzStructure {
    /// Return the structure with each vertex momentum combination rewritten
    /// to the equivalent one with the fewest momenta.
    ///
    /// UFO momenta are all incoming, so `P(μ,1) + … + P(μ,n)` vanishes at an
    /// `n`-point vertex. Summands `c_i R P(μ,i)` with the same index `μ` and
    /// cofactor `R` form one combination. Subtracting `c R (P(μ,1) + … +
    /// P(μ,n))`, for the coefficient `c` that more legs share than carry
    /// none, removes those legs: the FeynRules ghost rule `P(3,2) + P(3,3)`
    /// becomes `-P(3,1)`. Summands with several momenta keep their form,
    /// nothing is expanded, and a structure without a shorter equivalent is
    /// returned unchanged, so the reduction is idempotent.
    ///
    /// ```
    /// use feynkit_model::Model;
    /// let model = Model::standard_model();
    /// let ghost = model.lorentz_structures().iter().find(|rule| rule.name == "UUV1").unwrap();
    /// assert_ne!(ghost.structure, ghost.reduced_by_momentum_conservation());
    /// ```
    pub fn reduced_by_momentum_conservation(&self) -> Atom {
        let momentum = *UFO_P;
        if !self.structure.contains_symbol(momentum) {
            return self.structure.clone();
        }
        let legs = self.spins.len();
        let summands = match self.structure.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            summand => vec![summand],
        };
        let mut combinations = BTreeMap::<MomentumCombinationKey, Vec<Atom>>::new();
        let mut rest = Vec::new();
        for summand in summands {
            match Self::momentum_summand(summand, legs) {
                Some((key, leg, coefficient)) => {
                    let coefficients = combinations
                        .entry(key)
                        .or_insert_with(|| vec![Atom::Zero; legs]);
                    coefficients[leg] = &coefficients[leg] + coefficient;
                }
                None => rest.push(summand.to_owned()),
            }
        }
        let mut reduced = false;
        for coefficients in combinations.values_mut() {
            let count = |value: &Atom| coefficients.iter().filter(|c| *c == value).count();
            let zeros = count(&Atom::Zero);
            let shift = coefficients
                .iter()
                .filter(|c| !c.is_zero())
                .max_by_key(|c| count(c))
                .filter(|c| count(c) > zeros)
                .cloned();
            if let Some(shift) = shift {
                for coefficient in coefficients.iter_mut() {
                    *coefficient = &*coefficient - &shift;
                }
                reduced = true;
            }
        }
        if !reduced {
            return self.structure.clone();
        }
        let leg_index = *UFO_IDX;
        for ((index, spelling, cofactor), coefficients) in combinations {
            for (leg, coefficient) in coefficients.into_iter().enumerate() {
                if coefficient.is_zero() {
                    continue;
                }
                let leg = Atom::num(leg as i64 + 1);
                let leg = match &spelling {
                    Some(representation) => function!(leg_index, representation, leg),
                    None => leg,
                };
                rest.push(coefficient * &cofactor * function!(momentum, &index, leg));
            }
        }
        Atom::sum(rest)
    }

    /// Split `c R P(μ,i)` into its combination key, zero-based leg and
    /// coefficient. Other summands, including those with several momenta,
    /// return `None`.
    fn momentum_summand(
        summand: AtomView<'_>,
        legs: usize,
    ) -> Option<(MomentumCombinationKey, usize, Atom)> {
        let momentum = *UFO_P;
        let factors = match summand {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            factor => vec![factor],
        };
        let mut coefficient = Atom::num(1);
        let mut cofactor = Atom::num(1);
        let mut arguments = None;
        for factor in factors {
            match factor {
                AtomView::Num(_) => coefficient *= factor,
                AtomView::Fun(function)
                    if function.get_symbol() == momentum && arguments.is_none() =>
                {
                    arguments = Some(function.iter().collect::<Vec<_>>());
                }
                _ if factor.contains_symbol(momentum) => return None,
                _ => cofactor *= factor,
            }
        }
        let [index, leg] = arguments?[..] else {
            return None;
        };
        let (spelling, leg) = match leg {
            AtomView::Fun(function)
                if function.get_symbol() == symbol!("UFO::idx") && function.get_nargs() == 2 =>
            {
                let mut arguments = function.iter();
                let representation = arguments.next()?.to_owned();
                (Some(representation), arguments.next()?)
            }
            leg => (None, leg),
        };
        let leg = usize::try_from(i64::try_from(leg).ok()?).ok()?;
        (1..=legs)
            .contains(&leg)
            .then(|| ((index.to_owned(), spelling, cofactor), leg - 1, coefficient))
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Coupling {
    pub name: String,
    pub expression: Atom,
    pub orders: BTreeMap<String, usize>,
    pub value: Option<ComplexValue>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Parameter {
    pub name: String,
    /// Model-supplied LaTeX label, independent of the algebraic symbol name.
    pub texname: Option<String>,
    /// Native Typst math source (without dollar delimiters).
    pub typstname: Option<String>,
    /// Optional presentation MathML fragment for the symbolic parameter.
    pub mathmlname: Option<ParameterMathMl>,
    pub lhablock: Option<String>,
    pub lhacode: Option<Vec<usize>>,
    pub nature: ParameterNature,
    pub parameter_type: ParameterType,
    pub value: Option<ComplexValue>,
    pub expression: Option<Atom>,
}

impl Parameter {
    /// Typst label of the symbol: the model's `typstname`, or one derived from its LaTeX name.
    ///
    /// Returns `None` if the model supplies neither, or only a LaTeX name that is beyond the
    /// notation of ordinary UFO models or repeats the parameter's name. A derived label whose
    /// parts are joined by operators is parenthesized, so that it reads as one symbol.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    /// let model = Model::standard_model();
    /// let mut mass = model.parameter("Me").expect("the model has an electron mass").clone();
    /// mass.texname = Some("m_1".to_owned());
    /// mass.typstname = None;
    /// mass.mathmlname = None;
    /// assert_eq!(mass.typst_label().as_deref(), Some("m_(1)"));
    /// let mathml = mass.mathml_label().expect("a supported LaTeX name").to_mathml();
    /// assert_eq!(mathml, "<mrow><msub><mi>m</mi><mn>1</mn></msub></mrow>");
    /// ```
    #[must_use]
    pub fn typst_label(&self) -> Option<String> {
        if let Some(label) = &self.typstname
            && !label.trim().is_empty()
        {
            return Some(label.clone());
        }
        let label = TexLabel::for_parameter(&self.name, self.texname.as_deref())?;
        Some(if label.mathml.is_compound() {
            format!("({})", label.typst)
        } else {
            label.typst
        })
    }

    /// MathML label of the symbol: the model's `mathmlname`, or one derived from its LaTeX name.
    ///
    /// Returns `None` in the same cases as [`Self::typst_label`], which also has an example.
    #[must_use]
    pub fn mathml_label(&self) -> Option<MathMlSubset> {
        match &self.mathmlname {
            Some(label) => Some(label.presentation().clone()),
            None => TexLabel::for_parameter(&self.name, self.texname.as_deref())
                .map(|label| label.mathml),
        }
    }

    /// Whether the model defines this parameter to be exactly zero: the UFO
    /// `ZERO` convention, or an internal parameter whose expression is `0`.
    /// External parameters stay adjustable even when their value is zero.
    pub fn is_zero(&self) -> bool {
        self.name == "ZERO"
            || (self.nature == ParameterNature::Internal
                && self.expression.as_ref().is_some_and(Atom::is_zero))
    }

    /// Whether an evaluator computes this parameter's value from its expression.
    fn is_dependent(&self) -> bool {
        self.nature == ParameterNature::Internal && self.expression.is_some() && !self.is_zero()
    }
}

/// The kinds of anticommuting legs, in the order in which the coefficient of a vertex rule is
/// used. See [`VertexRule::coupling_sign`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum AnticommutingLeg {
    Antiparticle,
    SelfConjugate,
    Particle,
}

#[derive(Clone, Debug, PartialEq)]
pub struct VertexRule {
    pub name: String,
    pub particles: Vec<ParticleId>,
    pub color_structures: Vec<Atom>,
    pub lorentz_structures: Vec<LorentzStructureId>,
    pub couplings: Vec<Vec<Option<CouplingId>>>,
    /// Positions in [`Self::particles`], counted from 0, of the anticommuting legs (see
    /// [`Particle::is_anticommutating`]) in the order of the monomial whose coefficient this
    /// rule states. A model file of version 1 cannot state it.
    pub grassmann_order: Option<Vec<usize>>,
}

impl VertexRule {
    /// The factor, 1 or -1, that belongs to every coupling of this rule.
    ///
    /// The coefficient of a rule is used for one fixed order of its anticommuting legs: the
    /// antiparticles first, then the self-conjugate legs, then the particles, and legs of one kind
    /// in the order of [`Self::particles`]. The labels in [`Self::particles`] say what a leg is.
    /// First the self-conjugate legs are set apart. Of the others, those with a negative PDG code
    /// are antiparticles, and the rest are particles. For a fermion, the fixed order is ψ̄ψ. For
    /// ghosts whose propagator is the contraction of the ghost with the antighost, as
    /// `i/(p^2-M^2)` is for the quadratic term `c̄(p^2-M^2)c`, this order goes with the coefficient
    /// of the monomial "antighost, ghost", whichever of the two has the negative code.
    ///
    /// A rule may state its coefficient for another order, [`Self::grassmann_order`]. These fields
    /// anticommute, ψψ̄ = -ψ̄ψ, so this factor is the sign of the permutation between the two
    /// orders. It is defined for every rule, and it is 1 for a rule that states no order, as in
    /// every model file of version 1.
    ///
    /// The generator puts the factor beside the coupling in the numerator of a vertex.
    /// [`Self::couplings`], the fermion sign of a graph, its overall factor and the weight of a
    /// count do not contain it: whoever multiplies one of these signs or factors with the couplings
    /// of the graph needs this factor too. After grouping, the overall factor also contains the
    /// numerators of the other graphs of the group, divided by the numerator that is kept. The
    /// signs in these ratios are right, and the couplings of the graph that is kept still need
    /// this factor.
    ///
    /// ```
    /// use feynkit_model::{Model, ModelError};
    /// let sm = Model::standard_model();
    /// let version_1 = sm.qed_sector([sm.particle_id("e-")?])?;
    /// let [rule] = version_1.vertex_rules() else { panic!("one rule: e+ e- a") };
    /// assert_eq!(rule.coupling_sign(&version_1)?, 1);
    ///
    /// // The same coefficient in version 2, for either order of e+ (0) and e- (1).
    /// let name = format!(r#""name":"{}""#, rule.name);
    /// for (order, sign) in [("[0,1]", 1), ("[1,0]", -1)] {
    ///     let json = (version_1.to_json()?)
    ///         .replacen('{', r#"{"schema_version":2,"#, 1)
    ///         .replace(&name, &format!(r#"{name},"grassmann_order":{order}"#));
    ///     let version_2 = Model::from_json(&json)?;
    ///     assert_eq!(version_2.vertex_rules()[0].coupling_sign(&version_2)?, sign);
    /// }
    /// # Ok::<(), ModelError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `model` must be the model of this rule. A rule knows its particles only by their numbers:
    /// returns [`ModelError::NotFound`] if `model` has no particle with one of these numbers.
    /// Another model is not noticed otherwise, and a rule that states no order gives 1 for every
    /// model.
    pub fn coupling_sign(&self, model: &Model) -> Result<i64, ModelError> {
        let Some(order) = &self.grassmann_order else {
            return Ok(1);
        };
        let legs = self.anticommuting_legs(model)?;
        let stated = (order.iter())
            .map(|position| (legs.get(position), position))
            .collect::<Vec<_>>();
        Ok(Permutation::sort(stated).sign().into())
    }

    /// Whether the fermion sign of a graph with this rule is defined.
    ///
    /// That sign counts closed lines and orders open ones, so the rule must continue at most one
    /// line of anticommuting fields and direct it: it has no anticommuting leg, or exactly one
    /// antiparticle and one particle, neither of them self-conjugate. In a model of version 2 the
    /// generator refuses a graph with any other rule. In a model of version 1 it does not refuse
    /// a graph for this reason.
    ///
    /// The sign is computed along lines that run from an antiparticle leg to a particle leg. For
    /// two self-conjugate legs, nothing here fixes the direction of the line and the matching form
    /// of the spinor structure.
    ///
    /// A graph that is written by hand is not refused for its fermion sign: it states its own
    /// overall factor, or has the factor 1. The fermion sign in this factor is the one for the
    /// fixed order of every rule, see [`Self::coupling_sign`], and not for the order that a rule
    /// states. FeynKit puts [`Self::coupling_sign`] into each vertex that it builds. In a vertex
    /// numerator you supply yourself, multiply each coupling taken from a rule by that rule's
    /// [`Self::coupling_sign`] once.
    ///
    /// ```
    /// use feynkit_model::{Model, ModelError};
    /// let model = Model::standard_model();
    /// for rule in model.vertex_rules() {
    ///     assert!(rule.has_graph_sign(&model)?, "{}", rule.name);
    /// }
    /// # Ok::<(), ModelError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `model` must be the model of this rule. A rule knows its particles only by their numbers:
    /// returns [`ModelError::NotFound`] if `model` has no particle with one of these numbers.
    /// Another model is not noticed otherwise.
    pub fn has_graph_sign(&self, model: &Model) -> Result<bool, ModelError> {
        let legs = self.anticommuting_legs(model)?;
        Ok(legs.is_empty()
            || legs.len() == 2
                && legs.values().any(|leg| *leg == AnticommutingLeg::Particle)
                && (legs.values()).any(|leg| *leg == AnticommutingLeg::Antiparticle))
    }

    /// The anticommuting legs by their positions.
    fn anticommuting_legs(
        &self,
        model: &Model,
    ) -> Result<BTreeMap<usize, AnticommutingLeg>, ModelError> {
        let mut legs = BTreeMap::new();
        for (position, &id) in self.particles.iter().enumerate() {
            let particle = model.particle_by_id(id)?;
            if particle.is_anticommutating() {
                let leg = if model.particle_is_self_conjugate(id) {
                    AnticommutingLeg::SelfConjugate
                } else if particle.is_antiparticle() {
                    AnticommutingLeg::Antiparticle
                } else {
                    AnticommutingLeg::Particle
                };
                legs.insert(position, leg);
            }
        }
        Ok(legs)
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
}

/// A validated physics model with fallible, indexed lookups.
#[derive(Clone, Debug)]
pub struct Model {
    schema_version: u32,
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
    indexes: ModelIndexes,
    parameter_symbols: OnceLock<Vec<Symbol>>,
    coupling_symbols: OnceLock<Vec<Symbol>>,
    vertex_rules_by_signature: OnceLock<HashMap<Vec<ParticleId>, Vec<VertexRuleId>>>,
    coupling_replacement_rules: OnceLock<Vec<Replacement>>,
    fingerprint: OnceLock<ModelFingerprint>,
    structure_fingerprint: OnceLock<ModelFingerprint>,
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
            schema_version: FIRST_VERSION,
            raw_ufo: IgnoredAny,
            raw_ufo_error: IgnoredAny,
        })
        .expect("an empty model definition is valid")
    }

    /// Validate and index a definition. Its parameter labels are published only
    /// if construction succeeds, or join an enclosing display transaction.
    fn new(definition: ModelDefinition) -> Result<Self, ModelError> {
        Self::with_parameter_display_transaction(|| Self::build(definition))
    }

    fn build(mut definition: ModelDefinition) -> Result<Self, ModelError> {
        let squared_masses = squared_mass::define_masses(&mut definition)?;
        let indexes = ModelIndexes::build(&definition)?;
        // Declare every parameter before parsing any expression: a parameter
        // can reference a later entry, and Symbolica fixes printers at creation.
        let mathml_labels = definition
            .parameters
            .iter()
            .map(|p| ParameterMathMl::for_parameter(&p.name, p.mathmlname.as_deref()))
            .collect::<Result<Vec<_>, _>>()?;
        for (parameter, mathml) in definition.parameters.iter().zip(&mathml_labels) {
            Self::register_parameter_display(
                &parameter.name,
                parameter.texname.as_deref(),
                parameter.typstname.as_deref(),
                mathml.as_ref(),
            )?;
        }
        // Declare the coupling symbols in model order too. Symbolica orders the
        // factors of a product by symbol creation, so a coupling first created
        // by whichever generation thread instantiates its vertex first would
        // make printed numerators depend on the thread schedule.
        for coupling in &definition.couplings {
            try_symbol!(&format!("UFO::{}", coupling.name)).map_err(|message| {
                ModelError::SymbolicParse {
                    kind: EntityKind::Coupling,
                    name: coupling.name.clone(),
                    field: "name",
                    expression: coupling.name.clone(),
                    message: message.to_string(),
                }
            })?;
        }
        // The masses made from `mass_squared` are not in the definition, so it cannot use them.
        let undefined = squared_mass::symbols(&squared_masses);
        let parse_expression = |kind, name: &str, field: &'static str, source: &str| {
            let expression = parse_expression(kind, name, field, source)?;
            let used = (undefined.iter()).find(|(_, mass)| expression.contains_symbol(**mass));
            match used {
                Some((squared, _)) => Err(squared_mass::undefined(kind, name, squared)),
                None => Ok(expression),
            }
        };
        // Match the UFO importer's standard helper lowering for scalar data.
        // Explicit model functions and customized symbol definitions keep their
        // own semantics; tensor/form-factor expressions are outside this boundary.
        let declared_conjugate = definition.functions.iter().any(|function| {
            matches!(
                function.name.as_str(),
                "complexconjugate" | "UFO::complexconjugate"
            )
        });
        let parse_scalar =
            |kind, name: &str, field: &'static str, source: &str| -> Result<Atom, ModelError> {
                let expression = parse_expression(kind, name, field, source)?;
                if declared_conjugate {
                    return Ok(expression);
                }
                let Some(helper) =
                    Symbol::get_symbol(NamespacedSymbol::parse("UFO::complexconjugate"))
                else {
                    return Ok(expression);
                };
                if helper.has_attributes()
                    || !helper.get_aliases().is_empty()
                    || !matches!(helper.get_data(), UserData::None)
                    || !helper.is_exportable()
                    // Static displays are process-local customisations that
                    // `is_exportable` deliberately ignores.
                    || helper.get_display().is_some()
                {
                    return Ok(expression);
                }
                Ok(expression.replace_map_bottom_up(|atom, _, out| {
                    if let AtomView::Fun(function) = atom
                        && function.get_symbol() == helper
                        && function.get_nargs() == 1
                    {
                        **out = Symbol::CONJ
                            .call(function.iter().next().expect("checked conjugation arity"));
                    }
                }))
            };
        let mut parameters = definition
            .parameters
            .iter()
            .zip(mathml_labels)
            .map(|(parameter, mathmlname)| {
                Ok(Parameter {
                    name: parameter.name.clone(),
                    texname: parameter.texname.clone(),
                    typstname: parameter.typstname.clone(),
                    mathmlname,
                    lhablock: parameter.lhablock.clone(),
                    lhacode: parameter.lhacode.clone(),
                    nature: parameter.nature.clone(),
                    parameter_type: parameter.parameter_type.clone(),
                    value: parameter.value,
                    expression: parameter
                        .expression
                        .as_deref()
                        .map(|expression| {
                            parse_scalar(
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
        let zero_replacement = |name: &str| {
            Replacement::new(
                Pattern::Literal(Atom::var(symbol!(&format!("UFO::{name}")))),
                Atom::Zero,
            )
        };
        let mut zero_parameters = parameters
            .iter()
            .filter(|parameter| parameter.is_zero())
            .map(|parameter| parameter.name.clone())
            .collect::<BTreeSet<_>>();
        loop {
            let previous_len = zero_parameters.len();
            let replacements = zero_parameters
                .iter()
                .map(|name| zero_replacement(name))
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
        let has_zero = indexes.parameters.contains_key("ZERO");
        for parameter in &mut parameters {
            if !has_zero
                && parameter.nature == ParameterNature::Internal
                && parameter.expression.is_some()
                && zero_parameters.contains(&parameter.name)
            {
                parameter.expression = Some(Atom::Zero);
            }
            // The value of a mass from `mass_squared` is the root of the value that the file states
            // for its square, which can contradict the proof.
            let is_made = || {
                (squared_masses.values())
                    .any(|squared| squared_mass::root(squared) == parameter.name)
            };
            if parameter.is_zero() || (zero_parameters.contains(&parameter.name) && is_made()) {
                parameter.value = Some(ComplexValue::new(0.0, 0.0));
            }
        }
        // For the check of the numerators.
        let zero_replacements = (zero_parameters.iter())
            .map(|name| zero_replacement(name))
            .collect::<Vec<_>>();
        let zero_mass_replacements = definition
            .particles
            .iter()
            .map(|particle| &particle.mass)
            .filter(|mass| zero_parameters.contains(*mass))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .map(|name| zero_replacement(name))
            .collect::<Vec<_>>();
        let particles = definition
            .particles
            .iter()
            .map(|particle| Particle {
                pdg_code: particle.pdg_code,
                name: particle.name.clone(),
                antiparticle: indexes.particles[&particle.antiname],
                spin: particle.spin,
                color: particle.color,
                mass: if zero_parameters.contains(&particle.mass) {
                    indexes
                        .parameters
                        .get("ZERO")
                        .copied()
                        .unwrap_or(indexes.parameters[&particle.mass])
                } else {
                    indexes.parameters[&particle.mass]
                },
                width: indexes.parameters[&particle.width],
                chemical_potential: particle.chemical_potential.as_ref().map(|name| {
                    if zero_parameters.contains(name) {
                        indexes
                            .parameters
                            .get("ZERO")
                            .copied()
                            .unwrap_or(indexes.parameters[name])
                    } else {
                        indexes.parameters[name]
                    }
                }),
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
            })
            .collect::<Vec<_>>();
        for particle in &particles {
            let antiparticle = &particles[particle.antiparticle.index()];
            let [mass, other] =
                [particle, antiparticle].map(|particle| &parameters[particle.mass.index()]);
            if mass.name != other.name && !(mass.is_zero() && other.is_zero()) {
                return Err(ModelValidationError::DifferentMasses {
                    particle: particle.name.clone(),
                    mass: mass.name.clone(),
                    antiparticle: antiparticle.name.clone(),
                    antiparticle_mass: other.name.clone(),
                }
                .into());
            }
        }
        let propagators = definition
            .propagators
            .iter()
            .map(|propagator| {
                let mut parsed = Propagator {
                    name: propagator.name.clone(),
                    particle: indexes.particles[&propagator.particle],
                    numerator: parse_expression(
                        EntityKind::Propagator,
                        &propagator.name,
                        "numerator",
                        &propagator.numerator,
                    )?,
                    denominator: parse_expression(
                        EntityKind::Propagator,
                        &propagator.name,
                        "denominator",
                        &propagator.denominator,
                    )?,
                };
                if let Some(squared) = squared_masses.get(&propagator.particle) {
                    squared_mass::write_with_mass(&mut parsed, &propagator.particle, squared)?;
                }
                let numerator = parsed.numerator.replace_multiple(&zero_replacements);
                if !numerator.is_finite() {
                    return Err(ModelValidationError::SingularPropagator {
                        propagator: parsed.name,
                        particle: propagator.particle.clone(),
                        numerator: numerator.to_string(),
                    }
                    .into());
                }
                parsed.numerator = parsed.numerator.replace_multiple(&zero_mass_replacements);
                parsed.denominator = parsed.denominator.replace_multiple(&zero_mass_replacements);
                Ok(parsed)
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
                    expression: parse_scalar(
                        EntityKind::Coupling,
                        &coupling.name,
                        "expression",
                        &coupling.expression,
                    )?,
                    orders: coupling.orders.clone(),
                    value: coupling.value,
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
                    grassmann_order: vertex.grassmann_order.clone().flatten(),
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
            indexes,
            parameter_symbols: OnceLock::new(),
            coupling_symbols: OnceLock::new(),
            vertex_rules_by_signature: OnceLock::new(),
            coupling_replacement_rules: OnceLock::new(),
            fingerprint: OnceLock::new(),
            structure_fingerprint: OnceLock::new(),
        };
        model.validate_covariant_cut_multiplets()?;
        model.validate_grassmann_orders()?;
        model.validate_split_indices()?;
        Ok(model)
    }

    /// Check the orders of the anticommuting legs, which a file of version 2 has to state.
    fn validate_grassmann_orders(&self) -> Result<(), ModelError> {
        if self.schema_version == FIRST_VERSION {
            return Ok(());
        }
        let mut missing = Vec::new();
        for rule in &self.vertex_rules {
            let legs = rule.anticommuting_legs(self)?;
            if let Some(order) = &rule.grassmann_order {
                let mut stated = order.clone();
                stated.sort_unstable();
                if !stated.iter().eq(legs.keys()) {
                    return Err(ModelValidationError::InvalidGrassmannOrder {
                        rule: rule.name.clone(),
                        order: order.clone(),
                        legs: legs.into_keys().collect(),
                    }
                    .into());
                }
            } else if legs.len() > 1 {
                // Two legs of one kind have no order in version 1.
                let read = (legs.iter())
                    .map(|(&position, &leg)| (leg, position))
                    .collect::<BTreeMap<_, _>>();
                let read = (read.len() == legs.len()).then(|| read.into_values().collect());
                missing.push((rule.name.clone(), read));
            }
        }
        if missing.is_empty() {
            Ok(())
        } else {
            Err(ModelValidationError::MissingGrassmannOrders { rules: missing }.into())
        }
    }

    /// Whether the file declares a function or a form factor `name`, with or without `UFO::`.
    fn declares_function(&self, name: &str) -> bool {
        (self.functions.iter().map(|function| &function.name))
            .chain(self.form_factors.iter().map(|factor| &factor.name))
            .any(|declared| declared.strip_prefix("UFO::").unwrap_or(declared) == name)
    }

    /// Refuse `Bar(...)` and `Hat(...)` in structures and propagators. Other programs write the
    /// four-dimensional and the remaining part of an index in this way. This is not the notation for
    /// a part of an index here, so the call would be read as the name of an index, and contracted
    /// without a split.
    fn validate_split_indices(&self) -> Result<(), ModelError> {
        // A symbol that does not exist yet is in no expression.
        let heads = ["Bar", "Hat"]
            .into_iter()
            .filter(|head| !self.declares_function(head))
            .filter_map(|head| {
                let name = format!("UFO::{head}");
                Some((head, Symbol::get_symbol(NamespacedSymbol::parse(&name))?))
            })
            .collect::<Vec<_>>();
        if heads.is_empty() {
            return Ok(());
        }
        let expressions = (self.propagators.iter())
            .flat_map(|propagator| {
                let parts = [&propagator.numerator, &propagator.denominator];
                parts.map(|part| (EntityKind::Propagator, &propagator.name, part))
            })
            .chain(self.lorentz_structures.iter().map(|lorentz| {
                let structure = &lorentz.structure;
                (EntityKind::LorentzStructure, &lorentz.name, structure)
            }))
            .chain(self.vertex_rules.iter().flat_map(|rule| {
                let colors = rule.color_structures.iter();
                colors.map(|color| (EntityKind::VertexRule, &rule.name, color))
            }));
        for (kind, name, expression) in expressions {
            let mut found = None;
            expression.visitor(&mut |atom| {
                if let AtomView::Fun(function) = atom {
                    let symbol = function.get_symbol();
                    found = found.or(heads.iter().find(|(_, head)| *head == symbol));
                }
                found.is_none()
            });
            if let Some((function, _)) = found {
                return Err(ModelValidationError::SplitIndex {
                    kind,
                    name: name.clone(),
                    function,
                }
                .into());
            }
        }
        Ok(())
    }

    /// Physical vector PDG -> [vector, Goldstone, ghost, antighost]. Equal masses do not infer a quartet.
    pub fn covariant_cut_multiplets(&self) -> &BTreeMap<i64, [i64; 4]> {
        &self.covariant_cut_multiplets
    }

    /// Invalidate the model identity before editing its covariant partner declarations.
    /// Call [`Self::validate_covariant_cut_multiplets`] after editing.
    pub fn covariant_cut_multiplets_mut(&mut self) -> &mut BTreeMap<i64, [i64; 4]> {
        self.fingerprint.take();
        self.structure_fingerprint.take();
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
                let (id, reversed) = self
                    .particle_propagator(particle)?
                    .ok_or_else(|| invalid("a quartet member has no propagator"))?;
                let propagator = self.propagator_by_id(id)?;
                // A conjugate's template is oriented along the conjugate's momentum.
                // Comparing it unchanged is sound only for denominators even in P.
                if reversed && !propagator.is_even_in_momentum() {
                    return Err(invalid(
                        "a member using its conjugate's propagator needs a denominator even in the momentum P",
                    )
                    .into());
                }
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
                let other = denominator(particle)?;
                if other != pole && !same_denominator(other, pole) {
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

    /// Load a validated native model, lowering the undeclared standard unary
    /// `UFO::complexconjugate` helper in parameter and coupling expressions to
    /// builtin conjugation. Declared functions and customized symbols are retained.
    ///
    /// The file may name the version of its format with `"schema_version"`. Versions 1 and 2 are
    /// read, and a file without the key has version 1. The model keeps its version, and
    /// [`Self::to_json`] writes it as the first key if it is above 1. The keys `raw_ufo` and
    /// `raw_ufo_error`, which the Python package `ufo_model_loader` may add, are accepted and
    /// not kept.
    ///
    /// Version 2 has two more keys, which a file of version 1 cannot have.
    ///
    /// `grassmann_order` of a vertex rule is the order of the anticommuting legs for which the
    /// rule states its coefficient. See [`VertexRule::grassmann_order`] and
    /// [`VertexRule::coupling_sign`]. It is compulsory for every rule with two or more
    /// anticommuting legs, because a missing order would be a silent sign.
    ///
    /// `mass_squared` of a particle that is not a fermion is the parameter `X`, declared real, of
    /// the denominator `P^2 - X`, stated with `"mass": "ZERO"`. The model gets the internal
    /// parameter `sqrt_X = X^(1/2)`, declared real, which is the mass of all particles with this
    /// `X`, and their propagators contain `sqrt_X^2` in place of `X`. [`Self::to_json`] writes the
    /// model in this form, with `sqrt_X` after the other parameters and without the key. A file
    /// with the key cannot use the name `sqrt_X` itself. If `X` is exactly zero, the particle is
    /// massless and its mass is `ZERO`, see [`Self::with_massless_particles`].
    ///
    /// ```
    /// use feynkit_model::{Model, ModelError};
    /// let model = Model::standard_model();
    /// let restored = Model::from_json(&model.to_json()?)?;
    /// assert_eq!(restored.fingerprint(), model.fingerprint());
    ///
    /// let newer = model.to_json()?.replacen('{', r#"{"schema_version":3,"#, 1);
    /// assert!(matches!(
    ///     Model::from_json(&newer),
    ///     Err(ModelError::UnsupportedSchemaVersion { expected: 2, found: 3 })
    /// ));
    /// # Ok::<(), ModelError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ModelError::UnsupportedSchemaVersion`] for a JSON object with one
    /// `schema_version` that is a `u32` other than 1 and 2, whatever its other keys are. Returns
    /// [`ModelError::Json`] for text that is not JSON, for a value of another type, for a
    /// missing, unknown or repeated key on the model object or on one of its entries, and for a
    /// key of version 2 in a file of version 1. Returns [`ModelError::Validation`] for a missing
    /// or wrong `grassmann_order`, for a parameter, coupling, function or form factor with the name
    /// `P` or `UFO::P`, for a `mass_squared` that cannot be an ordinary mass, for a use of the name
    /// `sqrt_X` that it defines, and for a propagator whose numerator is not finite once every
    /// parameter that is exactly zero is replaced by zero. Other errors report inconsistent
    /// definitions and expressions that cannot be parsed.
    ///
    /// In a model that is a JSON object, the version is checked first, then the keys, then the
    /// values. A missing key is found with the values, and so is a key of version 2 in an entry
    /// that is written as an array of its values. A model that is written as an array is read from
    /// front to back, as with `Deserialize`, and a key of version 2 is found at the end.
    pub fn from_json(json: &str) -> Result<Self, ModelError> {
        Self::new(format::read(json)?)
    }

    /// The version of the model file format that this model was read from and is written in.
    ///
    /// Built-in models and files that name no version have version 1. A model that is made from
    /// another one keeps its version.
    ///
    /// ```
    /// use feynkit_model::{Model, ModelError};
    /// let scalar = Model::phi4();
    /// assert_eq!(scalar.schema_version(), 1);
    /// let json = scalar.to_json()?.replacen('{', r#"{"schema_version":2,"#, 1);
    /// let newer = Model::from_json(&json)?;
    /// assert_eq!(newer.schema_version(), 2);
    /// assert_eq!(newer.to_json()?, json);
    /// # Ok::<(), ModelError>(())
    /// ```
    #[must_use]
    pub fn schema_version(&self) -> u32 {
        self.schema_version
    }

    /// Check the version and the keys of a model file, and return the version.
    ///
    /// This is for adapters that give the file to another reader first, which may drop the keys
    /// it does not know and may accept values that [`Self::from_json`] does not. The keys of the
    /// model object and of the entries of its lists are compared with those that
    /// [`Self::from_json`] accepts. Two names of one value, as `goldstone` and `goldstoneboson`,
    /// count as two keys. The values are left to the other reader, also a value of another type in
    /// place of a list or of an entry. No model is built and no symbol is created.
    ///
    /// [`Self::from_json`] reads the model object or an entry also from an array of its values. A
    /// key is then only a position, and a key of a later version is found only if the whole file
    /// can be read. If it cannot, a model that is written as an array is refused, and a file with
    /// such an entry is left to the other reader.
    ///
    /// ```
    /// use feynkit_model::Model;
    /// let file = r#"{"name":"toy","parameters":[{"name":"g","value":"to be filled in"}]}"#;
    /// assert_eq!(Model::check_json_keys(file)?, 1);
    ///
    /// let misspelled = file.replace("value", "valeu");
    /// let error = Model::check_json_keys(&misspelled).unwrap_err();
    /// assert!(error.to_string().contains("unknown field `valeu`"));
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ModelError::UnsupportedSchemaVersion`] as [`Self::from_json`] does, and
    /// [`ModelError::Json`] for text that is not a JSON object or a model written as an array, for
    /// a version of another type, and for a key that is unknown, repeated or of a later version.
    pub fn check_json_keys(json: &str) -> Result<u32, ModelError> {
        format::check_keys(json)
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
        self.definition_with(export_expression)
    }

    fn definition_with(&self, expression: impl Fn(&Atom) -> String) -> ModelDefinition {
        ModelDefinition {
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
                    mathmlname: parameter
                        .mathmlname
                        .as_ref()
                        .map(|label| label.as_str().to_owned()),
                    lhablock: parameter.lhablock.clone(),
                    lhacode: parameter.lhacode.clone(),
                    nature: parameter.nature.clone(),
                    parameter_type: parameter.parameter_type.clone(),
                    value: parameter.value,
                    expression: parameter.expression.as_ref().map(&expression),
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
                    mass_squared: None,
                })
                .collect(),
            propagators: self
                .propagators
                .iter()
                .map(|propagator| PropagatorDefinition {
                    name: propagator.name.clone(),
                    particle: self.particles[propagator.particle.index()].name.clone(),
                    numerator: expression(&propagator.numerator),
                    denominator: expression(&propagator.denominator),
                })
                .collect(),
            lorentz_structures: self
                .lorentz_structures
                .iter()
                .map(|lorentz| LorentzStructureDefinition {
                    name: lorentz.name.clone(),
                    spins: lorentz.spins.clone(),
                    structure: expression(&lorentz.structure),
                })
                .collect(),
            couplings: self
                .couplings
                .iter()
                .map(|coupling| CouplingDefinition {
                    name: coupling.name.clone(),
                    expression: expression(&coupling.expression),
                    orders: coupling.orders.clone(),
                    value: coupling.value,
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
                    color_structures: vertex.color_structures.iter().map(&expression).collect(),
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
                    grassmann_order: vertex.grassmann_order.clone().map(Some),
                })
                .collect(),
            functions: self
                .functions
                .iter()
                .map(|function| ModelFunctionDefinition {
                    name: function.name.clone(),
                    arguments: function.arguments.clone(),
                    expression: function.expression.as_ref().map(&expression),
                })
                .collect(),
            form_factors: self
                .form_factors
                .iter()
                .map(|form_factor| ModelFormFactorDefinition {
                    name: form_factor.name.clone(),
                    type_name: form_factor.type_name.clone(),
                    value: form_factor.value.as_ref().map(&expression),
                })
                .collect(),
            schema_version: self.schema_version,
            raw_ufo: IgnoredAny,
            raw_ufo_error: IgnoredAny,
        }
    }

    #[cfg(test)]
    pub(crate) fn into_definition(self) -> ModelDefinition {
        self.definition()
    }

    pub fn fingerprint(&self) -> ModelFingerprint {
        *self.fingerprint.get_or_init(|| {
            // Identity preserves qualified symbol names and attributes. UFO
            // interchange formatting instead follows the evaluator's syntax.
            // MathML is presentation metadata. Graphs and saved states retain the
            // same model identity they had before parameter MathML was introduced.
            let mut definition =
                self.definition_with(|expression| expression.to_canonical_string());
            for parameter in &mut definition.parameters {
                parameter.mathmlname = None;
            }
            let bytes = serde_json::to_vec(&Written::from(&definition))
                .expect("canonical model definitions are always JSON serializable");
            ModelFingerprint(*blake3::hash(&bytes).as_bytes())
        })
    }

    /// The [`Self::fingerprint`] of this model with every numeric parameter and
    /// coupling value removed.
    ///
    /// It identifies what serialized diagrams bind to: particles and their order,
    /// vertex rules, propagators, parameter names and expressions, couplings and
    /// orders. Updating parameter values, or evaluating dependents with another
    /// floating-point library, keeps it unchanged.
    pub fn structure_fingerprint(&self) -> ModelFingerprint {
        *self.structure_fingerprint.get_or_init(|| {
            // Reuse the canonical fingerprint so both identities exclude the same
            // presentation metadata. The clone runs once per model, next to the
            // full definition export that fingerprinting performs anyway.
            let mut structure = self.clone();
            for parameter in &mut structure.parameters {
                parameter.value = None;
            }
            for coupling in &mut structure.couplings {
                coupling.value = None;
            }
            structure.fingerprint = OnceLock::new();
            structure.fingerprint()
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

    /// Return an independently validated model in which the given parameters
    /// are exactly zero.
    ///
    /// Each parameter becomes an internal parameter defined as `0`, so it leaves
    /// the parameter card and takes part in the structural-zero analysis: masses
    /// fold into `ZERO` and drop out of propagators. Stored values of internal
    /// parameters and couplings that depend on a zeroed parameter are cleared;
    /// use [`Self::recompute_with`] to evaluate them again. The original model is
    /// left unchanged.
    pub fn with_zero_parameters(
        &self,
        parameters: impl IntoIterator<Item = ParameterId>,
    ) -> Result<Self, ModelError> {
        let mut to_zero = Vec::new();
        for id in parameters {
            if !self.parameter_by_id(id)?.is_zero() {
                to_zero.push(id);
            }
        }
        if to_zero.is_empty() {
            return Ok(self.clone());
        }

        let ufo_symbol = |name: &str| symbol!(&format!("UFO::{name}"));
        let mut definition = self.definition();
        let mut affected = BTreeSet::new();
        for id in to_zero {
            let parameter = &mut definition.parameters[id.index()];
            parameter.nature = ParameterNature::Internal;
            parameter.expression = Some("0".to_owned());
            affected.insert(ufo_symbol(&parameter.name));
        }

        // Dependencies may be declared in any order, so close over them first.
        let expressions = self
            .parameters
            .iter()
            .filter(|parameter| parameter.is_dependent())
            .filter_map(|parameter| {
                parameter
                    .expression
                    .as_ref()
                    .map(|expression| (ufo_symbol(&parameter.name), expression))
            })
            .chain(
                self.couplings
                    .iter()
                    .map(|coupling| (ufo_symbol(&coupling.name), &coupling.expression)),
            )
            .collect::<Vec<_>>();
        let mut changed = true;
        while changed {
            changed = false;
            for (symbol, expression) in &expressions {
                if !affected.contains(symbol)
                    && expression
                        .get_all_symbols(false)
                        .iter()
                        .any(|used| affected.contains(used))
                {
                    changed |= affected.insert(*symbol);
                }
            }
        }
        for defined in &mut definition.parameters {
            if affected.contains(&ufo_symbol(&defined.name)) {
                defined.value = None;
            }
        }
        for defined in &mut definition.couplings {
            if affected.contains(&ufo_symbol(&defined.name)) {
                defined.value = None;
            }
        }
        Self::new(definition)
    }

    /// Return an independently validated model in which the given particles are
    /// massless.
    ///
    /// This zeroes each particle's mass parameter with
    /// [`Self::with_zero_parameters`], so the antiparticle and every other
    /// particle sharing that parameter, such as a Goldstone boson sharing its
    /// gauge boson's mass, become massless too. If the mass is defined as
    /// `X^(1/2)` with a parameter `X`, as for a particle that is given by its
    /// squared mass, `X` is zeroed instead, so that it is zero in the couplings
    /// and in other masses too. Independent widths and Yukawa
    /// couplings keep their values, while parameters and couplings whose
    /// expressions depend on a zeroed mass have their stored values cleared.
    /// Models with covariant massive cut multiplets (such as the Standard Model
    /// `Z` and `W` bosons) reject zeroing their masses during validation.
    /// Particles that are already massless leave the model unchanged.
    pub fn with_massless_particles(
        &self,
        particles: impl IntoIterator<Item = ParticleId>,
    ) -> Result<Self, ModelError> {
        let masses = particles
            .into_iter()
            .map(|id| {
                let mass = self.particle_by_id(id)?.mass;
                Ok(self.squared_parameter(mass).unwrap_or(mass))
            })
            .collect::<Result<Vec<_>, ModelError>>()?;
        self.with_zero_parameters(masses)
    }

    /// The parameter `X` of a parameter that is defined as exactly `X^(1/2)`.
    fn squared_parameter(&self, root: ParameterId) -> Option<ParameterId> {
        let root = &self.parameters[root.index()];
        let expression = root.expression.as_ref().filter(|_| root.is_dependent())?;
        let AtomView::Pow(power) = expression.as_view() else {
            return None;
        };
        let (AtomView::Var(square), exponent) = power.get_base_exp() else {
            return None;
        };
        if exponent != Atom::num((1, 2)).as_view() {
            return None;
        }
        let square = square.get_symbol();
        let name = square.get_name().strip_prefix("UFO::")?;
        self.indexes.parameters.get(name).copied()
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
            // The reference has the antiparticle first.
            let interaction = (interaction * vertex.coupling_sign(self)?).expand();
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

    /// Look up the symbol for a parameter or coupling declared by this model.
    ///
    /// ```
    /// use feynkit_model::Model;
    /// use symbolica::symbol;
    /// assert_eq!(Model::phi4().scalar_symbol("lam"), Some(symbol!("UFO::lam")));
    /// ```
    #[must_use]
    pub fn scalar_symbol(&self, name: &str) -> Option<Symbol> {
        if let Some(&id) = self.indexes.parameters.get(name) {
            return self.parameter_symbol(id).ok();
        }
        if let Some(&id) = self.indexes.couplings.get(name) {
            return self.coupling_symbol(id).ok();
        }
        None
    }

    /// Cached Symbolica symbol `UFO::<name>` for a parameter declared by this model.
    pub fn parameter_symbol(&self, id: ParameterId) -> Result<Symbol, ModelError> {
        let symbols = self.parameter_symbols.get_or_init(|| {
            self.parameters
                .iter()
                .map(|parameter| symbol!(&format!("UFO::{}", parameter.name)))
                .collect()
        });
        symbols
            .get(id.index())
            .copied()
            .ok_or_else(|| self.not_found(EntityKind::Parameter, &id.index().to_string()))
    }

    /// Cached Symbolica symbol `UFO::<name>` for a coupling declared by this model.
    pub fn coupling_symbol(&self, id: CouplingId) -> Result<Symbol, ModelError> {
        let symbols = self.coupling_symbols.get_or_init(|| {
            self.couplings
                .iter()
                .map(|coupling| symbol!(&format!("UFO::{}", coupling.name)))
                .collect()
        });
        symbols
            .get(id.index())
            .copied()
            .ok_or_else(|| self.not_found(EntityKind::Coupling, &id.index().to_string()))
    }

    /// Vertex rules whose sorted incident particle signature equals `sorted_signature`,
    /// in ascending rule-index order.
    #[must_use]
    pub fn vertex_rules_matching_signature(
        &self,
        sorted_signature: &[ParticleId],
    ) -> &[VertexRuleId] {
        let index = self.vertex_rules_by_signature.get_or_init(|| {
            let mut map = HashMap::<Vec<ParticleId>, Vec<VertexRuleId>>::new();
            for (rule_index, rule) in self.vertex_rules.iter().enumerate() {
                let mut signature = rule.particles.clone();
                signature.sort();
                map.entry(signature)
                    .or_default()
                    .push(VertexRuleId::from_index(rule_index));
            }
            map
        });
        index.get(sorted_signature).map_or(&[], Vec::as_slice)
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

    fn coupling_replacement_rules(&self) -> &[Replacement] {
        self.coupling_replacement_rules.get_or_init(|| {
            self.couplings
                .iter()
                .map(|coupling| {
                    Replacement::new(
                        Pattern::Literal(Atom::var(symbol!(&format!("UFO::{}", coupling.name)))),
                        Pattern::Literal(coupling.expression.clone()),
                    )
                })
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
    /// The boolean records whether the template belongs to the antiparticle and
    /// its numerator slots must be reversed during instantiation.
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

    /// Refuse a particle whose numerator in the model file does not belong over `P^2 - M^2`.
    ///
    /// An amplitude takes every line as its numerator over `P^2 - M^2` with the mass of the
    /// particle, whatever denominator the model file has. [`LineForm::Mass`] and
    /// [`LineForm::MassAndWidth`] pass, and the width is not used. `particle` has to be one of this
    /// model, as for [`Model::line_form`], which also takes the entry of the antiparticle.
    ///
    /// # Errors
    ///
    /// [`ModelError::OtherDenominator`], also for `P^2` beside a mass that has the value zero but
    /// can be changed, or [`ModelError::MissingPropagator`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::{Model, ModelError};
    ///
    /// let model = Model::phi4();
    /// model.validate_denominator(model.particle("phi")?)?;
    ///
    /// let mut file: serde_json::Value = serde_json::from_str(&model.to_json()?)?;
    /// file["propagators"][0]["denominator"] = "(P(1)^2-mass^2)^2".into();
    /// let model = Model::from_json(&file.to_string())?;
    /// let refused = model.validate_denominator(model.particle("phi")?);
    /// assert!(matches!(refused, Err(ModelError::OtherDenominator { .. })));
    /// # Ok::<(), ModelError>(())
    /// ```
    pub fn validate_denominator(&self, particle: &Particle) -> Result<(), ModelError> {
        match self.line_form(particle)? {
            LineForm::Mass | LineForm::MassAndWidth { .. } => Ok(()),
            LineForm::Other {
                propagator,
                denominator,
            } => Err(ModelError::OtherDenominator {
                particle: particle.name.clone(),
                propagator,
                denominator,
                expected: export_expression(&particle.standard_denominator(self)),
            }),
            LineForm::Missing => Err(ModelError::MissingPropagator {
                particle: particle.name.clone(),
            }),
        }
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
                    if self.parameters[index.index()].is_zero() {
                        if value.re != 0.0 || value.im != 0.0 {
                            return Err(ModelError::ExactZeroCardParameter { name: name.clone() });
                        }
                        return Ok((index, ComplexValue::new(0.0, 0.0)));
                    }
                    Ok((index, *value))
                })
                .collect::<Result<Vec<_>, ModelError>>()?;

        if updates.is_empty() {
            return Ok(());
        }
        self.fingerprint.take();
        for parameter in &mut self.parameters {
            if parameter.is_dependent() {
                parameter.value = None;
            }
        }
        for coupling in &mut self.couplings {
            coupling.value = None;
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
            if parameter.is_dependent() && !overrides.contains(&parameter.name) {
                parameter.value = evaluated.internal_parameters.get(&parameter.name).copied();
            }
        }
        for coupling in &mut self.couplings {
            coupling.value = evaluated.couplings.get(&coupling.name).copied();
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
                updated
                    .indexes
                    .parameters
                    .get(*name)
                    .is_some_and(|index| updated.parameters[index.index()].is_dependent())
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
            .filter(|parameter| !parameter.is_dependent() || overrides.contains(&parameter.name))
            .filter_map(|parameter| parameter.value.map(|value| (parameter.name.clone(), value)))
            .collect();
        let internal_parameters = self
            .parameters
            .iter()
            .filter(|parameter| parameter.is_dependent() && !overrides.contains(&parameter.name))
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
        for parameter in self
            .parameters
            .iter()
            .filter(|parameter| parameter.is_dependent() && !overrides.contains(&parameter.name))
        {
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
            if !parameter.is_dependent() || overrides.contains(name) {
                return Err(RecomputeError::UnexpectedValue {
                    kind: EntityKind::Parameter,
                    name: name.clone(),
                });
            }
        }
        for coupling in &self.couplings {
            if !evaluated.couplings.contains_key(&coupling.name) {
                return Err(RecomputeError::MissingValue {
                    kind: EntityKind::Coupling,
                    name: coupling.name.clone(),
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
        Written::from(&self.definition()).serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for Model {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let definition = ModelDefinition::deserialize(deserializer)?;
        format::check_definition(&definition).map_err(de::Error::custom)?;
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
        })
    }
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
        if kind.is_symbolic_name() && name.ends_with('_') {
            return Err(ModelValidationError::TrailingUnderscoreName {
                kind,
                name: name.to_owned(),
            });
        }
        if kind.is_symbolic_name() && matches!(name, "P" | "UFO::P") {
            return Err(ModelValidationError::MomentumName {
                kind,
                name: name.to_owned(),
            });
        }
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

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};
    use std::convert::Infallible;
    use symbolica::evaluate::FunctionMap;
    use symbolica::symbol;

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
    fn fingerprints_ignore_registration_order_and_preserve_function_attributes() {
        const CHILD: &str = "FEYNKIT_FINGERPRINT_CHILD";
        if let Ok(mode) = std::env::var(CHILD) {
            if mode == "reverse" {
                let _ = symbol!(
                    "fingerprint_model::z",
                    "fingerprint_model::y",
                    "fingerprint_model::x"
                );
            } else {
                let _ = symbol!(
                    "fingerprint_model::x",
                    "fingerprint_model::y",
                    "fingerprint_model::z"
                );
            }
            let cyclic = if mode == "ordinary" {
                ""
            } else {
                "cyclesymmetric"
            };
            let call = |arguments: &str| format!("fingerprint_model::{{{cyclic}}}::c({arguments})");
            let (x, y, z) = (
                "fingerprint_model::x",
                "fingerprint_model::y",
                "fingerprint_model::z",
            );
            let c = call(&format!("{x},{y},{z}"));
            let rotated = call(&format!("{y},{z},{x}"));
            let reflected = call(&format!("{x},{z},{y}"));
            let expressions = [
                c.clone(),
                rotated,
                reflected.clone(),
                format!("fingerprint_model::{{antisymmetric}}::a({c},{reflected})"),
                format!("fingerprint_model::{{antisymmetric}}::a({reflected},{c})"),
                format!("(1+2i/3)*({x}+{y})*({z})^-2+{c}"),
                format!("fingerprint_other::x+{c}"),
                format!("fingerprint_another::x+{c}"),
            ];
            let mut input: serde_json::Value =
                serde_json::from_str(include_str!("../tests/fixtures/scalars_2p_3p.json")).unwrap();
            for (index, expression) in expressions.into_iter().enumerate() {
                input["propagators"][0]["numerator"] = expression.into();
                let model = Model::from_json(&input.to_string()).unwrap();
                println!("FINGERPRINT[{index}]={}", model.fingerprint());
            }
            return;
        }
        let outputs: Vec<Vec<String>> = ["forward", "reverse", "ordinary"].into_iter()
            .map(|mode| {
                let output = std::process::Command::new(std::env::current_exe().unwrap())
                    .args(["--exact", "model::tests::fingerprints_ignore_registration_order_and_preserve_function_attributes", "--nocapture"])
                    .env(CHILD, mode)
                    .output().unwrap();
                assert!(output.status.success(), "child {mode}: {}\n{}",
                    String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
                let rows: Vec<_> = String::from_utf8(output.stdout).unwrap().lines()
                    .filter(|line| line.starts_with("FINGERPRINT["))
                    .map(|line| line.split_once('=').unwrap().1.to_owned()).collect();
                assert_eq!(rows.len(), 8);
                rows
            }).collect();
        assert_eq!(outputs[0], outputs[1]);
        assert_eq!(outputs[0][0], outputs[0][1]);
        assert_ne!(outputs[0][0], outputs[0][2]);
        assert_ne!(outputs[0][3], outputs[0][4]);
        assert_ne!(outputs[0][6], outputs[0][7]);
        assert_ne!(outputs[0][0], outputs[2][0]);
        assert_ne!(outputs[2][0], outputs[2][1]);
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
    fn structure_fingerprints_ignore_values_and_follow_expressions() {
        let original = Model::from_json(&model_json("GC1")).unwrap();
        let structure = original.structure_fingerprint();
        assert_ne!(structure, original.fingerprint());
        let mut updated = original.clone();
        updated
            .apply_parameter_card_with(
                &ParameterCard::from_iter([("mass".to_owned(), ComplexValue::new(3.0, 0.0))]),
                &mut |_| {
                    Ok::<_, Infallible>(EvaluatedValues {
                        internal_parameters: BTreeMap::from([(
                            "double_mass".to_owned(),
                            ComplexValue::new(6.0, 0.0),
                        )]),
                        couplings: BTreeMap::from([(
                            "GC1".to_owned(),
                            ComplexValue::new(6.0, 0.0),
                        )]),
                    })
                },
            )
            .unwrap();
        assert_ne!(updated.fingerprint(), original.fingerprint());
        assert_eq!(updated.structure_fingerprint(), structure);

        // One ULP stands in for a dependent evaluated by another libm.
        let mut definition = updated.clone().into_definition();
        let value = definition.couplings[0].value.as_mut().unwrap();
        value.re = f64::from_bits(value.re.to_bits() + 1);
        assert_eq!(
            Model::new(definition).unwrap().structure_fingerprint(),
            structure
        );

        let mut restructured = updated.into_definition();
        restructured.parameters[2].expression = Some("3*mass".to_owned());
        assert_ne!(
            Model::new(restructured).unwrap().structure_fingerprint(),
            structure
        );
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

    fn load_sm_with(edit: impl FnOnce(&mut ModelDefinition)) -> Result<Model, ModelError> {
        let mut definition = Model::standard_model().definition();
        edit(&mut definition);
        Model::from_json(&serde_json::to_string(&definition).unwrap())
    }

    fn quartet_rejection(result: Result<Model, ModelError>) -> String {
        match result {
            Err(ModelError::Validation(
                error @ ModelValidationError::CovariantCutMultiplet { .. },
            )) => error.to_string(),
            other => panic!("expected a covariant-cut multiplet rejection, got {other:?}"),
        }
    }

    fn drop_propagators(definition: &mut ModelDefinition, particles: &[&str]) {
        definition
            .propagators
            .retain(|propagator| !particles.contains(&propagator.particle.as_str()));
    }

    fn set_denominators(definition: &mut ModelDefinition, particles: &[&str], denominator: &str) {
        for propagator in &mut definition.propagators {
            if particles.contains(&propagator.particle.as_str()) {
                propagator.denominator = denominator.to_owned();
            }
        }
    }

    const W_SECTOR: [&str; 8] = ["W+", "W-", "G+", "G-", "ghWp", "ghWp~", "ghWm", "ghWm~"];

    #[test]
    fn covariant_multiplets_accept_conjugate_propagator_fallbacks() {
        let model =
            load_sm_with(|definition| drop_propagators(definition, &["W-", "ghWm"])).unwrap();
        assert!(model.covariant_cut_multiplets().contains_key(&-24));
        for (fallback, owner) in [("W-", "W+"), ("ghWm", "ghWm~")] {
            let (id, reversed) = model
                .particle_propagator(model.particle(fallback).unwrap())
                .unwrap()
                .unwrap();
            assert!(reversed);
            assert_eq!(
                model.propagator_by_id(id).unwrap().particle,
                model.particle_id(owner).unwrap()
            );
        }
        // An explicit propagator keeps precedence over the conjugate's template.
        let (_, reversed) = model
            .particle_propagator(model.particle("W+").unwrap())
            .unwrap()
            .unwrap();
        assert!(!reversed);
    }

    #[test]
    fn covariant_multiplets_reject_unusable_conjugate_propagator_fallbacks() {
        let missing = quartet_rejection(load_sm_with(|definition| {
            drop_propagators(definition, &["W+", "W-"]);
        }));
        assert!(missing.contains("no propagator"), "{missing}");

        let mismatched = quartet_rejection(load_sm_with(|definition| {
            drop_propagators(definition, &["ghWm"]);
            set_denominators(definition, &["ghWm~"], "P(idx(1,1))^2-2*MW^2");
        }));
        assert!(
            mismatched.contains("same propagator denominator"),
            "{mismatched}"
        );

        // An odd denominator is accepted when every member declares it directly,
        // but its conjugate template describes the reversed momentum.
        let odd = "P(idx(1,1))^2-MW^2+MW*P(idx(1,1))";
        load_sm_with(|definition| set_denominators(definition, &W_SECTOR, odd)).unwrap();
        let reversed = quartet_rejection(load_sm_with(|definition| {
            set_denominators(definition, &W_SECTOR, odd);
            drop_propagators(definition, &["W-"]);
        }));
        assert!(reversed.contains("even in the momentum"), "{reversed}");

        // The difference of two ways to write the momentum is no odd term.
        load_sm_with(|definition| {
            let spelled = "P(1)^2-MW^2+MW*(P-P(idx(1,1)))";
            set_denominators(definition, &W_SECTOR, spelled);
            drop_propagators(definition, &["W-"]);
        })
        .unwrap();
    }

    #[test]
    fn native_ufo_conjugation_lowers_scalar_definitions() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        definition.parameters[2].parameter_type = ParameterType::Complex;
        definition.parameters[2].expression = Some("complexconjugate(3+4𝑖)".to_owned());
        definition.couplings[0].expression =
            "complexconjugate(1𝑖)+complexconjugate(complexconjugate(2+3𝑖))".to_owned();
        let cached_value = definition.couplings[0].value;
        let model = Model::new(definition).unwrap();

        assert_eq!(
            model.parameter("double_mass").unwrap().expression,
            Some(Atom::num(3) - Atom::num(4) * Atom::i())
        );
        assert_eq!(
            model.coupling("GC1").unwrap().expression,
            Atom::num(2) + Atom::num(2) * Atom::i()
        );
        assert_eq!(model.coupling("GC1").unwrap().value, cached_value);
        let restored = Model::from_json(&model.to_json().unwrap()).unwrap();
        assert_eq!(restored.fingerprint(), model.fingerprint());
    }

    #[test]
    fn native_ufo_conjugation_preserves_other_function_contracts() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        let source = "other_model::complexconjugate(1𝑖)+UFO::complexconjugate(1𝑖,2𝑖)";
        definition.couplings[0].expression = source.to_owned();
        let expected = parse_expression(EntityKind::Coupling, "GC1", "expression", source).unwrap();
        let model = Model::new(definition.clone()).unwrap();
        assert_eq!(model.coupling("GC1").unwrap().expression, expected);

        definition.functions.push(ModelFunctionDefinition {
            name: "complexconjugate".to_owned(),
            arguments: vec!["z".to_owned()],
            expression: Some("z+1".to_owned()),
        });
        definition.couplings[0].expression = "complexconjugate(1𝑖)".to_owned();
        let model = Model::new(definition).unwrap();
        assert_eq!(
            model.coupling("GC1").unwrap().expression,
            function!(symbol!("UFO::complexconjugate"), Atom::i())
        );
        assert_eq!(model.function("complexconjugate").unwrap().arguments, ["z"]);
    }

    #[test]
    fn standard_model_gc100_conjugates_a_nonreal_mixing_entry() {
        let model = Model::standard_model();
        let source = Atom::var(symbol!("UFO::GC_100"));
        let mixing = Atom::var(symbol!("UFO::CKM1x1"));
        let expanded = model.expand_couplings(&source);
        let conjugate = model.coupling("GC_40").unwrap().expression.clone()
            * (Atom::num(3) - Atom::num(4) * Atom::i());
        let specialized = expanded
            .replace(mixing.to_pattern())
            .with(Atom::num(3) + Atom::num(4) * Atom::i());
        assert_eq!(specialized, conjugate);
        assert_eq!(source, Atom::var(symbol!("UFO::GC_100")));
        expanded
            .as_view()
            .to_evaluation_tree(
                &FunctionMap::new(),
                &[
                    mixing,
                    Atom::var(symbol!("UFO::ee")),
                    Atom::var(symbol!("UFO::sw")),
                ],
            )
            .unwrap();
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
    fn coupling_expansion_leaves_unrelated_wildcard_like_symbols_untouched() {
        let mut definition: Value = serde_json::from_str(&model_json("GC1")).unwrap();
        definition["couplings"][0]["expression"] = "g_eff".into();
        definition["parameters"]
            .as_array_mut()
            .unwrap()
            .push(json!({
                "name": "g_eff", "nature": "external", "parameter_type": "real",
                "expression": null, "value": [2.0, 0.0]
            }));
        let model = Model::from_json(&definition.to_string()).unwrap();
        let unrelated = Atom::var(symbol!("other_model::untouched_"));
        let expression = Atom::var(symbol!("UFO::GC1")) + &unrelated;
        assert_eq!(
            model.expand_couplings(&expression),
            Atom::var(symbol!("UFO::g_eff")) + unrelated
        );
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
    fn parameter_expansion_leaves_unrelated_wildcard_like_symbols_untouched() {
        let mut definition: ModelDefinition = serde_json::from_str(&model_json("GC1")).unwrap();
        let mut external = definition.parameters[1].clone();
        external.name = "external_val".to_owned();
        external.lhacode = Some(vec![999]);
        let mut derived = definition.parameters[2].clone();
        derived.name = "derived_val".to_owned();
        derived.expression = Some("2*external_val".to_owned());
        definition.parameters[2].expression = Some("derived_val+mass".to_owned());
        definition.parameters.extend([external, derived]);
        let model = Model::from_json(&serde_json::to_string(&definition).unwrap()).unwrap();
        let unrelated = Atom::var(symbol!("other_model::unrelated_"));
        let source = Atom::var(symbol!("UFO::double_mass")) + &unrelated;
        let expected = Atom::var(symbol!("UFO::external_val")) * 2
            + Atom::var(symbol!("UFO::mass"))
            + unrelated;
        let expanded = model.expand_parameters(&source).unwrap();
        assert_eq!(expanded, expected);
        assert_eq!(model.expand_parameters(&expanded).unwrap(), expanded);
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
    fn massless_particles_fold_their_mass_into_zero_in_a_new_model() {
        let model = Model::standard_model();
        let top = model.particle_id("t").unwrap();
        let massless = model.with_massless_particles([top]).unwrap();

        assert!(!model.particle_is_massless(top));
        let zero = massless.parameter_id("ZERO").unwrap();
        for name in ["t", "t~"] {
            let particle = massless.particle(name).unwrap();
            assert_eq!(particle.mass, zero);
            assert!(particle.symbolic_mass(&massless).is_zero());
        }
        assert_eq!(
            massless.propagator("t_propFeynman").unwrap().denominator,
            parse_expression(
                EntityKind::Propagator,
                "t_propFeynman",
                "denominator",
                "P(idx(1,1))^2"
            )
            .unwrap()
        );
        let card = massless.default_parameter_card().unwrap();
        assert!(!card.contains_key("MT"));
        assert!(card.contains_key("WT") && card.contains_key("ymt"));
        assert_eq!(
            massless.parameter("MW").unwrap().value,
            model.parameter("MW").unwrap().value
        );
        assert!(massless.couplings().iter().all(|c| c.value.is_some()));

        let photon = model.particle_id("a").unwrap();
        assert_ne!(
            massless.structure_fingerprint(),
            model.structure_fingerprint()
        );
        assert_eq!(
            massless
                .with_massless_particles([massless.particle_id("t").unwrap()])
                .unwrap()
                .fingerprint(),
            massless.fingerprint()
        );
        assert_eq!(
            model
                .with_massless_particles([photon])
                .unwrap()
                .fingerprint(),
            model.fingerprint()
        );
        assert_eq!(
            model.with_zero_parameters([zero]).unwrap().fingerprint(),
            model.fingerprint()
        );
        assert!(
            model
                .with_massless_particles([ParticleId::from_index(model.particles().len())])
                .is_err()
        );
    }

    #[test]
    fn zeroed_parameters_clear_only_dependent_values() {
        let model = Model::standard_model();
        let massless = model
            .with_massless_particles([model.particle_id("H").unwrap()])
            .unwrap();

        assert!(massless.particle("H").unwrap().is_massless(&massless));
        let mh = massless.parameter("MH").unwrap();
        assert_eq!(mh.nature, ParameterNature::Internal);
        assert_eq!(mh.value, Some(ComplexValue::new(0.0, 0.0)));
        // lam = MH^2 / (2 vev^2), and muH depends on lam.
        for name in ["lam", "muH"] {
            assert_eq!(massless.parameter(name).unwrap().value, None);
        }
        for name in ["MW", "CKM1x1"] {
            assert_eq!(
                massless.parameter(name).unwrap().value,
                model.parameter(name).unwrap().value
            );
        }
        assert_eq!(massless.coupling("GC_31").unwrap().value, None);
        assert_eq!(
            massless.coupling("GC_1").unwrap().value,
            model.coupling("GC_1").unwrap().value
        );

        // Covariant cut multiplets require a massive vector, so validation
        // rejects a massless Z rather than silently dropping the multiplet.
        assert!(
            model
                .with_massless_particles([model.particle_id("Z").unwrap()])
                .is_err()
        );
    }

    #[test]
    fn evaluators_receive_exact_zeros_as_known_values() {
        let model = Model::standard_model();
        let mut massless = model
            .with_massless_particles([model.particle_id("H").unwrap()])
            .unwrap();
        let zero = ComplexValue::new(0.0, 0.0);
        massless
            .recompute_with(&mut |request: EvaluationRequest| {
                for name in ["MH", "ZERO"] {
                    assert_eq!(request.known_parameters[name], zero);
                    assert!(request.internal_parameters.iter().all(|p| p.name != name));
                }
                let values = |expressions: &[ModelExpression]| {
                    expressions
                        .iter()
                        .map(|expression| (expression.name.clone(), zero))
                        .collect()
                };
                Ok::<_, std::convert::Infallible>(EvaluatedValues {
                    internal_parameters: values(&request.internal_parameters),
                    couplings: values(&request.couplings),
                })
            })
            .unwrap();

        assert_eq!(massless.parameter("MH").unwrap().value, Some(zero));
        assert_eq!(massless.parameter("lam").unwrap().value, Some(zero));
    }

    #[test]
    fn parameter_cards_reject_nonzero_values_for_exact_zeros() {
        let model = Model::standard_model();
        let top = model.particle_id("t").unwrap();
        let mut massless = model.with_massless_particles([top]).unwrap();
        let original_card = model.default_parameter_card().unwrap();
        let before = massless.to_json().unwrap();

        assert!(matches!(
            massless.apply_parameter_card(&original_card),
            Err(ModelError::ExactZeroCardParameter { ref name }) if name == "MT"
        ));
        assert_eq!(massless.to_json().unwrap(), before);

        let mut called = false;
        let mut evaluator = |_request: EvaluationRequest| {
            called = true;
            Ok::<_, std::convert::Infallible>(EvaluatedValues::default())
        };
        assert!(matches!(
            massless.apply_parameter_card_with(&original_card, &mut evaluator),
            Err(RecomputeError::Model(ModelError::ExactZeroCardParameter {
                ref name
            })) if name == "MT"
        ));
        assert!(!called);
        assert_eq!(massless.to_json().unwrap(), before);

        assert!(matches!(
            massless.scalar_bindings(Some(&original_card), &BTreeMap::new()),
            Err(ModelError::ExactZeroCardParameter { ref name }) if name == "MT"
        ));

        let nonzero_zero =
            ParameterCard::from_iter([("ZERO".to_owned(), ComplexValue::new(1.0, 0.0))]);
        assert!(matches!(
            massless.apply_parameter_card(&nonzero_zero),
            Err(ModelError::ExactZeroCardParameter { ref name }) if name == "ZERO"
        ));

        let exact_zero_card = ParameterCard::from_iter([
            ("MT".to_owned(), ComplexValue::new(-0.0, 0.0)),
            ("ZERO".to_owned(), ComplexValue::new(0.0, -0.0)),
        ]);
        massless.apply_parameter_card(&exact_zero_card).unwrap();
        assert_eq!(
            massless.parameter("MT").unwrap().value,
            Some(ComplexValue::new(0.0, 0.0))
        );
        assert_eq!(
            massless.parameter("ZERO").unwrap().value,
            Some(ComplexValue::new(0.0, 0.0))
        );
    }

    #[test]
    fn zeroing_mass_does_not_corrupt_other_propagators() {
        let mut definition = Model::from_json(&model_json("GC1"))
            .unwrap()
            .into_definition();
        definition.parameters[1].name = "mass_s".to_owned();
        definition.parameters[2].expression = Some("2*mass_s".to_owned());
        let mut other_mass = definition.parameters[1].clone();
        other_mass.name = "other_mass".to_owned();
        other_mass.lhacode = Some(vec![2]);
        other_mass.value = Some(ComplexValue::new(5.0, 0.0));
        definition.parameters.push(other_mass);

        definition.particles[0].mass = "mass_s".to_owned();
        let mut r = definition.particles[0].clone();
        r.pdg_code = 2;
        r.name = "r".to_owned();
        r.antiname = "r".to_owned();
        r.mass = "other_mass".to_owned();
        r.goldstone = false;
        r.propagator = Some("r_prop".to_owned());
        let mut s2 = r.clone();
        s2.pdg_code = 3;
        s2.name = "s2".to_owned();
        s2.antiname = "s2".to_owned();
        s2.mass = "mass_s".to_owned();
        s2.propagator = None;
        definition.particles.extend([r, s2]);

        definition.propagators[0].denominator = "P^2-mass_s^2".to_owned();
        definition.propagators.push(PropagatorDefinition {
            name: "r_prop".to_owned(),
            particle: "r".to_owned(),
            numerator: "1".to_owned(),
            denominator: "P^2-other_mass^2".to_owned(),
        });

        let model = Model::new(definition).unwrap();
        let massless = model
            .with_massless_particles([model.particle_id("s").unwrap()])
            .unwrap();

        assert!(massless.particle("s").unwrap().is_massless(&massless));
        assert!(massless.particle("s2").unwrap().is_massless(&massless));
        assert!(!massless.particle("r").unwrap().is_massless(&massless));
        assert_eq!(
            massless.propagator("s_prop").unwrap().denominator,
            Atom::var(symbol!("UFO::P")).pow(2)
        );
        assert_eq!(
            massless.propagator("r_prop").unwrap().denominator,
            model.propagator("r_prop").unwrap().denominator
        );
    }

    #[test]
    fn discovered_exact_zeros_without_zero_parameter_keep_zero_value_and_clear_chained_couplings() {
        let mut definition = Model::from_json(&model_json("GC1"))
            .unwrap()
            .into_definition();
        let mut width = definition.parameters[1].clone();
        width.name = "w".to_owned();
        width.lhablock = Some("DECAY".to_owned());
        width.value = Some(ComplexValue::new(0.5, 0.0));
        definition.parameters[0] = width;
        definition.particles[0].width = "w".to_owned();

        let mut derived = definition.particles[0].clone();
        derived.pdg_code = 2;
        derived.name = "d".to_owned();
        derived.antiname = "d".to_owned();
        derived.mass = "double_mass".to_owned();
        derived.goldstone = false;
        derived.propagator = None;
        definition.particles.push(derived);

        let mut chained = definition.couplings[0].clone();
        chained.name = "GC2".to_owned();
        chained.expression = "2*GC1".to_owned();
        chained.value = Some(ComplexValue::new(4.0, 0.0));
        definition.couplings.push(chained);

        let model = Model::new(definition).unwrap();

        // Direct internal-mass specialization leaves the external mass intact.
        let massless_d = model
            .with_massless_particles([model.particle_id("d").unwrap()])
            .unwrap();
        assert!(massless_d.particle("d").unwrap().is_massless(&massless_d));
        assert!(!massless_d.particle("s").unwrap().is_massless(&massless_d));
        assert_eq!(
            massless_d.parameter("double_mass").unwrap().value,
            Some(ComplexValue::new(0.0, 0.0))
        );
        assert_eq!(massless_d.coupling("GC1").unwrap().value, None);
        assert_eq!(massless_d.coupling("GC2").unwrap().value, None);

        // Transitive exact-zero discovery normalizes double_mass to Some(0.0).
        let massless_s = model
            .with_massless_particles([model.particle_id("s").unwrap()])
            .unwrap();
        assert!(massless_s.particle("s").unwrap().is_massless(&massless_s));
        assert!(massless_s.particle("d").unwrap().is_massless(&massless_s));
        let double_mass = massless_s.parameter("double_mass").unwrap();
        assert!(double_mass.is_zero());
        assert_eq!(double_mass.value, Some(ComplexValue::new(0.0, 0.0)));
        assert_eq!(massless_s.coupling("GC1").unwrap().value, None);
        assert_eq!(massless_s.coupling("GC2").unwrap().value, None);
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
    fn rejects_coupling_names_that_are_not_symbols() {
        let json = model_json("GC 1").replace(r#""name":"GC1""#, r#""name":"GC 1""#);
        let error = Model::from_json(&json).unwrap_err();

        assert!(matches!(
            error,
            ModelError::SymbolicParse {
                kind: EntityKind::Coupling,
                ref name,
                field: "name",
                ..
            } if name == "GC 1"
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
    fn rejects_the_name_of_the_momentum() {
        for (name, kind) in [
            ("double_mass", "parameter"),
            ("GC1", "coupling"),
            ("twice", "model function"),
            ("FF1", "form factor"),
        ] {
            for momentum in ["P", "UFO::P"] {
                // The name is refused also if no momentum of the file is a bare `P`.
                for line in ["P^2", "P(1)^2"] {
                    let json = model_json("GC1")
                        .replace(name, momentum)
                        .replace("P^2-mass^2", &format!("{line}-mass^2"));
                    assert_eq!(
                        Model::from_json(&json).unwrap_err().to_string(),
                        format!(
                            "{kind} name '{momentum}' is not allowed because 'P' is the momentum in propagators and vertices: use another name"
                        )
                    );
                }
            }
        }
    }

    #[test]
    fn other_names_may_be_that_of_the_momentum() {
        for name in ["QED", "s", "s_prop", "L1", "V1"] {
            let json = model_json("GC1").replace(&format!("\"{name}\""), "\"P\"");
            Model::from_json(&json).unwrap_or_else(|error| panic!("{name}: {error}"));
        }
    }

    #[test]
    fn expansion_keeps_the_momentum() {
        let coupling = Atom::var(symbol!("UFO::GC1"));
        let mass = Atom::var(symbol!("UFO::mass"));
        for momentum in ["P", "P(1)", "P(idx(1,1))"] {
            let json = model_json("GC1").replace("P^2-mass^2", &format!("{momentum}^2-mass^2"));
            let model = Model::from_json(&json).unwrap();
            let line = &model.propagator("s_prop").unwrap().denominator;
            assert_eq!(model.expand_couplings(line), *line);
            // The coupling is `double_mass`, which is `2*mass`.
            let expanded = model.expand_couplings(&(line.clone() - coupling.clone()));
            assert_eq!(
                model.expand_parameters(&expanded).unwrap(),
                line.clone() - mass.clone() * 2
            );
        }
    }

    #[test]
    fn rejects_trailing_underscore_symbolic_names() {
        let base = Model::from_json(&model_json("GC1")).unwrap();

        let mut definition = base.clone().into_definition();
        let mut parameter = definition.parameters[1].clone();
        parameter.name = "g_".to_owned();
        definition.parameters.push(parameter);
        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::TrailingUnderscoreName {
                    kind: EntityKind::Parameter,
                    ref name,
                }
            )) if name == "g_"
        ));

        let mut definition = base.clone().into_definition();
        let mut coupling = definition.couplings[0].clone();
        coupling.name = "GC_".to_owned();
        definition.couplings.push(coupling);
        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::TrailingUnderscoreName {
                    kind: EntityKind::Coupling,
                    ref name,
                }
            )) if name == "GC_"
        ));

        let mut definition = base.clone().into_definition();
        let mut function = definition.functions[0].clone();
        function.name = "twice_".to_owned();
        definition.functions.push(function);
        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::TrailingUnderscoreName {
                    kind: EntityKind::ModelFunction,
                    ref name,
                }
            )) if name == "twice_"
        ));

        let mut definition = base.clone().into_definition();
        let mut form_factor = definition.form_factors[0].clone();
        form_factor.name = "FF_".to_owned();
        definition.form_factors.push(form_factor);
        assert!(matches!(
            Model::new(definition),
            Err(ModelError::Validation(
                ModelValidationError::TrailingUnderscoreName {
                    kind: EntityKind::FormFactor,
                    ref name,
                }
            )) if name == "FF_"
        ));

        // Internal underscores remain allowed.
        let mut definition = base.into_definition();
        let mut parameter = definition.parameters[1].clone();
        parameter.name = "g_eff".to_owned();
        definition.parameters.push(parameter);
        assert!(Model::new(definition).is_ok());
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

    #[test]
    fn momentum_conservation_shortens_only_reducible_lorentz_structures() {
        let parse = |spins: &[i64], structure: &str| LorentzStructure {
            name: "L".to_owned(),
            spins: spins.to_vec(),
            structure: parse_expression(EntityKind::LorentzStructure, "L", "structure", structure)
                .unwrap(),
        };
        let ghost: &[i64] = &[-1, -1, 3];
        for (spins, structure, reduced) in [
            // The FeynRules ghost-gluon rule, in both UFO leg spellings.
            (ghost, "P(3,2) + P(3,3)", "-P(3,1)"),
            (
                ghost,
                "P(idx(1,3),idx(1,2)) + P(idx(1,3),idx(1,3))",
                "-P(idx(1,3),idx(1,1))",
            ),
            (
                &[1, 1, 1, 1],
                "2*P(1,1) + 2*P(1,2) + 2*P(1,3) - P(1,4)",
                "-3*P(1,4)",
            ),
            // A complete sum vanishes; its cofactor and other summands stay.
            (
                &[3, 3, 3],
                "P(3,1)*Metric(1,2) + P(3,2)*Metric(1,2) + P(3,3)*Metric(1,2) \
                 + P(1,2)*Metric(2,3)",
                "P(1,2)*Metric(2,3)",
            ),
            // Shortest forms, products of momenta and factorized sums stay.
            (ghost, "P(3,2)", "P(3,2)"),
            (&[3, 1, 1], "P(1,2) - P(1,3)", "P(1,2) - P(1,3)"),
            (
                &[1, 1, 1],
                "P(-1,2)*P(-1,2) + P(-1,2)*P(-1,3)",
                "P(-1,2)*P(-1,2) + P(-1,2)*P(-1,3)",
            ),
            (ghost, "(P(3,2) + P(3,3))*2", "(P(3,2) + P(3,3))*2"),
        ] {
            let mut lorentz = parse(spins, structure);
            lorentz.structure = lorentz.reduced_by_momentum_conservation();
            assert_eq!(
                lorentz.structure,
                parse(spins, reduced).structure,
                "{structure}"
            );
            assert_eq!(
                lorentz.reduced_by_momentum_conservation(),
                lorentz.structure,
                "{structure}"
            );
        }

        let model = Model::standard_model();
        let reducible = model
            .lorentz_structures()
            .iter()
            .filter(|lorentz| lorentz.reduced_by_momentum_conservation() != lorentz.structure)
            .map(|lorentz| lorentz.name.as_str())
            .collect::<Vec<_>>();
        assert_eq!(reducible, ["UUV1"]);
    }
}
