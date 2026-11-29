//! Model-level declarations of format version 2: regularisation and
//! counterterm conventions, gauge groups, multiplets, flavour structure and
//! the operators that vertex rules come from.
//!
//! These records are metadata. Generation still works on the particles and
//! vertex rules; the declarations state the conventions in which those rules
//! are written and are validated against them.

use std::collections::BTreeMap;
use std::fmt::{Display, Formatter, Result as FmtResult};

use serde::{Deserialize, Serialize};
use symbolica::atom::{Atom, AtomView, Symbol};

use super::semantics::VertexRole;
use super::{ParameterId, export_expression, parse_expression};
use crate::{EntityKind, ModelError, ModelValidationError};

/// The dimensional-regularisation scheme of the regulated action.
///
/// # Examples
///
/// ```
/// use feynkit_model::RegularizationScheme;
///
/// assert_eq!(RegularizationScheme::Bmhv.to_string(), "BMHV");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum RegularizationScheme {
    /// Breitenlohner-Maison-'t Hooft-Veltman: a non-anticommuting `gamma5`
    /// that anticommutes only with the four-dimensional (barred) gammas.
    #[serde(rename = "BMHV")]
    Bmhv,
    /// Naive dimensional regularisation with an anticommuting `gamma5`.
    #[serde(rename = "NDR")]
    Ndr,
}

impl Display for RegularizationScheme {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(match self {
            Self::Bmhv => "BMHV",
            Self::Ndr => "NDR",
        })
    }
}

/// The subtraction scheme of the singular counterterms.
///
/// # Examples
///
/// ```
/// use feynkit_model::RenormalizationScheme;
///
/// assert_eq!(RenormalizationScheme::default(), RenormalizationScheme::MsBar);
/// ```
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub enum RenormalizationScheme {
    /// Modified minimal subtraction: the loop measure carries
    /// `(4 pi e^-gamma_E)^eps mu^(2 eps)` and counterterms are pure poles.
    #[default]
    #[serde(rename = "MSbar")]
    MsBar,
    /// Minimal subtraction: pure poles with the measure `mu^(2 eps)`.
    #[serde(rename = "MS")]
    Ms,
}

impl RenormalizationScheme {
    /// Whether this is the default scheme, omitted from files.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::RenormalizationScheme;
    ///
    /// assert!(RenormalizationScheme::MsBar.is_default());
    /// ```
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// How a stored counterterm vertex relates to its operator.
///
/// # Examples
///
/// ```
/// use feynkit_model::CountertermVertexNormalization;
///
/// assert_eq!(
///     CountertermVertexNormalization::default(),
///     CountertermVertexNormalization::IVertexFunction
/// );
/// ```
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
#[serde(rename_all = "snake_case")]
pub enum CountertermVertexNormalization {
    /// The written vertex (sum over colour and Lorentz structures times
    /// couplings) is `i` times the vertex function `V` of the operator: the
    /// functional derivative of the action term with respect to the legs, in
    /// the order of the rule's particles, all momenta incoming. This is the
    /// convention of tree-level UFO vertices.
    #[default]
    IVertexFunction,
}

/// Whether stored counterterm couplings contain their loop factor.
///
/// # Examples
///
/// ```
/// use feynkit_model::LoopFactorConvention;
///
/// assert_eq!(LoopFactorConvention::default(), LoopFactorConvention::Explicit);
/// ```
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
#[serde(rename_all = "snake_case")]
pub enum LoopFactorConvention {
    /// A coupling of loop order `l` contains `(1/(16 pi^2))^l` explicitly;
    /// nothing has to be multiplied by the consumer.
    #[default]
    Explicit,
}

/// The convention in which counterterm couplings are stored.
///
/// # Examples
///
/// ```
/// use feynkit_model::CountertermConvention;
///
/// assert!(CountertermConvention::default().is_default());
/// ```
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub struct CountertermConvention {
    /// Relation between the written vertex and the operator.
    #[serde(default)]
    pub vertex: CountertermVertexNormalization,
    /// Whether the loop factor is part of the coupling.
    #[serde(default)]
    pub loop_factor: LoopFactorConvention,
}

impl CountertermConvention {
    /// Whether this is the default convention, omitted from files.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::CountertermConvention;
    ///
    /// assert!(CountertermConvention::default().is_default());
    /// ```
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct RegularizationDefinition {
    pub scheme: RegularizationScheme,
    pub epsilon: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub evanescent_tag: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dimension: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hat_dimension: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub renormalization_scale: Option<String>,
    #[serde(default, skip_serializing_if = "RenormalizationScheme::is_default")]
    pub renormalization_scheme: RenormalizationScheme,
    #[serde(default, skip_serializing_if = "CountertermConvention::is_default")]
    pub counterterm_convention: CountertermConvention,
}

/// The regulator and the conventions of regulated vertex rules.
///
/// The space-time dimension is `d = 4 - 2 eps` with `eps` the symbol
/// [`Regularization::epsilon`]. In the BMHV scheme every Lorentz index is
/// split into a four-dimensional (barred) part and a `(d - 4)`-dimensional
/// (hatted) part. The optional evanescent tag `eta` marks the dimension of
/// closed hatted index cycles, `ghat^mu_mu = -2 eta`; it equals `eps`
/// numerically and is kept symbolic until the pole parts are taken.
///
/// # Examples
///
/// ```
/// use feynkit_model::Model;
/// use symbolica::parse;
///
/// let json = Model::phi4().to_json()?;
/// let mut value: serde_json::Value = serde_json::from_str(&json).unwrap();
/// value["schema_version"] = 2.into();
/// value["regularization"] =
///     serde_json::json!({"scheme": "BMHV", "epsilon": "eps", "evanescent_tag": "eta"});
/// let model = Model::from_json(&value.to_string())?;
/// let regularization = model.regularization().unwrap();
/// assert_eq!(regularization.dimension_value(), parse!("4-2*UFO::eps"));
/// assert_eq!(regularization.hat_dimension_value(), parse!("-2*UFO::eta"));
/// # Ok::<(), feynkit_model::ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Regularization {
    /// The regularisation scheme.
    pub scheme: RegularizationScheme,
    /// The regulator `eps` of `d = 4 - 2 eps`.
    pub epsilon: Symbol,
    /// The tag `eta` of closed evanescent index cycles, if used.
    pub evanescent_tag: Option<Symbol>,
    /// A symbol for the full dimension `d`, for lowerings that need one.
    pub dimension: Option<Symbol>,
    /// A symbol for the dimension of the hatted subspace, `d - 4`.
    pub hat_dimension: Option<Symbol>,
    /// The renormalisation scale `mu`, if named.
    pub renormalization_scale: Option<Symbol>,
    /// The subtraction scheme of the singular counterterms.
    pub renormalization_scheme: RenormalizationScheme,
    /// The convention of stored counterterm couplings.
    pub counterterm_convention: CountertermConvention,
}

impl Regularization {
    /// The value of the full dimension, `4 - 2 eps`.
    ///
    /// # Examples
    ///
    /// See [`Regularization`].
    ///
    /// ```
    /// # use feynkit_model::Model;
    /// # let mut value: serde_json::Value = serde_json::from_str(&Model::phi4().to_json()?).unwrap();
    /// # value["schema_version"] = 2.into();
    /// # value["regularization"] = serde_json::json!({"scheme": "NDR", "epsilon": "ep"});
    /// let model = Model::from_json(&value.to_string())?;
    /// assert_eq!(
    ///     model.regularization().unwrap().dimension_value(),
    ///     symbolica::parse!("4-2*UFO::ep")
    /// );
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn dimension_value(&self) -> Atom {
        Atom::num(4) - Atom::num(2) * Atom::var(self.epsilon)
    }

    /// The value of the hatted dimension `d - 4`: `-2 eta` with an evanescent
    /// tag, `-2 eps` without.
    ///
    /// # Examples
    ///
    /// See [`Regularization`].
    ///
    /// ```
    /// # use feynkit_model::Model;
    /// # let mut value: serde_json::Value = serde_json::from_str(&Model::phi4().to_json()?).unwrap();
    /// # value["schema_version"] = 2.into();
    /// # value["regularization"] = serde_json::json!({"scheme": "BMHV", "epsilon": "ep"});
    /// let model = Model::from_json(&value.to_string())?;
    /// assert_eq!(
    ///     model.regularization().unwrap().hat_dimension_value(),
    ///     symbolica::parse!("-2*UFO::ep")
    /// );
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn hat_dimension_value(&self) -> Atom {
        Atom::num(-2) * Atom::var(self.evanescent_tag.unwrap_or(self.epsilon))
    }

    pub(crate) fn from_definition(
        definition: &RegularizationDefinition,
    ) -> Result<Self, ModelError> {
        let parse = |field: &'static str, text: &str| -> Result<Symbol, ModelError> {
            let atom = parse_expression(EntityKind::Regularization, "regularization", field, text)?;
            match atom.as_view() {
                AtomView::Var(variable) => Ok(variable.get_symbol()),
                _ => Err(ModelValidationError::Regularization {
                    reason: format!("'{field}' must be a single symbol, found '{text}'"),
                }
                .into()),
            }
        };
        let optional = |field: &'static str, text: &Option<String>| {
            text.as_deref().map(|text| parse(field, text)).transpose()
        };
        let regularization = Self {
            scheme: definition.scheme,
            epsilon: parse("epsilon", &definition.epsilon)?,
            evanescent_tag: optional("evanescent_tag", &definition.evanescent_tag)?,
            dimension: optional("dimension", &definition.dimension)?,
            hat_dimension: optional("hat_dimension", &definition.hat_dimension)?,
            renormalization_scale: optional(
                "renormalization_scale",
                &definition.renormalization_scale,
            )?,
            renormalization_scheme: definition.renormalization_scheme,
            counterterm_convention: definition.counterterm_convention,
        };
        let mut symbols = vec![("epsilon", regularization.epsilon)];
        for (field, symbol) in [
            ("evanescent_tag", regularization.evanescent_tag),
            ("dimension", regularization.dimension),
            ("hat_dimension", regularization.hat_dimension),
            (
                "renormalization_scale",
                regularization.renormalization_scale,
            ),
        ] {
            if let Some(symbol) = symbol {
                if let Some((other, _)) = symbols.iter().find(|(_, seen)| *seen == symbol) {
                    return Err(ModelValidationError::Regularization {
                        reason: format!("'{field}' and '{other}' name the same symbol"),
                    }
                    .into());
                }
                symbols.push((field, symbol));
            }
        }
        Ok(regularization)
    }

    pub(crate) fn definition(&self) -> RegularizationDefinition {
        let name = |symbol: Symbol| export_expression(&Atom::var(symbol));
        RegularizationDefinition {
            scheme: self.scheme,
            epsilon: name(self.epsilon),
            evanescent_tag: self.evanescent_tag.map(name),
            dimension: self.dimension.map(name),
            hat_dimension: self.hat_dimension.map(name),
            renormalization_scale: self.renormalization_scale.map(name),
            renormalization_scheme: self.renormalization_scheme,
            counterterm_convention: self.counterterm_convention,
        }
    }
}

/// The type of a gauge group.
///
/// # Examples
///
/// ```
/// use feynkit_model::GaugeGroupKind;
///
/// assert_eq!(GaugeGroupKind::U1.to_string(), "U1");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum GaugeGroupKind {
    /// The special unitary group SU(n).
    #[serde(rename = "SU")]
    Su,
    /// The abelian group U(1).
    #[serde(rename = "U1")]
    U1,
}

impl Display for GaugeGroupKind {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(match self {
            Self::Su => "SU",
            Self::U1 => "U1",
        })
    }
}

/// A generator-native index space that a gauge group is lowered to.
///
/// # Examples
///
/// ```
/// use feynkit_model::NativeIndexSpace;
///
/// let space: NativeIndexSpace = serde_json::from_str("\"color\"").unwrap();
/// assert_eq!(space, NativeIndexSpace::Color);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NativeIndexSpace {
    /// The SU(3) colour space of the particles' UFO `color` field.
    Color,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct GaugeGroupDefinition {
    pub name: String,
    pub kind: GaugeGroupKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub n: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coupling: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub native: Option<NativeIndexSpace>,
}

/// A factor of the gauge group.
///
/// Only a factor with `native` set is an index space of the generator; the
/// representations of all other factors are written out in components
/// (separate particles), and this record documents them.
///
/// # Examples
///
/// ```
/// use feynkit_model::{GaugeGroupKind, Model};
///
/// let mut value: serde_json::Value = serde_json::from_str(&Model::phi4().to_json()?).unwrap();
/// value["schema_version"] = 2.into();
/// value["gauge_groups"] = serde_json::json!([{"name": "SU2L", "kind": "SU", "n": 2}]);
/// let model = Model::from_json(&value.to_string())?;
/// let group = model.gauge_group("SU2L")?;
/// assert_eq!((group.kind, group.n), (GaugeGroupKind::Su, Some(2)));
/// assert!(group.native.is_none());
/// # Ok::<(), feynkit_model::ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GaugeGroup {
    /// Unique name, used as a key of particle representations and multiplet
    /// components.
    pub name: String,
    /// SU(n) or U(1).
    pub kind: GaugeGroupKind,
    /// `n` of SU(n); `None` or 1 for U(1).
    pub n: Option<u32>,
    /// The parameter holding the gauge coupling, if declared.
    pub coupling: Option<ParameterId>,
    /// The generator-native index space, if the group is not in components.
    pub native: Option<NativeIndexSpace>,
}

/// The position of a particle in a multiplet written in components.
///
/// Components are 1-based and keyed by gauge-group name, or by `flavour` for
/// the family index.
///
/// # Examples
///
/// ```
/// use std::collections::BTreeMap;
///
/// use feynkit_model::Multiplet;
///
/// let up_left = Multiplet {
///     name: "Q".to_owned(),
///     components: BTreeMap::from([("SU2L".to_owned(), 1), ("flavour".to_owned(), 1)]),
/// };
/// assert_eq!(up_left.component("SU2L"), Some(1));
/// assert_eq!(up_left.component("SU3C"), None);
/// ```
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct Multiplet {
    /// Name of the multiplet field (shared by all its components).
    pub name: String,
    /// The 1-based component in each component-written index space.
    #[serde(default)]
    pub components: BTreeMap<String, u32>,
}

impl Multiplet {
    /// The key of the family index in [`Multiplet::components`].
    pub const FLAVOUR: &'static str = "flavour";

    /// The component in one index space, if this multiplet is written in
    /// components of that space.
    ///
    /// # Examples
    ///
    /// See [`Multiplet`].
    ///
    /// ```
    /// use feynkit_model::Multiplet;
    ///
    /// assert_eq!(Multiplet { name: "L".to_owned(), components: Default::default() }.component("flavour"), None);
    /// ```
    pub fn component(&self, space: &str) -> Option<u32> {
        self.components.get(space).copied()
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct FlavourMatrixDefinition {
    pub name: String,
    pub rows: u32,
    pub cols: u32,
    pub entries: Vec<Vec<Option<String>>>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct FlavourDefinition {
    pub families: u32,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub matrices: Vec<FlavourMatrixDefinition>,
}

/// A coupling matrix in family space whose entries are model parameters.
///
/// # Examples
///
/// See [`Flavour`].
///
/// ```
/// # use feynkit_model::Model;
/// # let model = Model::phi4();
/// let matrix = feynkit_model::FlavourMatrix {
///     name: "Y".to_owned(),
///     rows: 1,
///     cols: 1,
///     entries: vec![vec![Some(model.parameter_id("lam")?)]],
/// };
/// assert_eq!(matrix.entry(0, 0), Some(model.parameter_id("lam")?));
/// # Ok::<(), feynkit_model::ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlavourMatrix {
    /// Unique matrix name, for example `Yu`.
    pub name: String,
    /// Number of rows.
    pub rows: u32,
    /// Number of columns.
    pub cols: u32,
    /// Row-major entries; `None` is a structural zero.
    pub entries: Vec<Vec<Option<ParameterId>>>,
}

impl FlavourMatrix {
    /// The parameter of entry `(row, col)` (0-based), or `None` for a
    /// structural zero or an index outside the matrix.
    ///
    /// # Examples
    ///
    /// See [`FlavourMatrix`].
    ///
    /// ```
    /// let matrix = feynkit_model::FlavourMatrix {
    ///     name: "Y".to_owned(), rows: 1, cols: 1, entries: vec![vec![None]],
    /// };
    /// assert_eq!(matrix.entry(0, 0), None);
    /// ```
    pub fn entry(&self, row: usize, col: usize) -> Option<ParameterId> {
        self.entries.get(row)?.get(col).copied().flatten()
    }
}

/// The family structure of a model written in flavour components.
///
/// # Examples
///
/// ```
/// use feynkit_model::Model;
///
/// let mut value: serde_json::Value = serde_json::from_str(&Model::phi4().to_json()?).unwrap();
/// value["schema_version"] = 2.into();
/// value["flavour"] = serde_json::json!({
///     "families": 1,
///     "matrices": [{"name": "Y", "rows": 1, "cols": 1, "entries": [["lam"]]}],
/// });
/// let model = Model::from_json(&value.to_string())?;
/// let flavour = model.flavour().unwrap();
/// assert_eq!(flavour.families, 1);
/// assert_eq!(flavour.matrix("Y").unwrap().entry(0, 0), Some(model.parameter_id("lam")?));
/// # Ok::<(), feynkit_model::ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Flavour {
    /// Number of families.
    pub families: u32,
    /// Coupling matrices in family space.
    pub matrices: Vec<FlavourMatrix>,
}

impl Flavour {
    /// The matrix with the given name.
    ///
    /// # Examples
    ///
    /// See [`Flavour`].
    ///
    /// ```
    /// let flavour = feynkit_model::Flavour { families: 3, matrices: vec![] };
    /// assert!(flavour.matrix("Yu").is_none());
    /// ```
    pub fn matrix(&self, name: &str) -> Option<&FlavourMatrix> {
        self.matrices.iter().find(|matrix| matrix.name == name)
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct OperatorDefinition {
    pub name: String,
    #[serde(default)]
    pub loop_order: u32,
    #[serde(default, skip_serializing_if = "VertexRole::is_tree")]
    pub role: VertexRole,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub definition: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub vertex_rules: Vec<String>,
}

/// A term of the action whose Feynman rules are vertex rules of the model.
///
/// Vertex rules name their operator in `operator`; the operator states the
/// loop order and role they share. `definition` is the operator in the
/// notation of the tool that wrote the model; it is documentation, never
/// parsed.
///
/// # Examples
///
/// ```
/// use feynkit_model::{Model, VertexRole};
///
/// let mut value: serde_json::Value = serde_json::from_str(&Model::phi4().to_json()?).unwrap();
/// value["schema_version"] = 2.into();
/// value["operators"] = serde_json::json!([{"name": "phi4", "loop_order": 0}]);
/// value["vertex_rules"][0]["operator"] = "phi4".into();
/// let model = Model::from_json(&value.to_string())?;
/// let operator = model.operator("phi4")?;
/// assert_eq!((operator.loop_order, operator.role), (0, VertexRole::Tree));
/// assert_eq!(model.operator_vertex_rules(model.operator_id("phi4")?).count(), 1);
/// # Ok::<(), feynkit_model::ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Operator {
    /// Unique operator name.
    pub name: String,
    /// The loop order `l` of the operator's coefficient.
    pub loop_order: u32,
    /// The part of the action the operator belongs to.
    pub role: VertexRole,
    /// Free-text description.
    pub description: Option<String>,
    /// The operator in the writer's notation (not parsed).
    pub definition: Option<String>,
}
