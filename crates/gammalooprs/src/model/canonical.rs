use feynkit_amplitude::{AxialReference, ColorRepresentation, SpinSum};
use feynkit_graph::DOD;
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fmt::{Display, Formatter},
    ops::{Deref, DerefMut},
    path::Path,
};

use color_eyre::Report;
use eyre::eyre;
use idenso::{dirac::AGS, representations::Bispinor};
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeIndex, Flow};
use rand::{Rng, SeedableRng, rngs::SmallRng};
use serde::{Deserialize, Serialize, de::DeserializeOwned};
use spenso::algebra::complex::Complex;
use spenso::structure::{
    Canonicalized, IndexLess, OrderedStructure, TensorDataLayout,
    abstract_index::AbstractIndex,
    representation::{Euclidean, LibraryRep, Minkowski, RepName},
    slot::{DummyAind, IsAbstractSlot, Slot},
};
use spenso::tensors::{
    data::{DataTensor, DenseTensor, SetTensorData, SparseTensor},
    parametric::ParamTensor,
};
use symbolica::domains::rational::Fraction;
use symbolica::prelude::*;

use crate::{
    momentum::Helicity,
    numerator::aind::Aind,
    settings::global::VectorPolarizationSumGauge,
    utils::{F, GS, W_, serde_utils::SmartSerde},
};

pub use feynkit_model::{
    Coupling, CouplingId, LorentzStructure, LorentzStructureId, Model, ModelFingerprint,
    ModelFormFactor, ModelFormFactorId, ModelFunction, ModelFunctionId, Order, OrderId, OrderKind,
    Parameter, ParameterId, ParameterNature, ParameterType, Particle, ParticleId, Propagator,
    PropagatorId, VertexRole, VertexRule, VertexRuleId,
};

/// Parameter-card representation used at GammaLoop's precision boundary.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct SerializableInputParamCard<T> {
    pub data: BTreeMap<String, (T, T)>,
}

impl<T> SerializableInputParamCard<T>
where
    T: From<f64> + Clone + Serialize + DeserializeOwned,
{
    pub(crate) fn from_file(file_path: impl AsRef<Path>) -> Result<Self, Report> {
        let data = SmartSerde::from_file(file_path, "model")?;
        Ok(Self { data })
    }

    pub fn from_str(source: String, format: &str) -> Result<Self, Report> {
        let data = SmartSerde::from_str(source, format, "model_parameters")?;
        Ok(Self { data })
    }

    pub fn from_input_param_card(card: &InputParamCard<T>) -> Self {
        Self {
            data: card
                .data
                .iter()
                .map(|(name, value)| {
                    (
                        name.namespaceless_string().to_owned(),
                        (value.re.clone(), value.im.clone()),
                    )
                })
                .collect(),
        }
    }

    pub fn to_file<P: AsRef<Path>>(&self, path: P, overwrite: bool) -> Result<(), Report> {
        SmartSerde::to_file(&self.data, path, overwrite)
    }
}

#[derive(Debug, Clone)]
pub struct InputParamCard<T>
where
    T: From<f64> + Clone + Serialize + DeserializeOwned,
{
    data: HashMap<UFOSymbol, Complex<T>>,
}

impl<T> Default for InputParamCard<T>
where
    T: From<f64> + Clone + Serialize + DeserializeOwned,
{
    fn default() -> Self {
        Self::new()
    }
}

impl<T> InputParamCard<T>
where
    T: From<f64> + Clone + Serialize + DeserializeOwned,
{
    pub fn new() -> Self {
        Self {
            data: HashMap::new(),
        }
    }

    pub fn insert(&mut self, symbol: UFOSymbol, value: Complex<T>) -> Option<Complex<T>> {
        self.data.insert(symbol, value)
    }

    pub fn get(&self, symbol: &UFOSymbol) -> Option<&Complex<T>> {
        self.data.get(symbol)
    }

    pub fn get_mut(&mut self, symbol: &UFOSymbol) -> Option<&mut Complex<T>> {
        self.data.get_mut(symbol)
    }

    pub fn remove(&mut self, symbol: &UFOSymbol) -> Option<Complex<T>> {
        self.data.remove(symbol)
    }

    pub fn iter(&self) -> impl Iterator<Item = (&UFOSymbol, &Complex<T>)> {
        self.data.iter()
    }

    pub fn to_serializable(&self) -> SerializableInputParamCard<T> {
        SerializableInputParamCard::from_input_param_card(self)
    }

    pub fn from_serializable(card: &SerializableInputParamCard<T>) -> Self {
        Self {
            data: card
                .data
                .iter()
                .map(|(name, (re, im))| {
                    (UFOSymbol::from(name), Complex::new(re.clone(), im.clone()))
                })
                .collect(),
        }
    }

    pub fn from_file(file_path: impl AsRef<Path>) -> Result<Self, Report> {
        Ok(Self::from_serializable(
            &SerializableInputParamCard::from_file(file_path)?,
        ))
    }

    pub fn from_str(source: String, format: &str) -> Result<Self, Report> {
        Ok(Self::from_serializable(
            &SerializableInputParamCard::from_str(source, format)?,
        ))
    }

    pub fn to_file<P: AsRef<Path>>(&self, path: P, overwrite: bool) -> Result<(), Report> {
        self.to_serializable().to_file(path, overwrite)
    }
}

impl<T> Deref for InputParamCard<T>
where
    T: From<f64> + Clone + Serialize + DeserializeOwned,
{
    type Target = HashMap<UFOSymbol, Complex<T>>;

    fn deref(&self) -> &Self::Target {
        &self.data
    }
}

impl<T> DerefMut for InputParamCard<T>
where
    T: From<f64> + Clone + Serialize + DeserializeOwned,
{
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.data
    }
}

impl From<feynkit_model::ParameterCard> for InputParamCard<F<f64>> {
    fn from(card: feynkit_model::ParameterCard) -> Self {
        Self {
            data: card
                .into_iter()
                .map(|(name, value)| {
                    (
                        UFOSymbol::from(name),
                        Complex::new(F(value.re), F(value.im)),
                    )
                })
                .collect(),
        }
    }
}

impl From<&InputParamCard<F<f64>>> for feynkit_model::ParameterCard {
    fn from(card: &InputParamCard<F<f64>>) -> Self {
        card.iter()
            .map(|(name, value)| {
                (
                    name.namespaceless_string().to_owned(),
                    feynkit_model::ComplexValue::new(value.re.0, value.im.0),
                )
            })
            .collect()
    }
}

/// A UFO symbol interned in Symbolica's `UFO` namespace.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct UFOSymbol(pub Symbol);

impl UFOSymbol {
    /// The namespace of model parameter and coupling symbols.
    pub const NAMESPACE: &'static str = "UFO";

    pub fn zero() -> Self {
        Self(symbol!("UFO::ZERO"))
    }

    pub fn is_zero(self) -> bool {
        self.0 == Self::zero().0
    }

    pub fn namespaceless_string(&self) -> &str {
        self.0.get_stripped_name()
    }
}

impl Display for UFOSymbol {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> std::fmt::Result {
        Display::fmt(&self.0, formatter)
    }
}

impl From<UFOSymbol> for Atom {
    fn from(value: UFOSymbol) -> Self {
        Atom::var(value.0)
    }
}

impl<T: AsRef<str>> From<T> for UFOSymbol {
    fn from(name: T) -> Self {
        if name.as_ref() == "ZERO" {
            Self::zero()
        } else {
            let qualified_name = format!("UFO::{}", name.as_ref());
            if symbolica::get_symbol!(&qualified_name).is_none() {
                // Use the canonical printer so later model labels can still
                // update it, including symbols restored before model loading.
                Model::register_parameter_symbol(name.as_ref(), Some(name.as_ref()), None)
                    .expect("valid UFO symbol name");
            }
            Self(symbol!(&qualified_name))
        }
    }
}

/// GammaLoop operations over the canonical FeynKit model.
pub trait ModelGammaLoopExt {
    fn apply_param_card(&mut self, card: &InputParamCard<F<f64>>) -> Result<(), Report>;
    fn recompute_dependents(&mut self) -> Result<(), Report>;
    fn simplify(&mut self, card: &mut InputParamCard<F<f64>>) -> Result<(), Report>;
    fn default_param_card(&self) -> InputParamCard<F<f64>>;
    fn get_particle(&self, name: impl AsRef<str>) -> ParticleId;
    fn try_get_particle(&self, name: impl AsRef<str>) -> Result<ParticleId, Report>;
    fn get_particle_from_pdg(&self, pdg: isize) -> ParticleId;
    fn try_get_particle_from_pdg(&self, pdg: isize) -> Result<ParticleId, Report>;
    fn get_propagator(&self, name: impl AsRef<str>) -> PropagatorId;
    fn get_parameter_opt(&self, name: impl AsRef<str>) -> Option<&Parameter>;
    fn get_parameter(&self, name: impl AsRef<str>) -> &Parameter;
    fn get_coupling(&self, name: impl AsRef<str>) -> &Coupling;
    fn vertex_rules_for_particles(&self, particles: &[ParticleId]) -> Vec<VertexRuleId>;
    fn unresolved_particles(&self) -> HashMap<String, BTreeSet<ParticleId>>;
    fn contains_symbol(&self, symbol: &UFOSymbol) -> bool;
    fn get_symbol_value(&self, symbol: UFOSymbol) -> Option<Complex<F<f64>>>;
    fn generate_params(&self) -> Vec<Atom>;
    fn apply_parameter_replacement_rules(&self, atom: &Atom) -> Atom;
    fn get_description(
        &self,
        show_particles: bool,
        show_parameters: bool,
        show_vertices: bool,
        show_couplings: bool,
    ) -> String;
    fn generate_edge_style_template(
        &self,
        template_path: impl AsRef<std::path::Path>,
    ) -> Result<(), std::io::Error>;
    fn is_empty(&self) -> bool;
}

impl ModelGammaLoopExt for Model {
    fn apply_param_card(&mut self, card: &InputParamCard<F<f64>>) -> Result<(), Report> {
        self.apply_parameter_card(&card.into())?;
        self.recompute_dependents()
    }

    fn recompute_dependents(&mut self) -> Result<(), Report> {
        let replacements = self
            .couplings()
            .iter()
            .map(|coupling| {
                let symbol = UFOSymbol::from(&coupling.name).0;
                Replacement::new(Atom::var(symbol).to_pattern(), function!(symbol))
            })
            .chain(self.parameters().iter().map(|parameter| {
                let symbol = UFOSymbol::from(&parameter.name).0;
                Replacement::new(Atom::var(symbol).to_pattern(), function!(symbol))
            }))
            .collect_vec();
        let mut function_map = FunctionMap::new();
        let mut expressions = Vec::new();
        for coupling in self.numeric_couplings() {
            let symbol = UFOSymbol::from(&coupling.name).0;
            expressions.push(function!(symbol));
            function_map
                .add_function::<Symbol, Symbol>(
                    symbol,
                    Vec::new(),
                    coupling.expression.replace_multiple(&replacements),
                )
                .map_err(|error| eyre!("{error}"))?;
        }

        let mut parameters = Vec::new();
        let mut parameter_values = Vec::new();
        let mut dependent_parameters = Vec::new();
        for (index, parameter) in self.parameters().iter().enumerate() {
            let symbol = UFOSymbol::from(&parameter.name).0;
            let key = function!(symbol);
            match parameter.nature {
                ParameterNature::External => {
                    parameters.push(key);
                    let value = parameter.value.ok_or_else(|| {
                        eyre!("External parameter '{}' has no value", parameter.name)
                    })?;
                    parameter_values.push(Complex::new(F(value.re), F(value.im)));
                }
                ParameterNature::Internal if parameter.name == "ZERO" => {}
                // Exact zeros are known values, not dependents to recompute.
                ParameterNature::Internal if parameter.is_zero() => {
                    function_map
                        .add_aliases([(key, Atom::Zero)])
                        .map_err(|error| eyre!("{error}"))?;
                }
                ParameterNature::Internal => {
                    if let Some(body) = &parameter.expression {
                        expressions.push(key.clone());
                        dependent_parameters.push(ParameterId::from_index(index));
                        function_map
                            .add_function::<Symbol, Symbol>(
                                symbol,
                                Vec::new(),
                                body.replace_multiple(&replacements),
                            )
                            .map_err(|error| eyre!("{error}"))?;
                    } else {
                        let value = parameter.value.ok_or_else(|| {
                            eyre!(
                                "Internal parameter '{}' has neither expression nor value",
                                parameter.name
                            )
                        })?;
                        let value = symbolica::domains::float::Complex::new(
                            Fraction::<IntegerRing>::try_from(value.re).unwrap(),
                            Fraction::<IntegerRing>::try_from(value.im).unwrap(),
                        );
                        function_map
                            .add_aliases([(key, Atom::num(value))])
                            .map_err(|error| eyre!("{error}"))?;
                    }
                }
            }
        }
        function_map
            .add_aliases([(
                Atom::var(Symbol::PI),
                Atom::num(symbolica::domains::float::Complex::new(
                    Rational::try_from(std::f64::consts::PI).unwrap(),
                    Rational::zero(),
                )),
            )])
            .map_err(|error| eyre!("{error}"))?;

        let evaluator = AtomView::to_eval_tree_multiple(&expressions, &function_map, &parameters)?
            .linearize(
                &OptimizationSettings::new()
                    .cpe_iterations(Some(1))
                    .verbose(false),
            );
        let mut evaluator =
            evaluator.map_coeff(&|value| Complex::new(F(value.re.to_f64()), F(value.im.to_f64())));
        let mut values = vec![Complex::new(F(0.0), F(0.0)); expressions.len()];
        evaluator.evaluate(&parameter_values, &mut values);
        let coupling_count = self.numeric_couplings().count();
        let evaluated = feynkit_model::EvaluatedValues {
            couplings: self
                .numeric_couplings()
                .zip(&values[..coupling_count])
                .map(|(coupling, value)| {
                    (
                        coupling.name.clone(),
                        feynkit_model::ComplexValue::new(value.re.0, value.im.0),
                    )
                })
                .collect(),
            internal_parameters: dependent_parameters
                .into_iter()
                .zip(&values[coupling_count..])
                .map(|(parameter, value)| {
                    (
                        self.parameter_by_id(parameter).unwrap().name.clone(),
                        feynkit_model::ComplexValue::new(value.re.0, value.im.0),
                    )
                })
                .collect(),
        };
        self.recompute_with(&mut |_| Ok::<_, std::convert::Infallible>(evaluated.clone()))
            .map_err(|error| eyre!(error))?;
        Ok(())
    }

    fn simplify(&mut self, card: &mut InputParamCard<F<f64>>) -> Result<(), Report> {
        self.apply_param_card(card)?;
        card.data
            .retain(|_, value| value.re != F(0.0) || value.im != F(0.0));

        self.simplify_zero_values()?;
        Ok(())
    }

    fn default_param_card(&self) -> InputParamCard<F<f64>> {
        self.default_parameter_card()
            .expect("validated models have complete external parameter cards")
            .into()
    }

    fn get_particle(&self, name: impl AsRef<str>) -> ParticleId {
        self.try_get_particle(name).unwrap()
    }

    fn try_get_particle(&self, name: impl AsRef<str>) -> Result<ParticleId, Report> {
        self.particle_id(name.as_ref()).map_err(Into::into)
    }

    fn get_particle_from_pdg(&self, pdg: isize) -> ParticleId {
        self.try_get_particle_from_pdg(pdg).unwrap()
    }

    fn try_get_particle_from_pdg(&self, pdg: isize) -> Result<ParticleId, Report> {
        let pdg = i64::try_from(pdg).map_err(|_| eyre!("PDG code {pdg} is out of range"))?;
        self.particle_id_by_pdg(pdg).map_err(Into::into)
    }

    fn get_propagator(&self, name: impl AsRef<str>) -> PropagatorId {
        self.propagator_id(name.as_ref()).unwrap()
    }

    fn get_parameter_opt(&self, name: impl AsRef<str>) -> Option<&Parameter> {
        self.parameter(name.as_ref()).ok()
    }

    fn get_parameter(&self, name: impl AsRef<str>) -> &Parameter {
        self.parameter(name.as_ref()).unwrap()
    }

    fn get_coupling(&self, name: impl AsRef<str>) -> &Coupling {
        self.coupling(name.as_ref()).unwrap()
    }

    fn vertex_rules_for_particles(&self, particles: &[ParticleId]) -> Vec<VertexRuleId> {
        let mut requested = particles.to_vec();
        requested.sort_unstable();

        self.vertex_rules()
            .iter()
            .filter(|rule| {
                let mut rule_particles = rule.particles.clone();
                rule_particles.sort_unstable();
                rule_particles == requested
            })
            .map(|rule| self.vertex_rule_id(&rule.name).unwrap())
            .collect()
    }

    fn unresolved_particles(&self) -> HashMap<String, BTreeSet<ParticleId>> {
        let mut unresolved = HashMap::<String, BTreeSet<ParticleId>>::new();
        for vertex_rule in self.vertex_rules() {
            // As in `feynkit_generator::unresolved_cut_content`.
            if vertex_rule.role != VertexRole::Tree {
                continue;
            }
            let massless = vertex_rule
                .particles
                .iter()
                .copied()
                .filter(|particle| particle.resolve(self).is_massless(self))
                .collect::<BTreeSet<_>>();
            for order in vertex_rule.coupling_orders(self).into_keys() {
                unresolved.entry(order).or_default().extend(&massless);
            }
        }
        unresolved
    }

    fn contains_symbol(&self, symbol: &UFOSymbol) -> bool {
        // A graph-local parameter shadows a model name from its own namespace.
        symbol.0.get_namespace() == UFOSymbol::NAMESPACE
            && (self.parameter(symbol.namespaceless_string()).is_ok()
                || self.coupling(symbol.namespaceless_string()).is_ok())
    }

    fn get_symbol_value(&self, symbol: UFOSymbol) -> Option<Complex<F<f64>>> {
        self.coupling(symbol.namespaceless_string())
            .ok()
            .and_then(|coupling| coupling.value)
            .or_else(|| {
                self.parameter(symbol.namespaceless_string())
                    .ok()
                    .and_then(|parameter| parameter.value)
            })
            .map(|value| Complex::new(F(value.re), F(value.im)))
    }

    fn generate_params(&self) -> Vec<Atom> {
        self.couplings()
            .iter()
            .filter(|coupling| coupling.value.is_some())
            .map(|coupling| Atom::from(UFOSymbol::from(&coupling.name)))
            .chain(
                self.parameters()
                    .iter()
                    .filter(|parameter| parameter.value.is_some())
                    .map(|parameter| Atom::from(UFOSymbol::from(&parameter.name))),
            )
            .collect()
    }

    fn apply_parameter_replacement_rules(&self, atom: &Atom) -> Atom {
        let replacements = self
            .parameters()
            .iter()
            .filter_map(|parameter| {
                parameter.expression.as_ref().map(|expression| {
                    Replacement::new(
                        Atom::from(UFOSymbol::from(&parameter.name)).to_pattern(),
                        expression.clone(),
                    )
                })
            })
            .collect::<Vec<_>>();
        atom.replace_multiple(&replacements)
    }

    fn get_description(
        &self,
        show_particles: bool,
        show_parameters: bool,
        show_vertices: bool,
        show_couplings: bool,
    ) -> String {
        use std::fmt::Write as _;

        let restriction = self.restriction().unwrap_or("None");
        let orders = if self.orders().is_empty() {
            "None".to_owned()
        } else {
            self.orders()
                .iter()
                .map(|order| {
                    let kind = match order.kind {
                        OrderKind::Coupling => String::new(),
                        kind => format!(", kind: {kind}"),
                    };
                    format!(
                        "{} (expansion order: {}, hierarchy: {}{kind})",
                        order.name, order.expansion_order, order.hierarchy
                    )
                })
                .join(", ")
        };
        let regularization = self.regularization().map_or_else(String::new, |stated| {
            let scheme = stated.scheme.map_or("not stated", |scheme| scheme.as_str());
            let epsilon = &stated.epsilon;
            format!("\nRegularization                : regulator {epsilon}, scheme {scheme}")
        });
        let mut output = format!(
            "\nModel name                    : {}\nRestriction                   : {}\nCoupling orders               : {}{regularization}\n\n{} particles",
            self.name(),
            restriction,
            orders,
            self.particles().len()
        );

        if show_particles {
            for particle in self.particles() {
                let mass = self
                    .parameter_by_id(particle.mass)
                    .expect("validated particle mass references resolve");
                let width = self
                    .parameter_by_id(particle.width)
                    .expect("validated particle width references resolve");
                let mass_value = mass
                    .value
                    .map_or_else(|| "None".to_owned(), |value| format!("{:.6}", value.re));
                let width_value = width
                    .value
                    .map_or_else(|| "None".to_owned(), |value| format!("{:.6}", value.re));
                let _ = write!(
                    output,
                    "\n  {:<16} PDG {:+8}  mass {}={}  width {}={}",
                    particle.name,
                    particle.pdg_code,
                    mass.name,
                    mass_value,
                    width.name,
                    width_value
                );
            }
        } else {
            output.push_str(" [hidden]");
        }

        let _ = write!(output, "\n\n{} parameters", self.parameters().len());
        if show_parameters {
            let mut parameters = self.parameters().iter().collect_vec();
            parameters.sort_by_key(|parameter| {
                (
                    !matches!(parameter.nature, ParameterNature::External),
                    parameter.name.as_str(),
                )
            });
            for parameter in parameters {
                let value = parameter.value.map_or_else(String::new, |value| {
                    if value.im == 0.0 {
                        format!("{:.6}", value.re)
                    } else {
                        format!("{:.6}{:+.6}i", value.re, value.im)
                    }
                });
                let expression = parameter
                    .expression
                    .as_ref()
                    .map(ToString::to_string)
                    .unwrap_or_default();
                let _ = write!(
                    output,
                    "\n  {:<20} {:?} {:?}  {}{}{}",
                    parameter.name,
                    parameter.nature,
                    parameter.parameter_type,
                    value,
                    if !value.is_empty() && !expression.is_empty() {
                        " = "
                    } else {
                        ""
                    },
                    expression
                );
            }
        } else {
            output.push_str(" [hidden]");
        }

        let _ = write!(output, "\n\n{} vertices", self.vertex_rules().len());
        if show_vertices {
            for rule in self.vertex_rules() {
                let particles = rule
                    .particles
                    .iter()
                    .map(|particle| {
                        self.particle_by_id(*particle)
                            .expect("validated vertex particle references resolve")
                            .name
                            .as_str()
                    })
                    .join(", ");
                let _ = write!(output, "\n  {:<20} {}", rule.name, particles);
                if rule.role != VertexRole::Tree {
                    let _ = write!(
                        output,
                        "  role: {}, loop order: {}",
                        rule.role, rule.loop_order
                    );
                }
            }
        } else {
            output.push_str(" [hidden]");
        }

        let _ = write!(output, "\n\n{} couplings", self.couplings().len());
        if show_couplings {
            for coupling in self.couplings() {
                let orders = coupling
                    .orders
                    .iter()
                    .map(|(name, power)| format!("{name}={power}"))
                    .join(" ");
                let _ = write!(
                    output,
                    "\n  {:<20} {:<16} {}",
                    coupling.name, coupling.expression, orders
                );
            }
        } else {
            output.push_str(" [hidden]");
        }
        output.push('\n');
        output
    }

    fn generate_edge_style_template(
        &self,
        template_path: impl AsRef<std::path::Path>,
    ) -> Result<(), std::io::Error> {
        use std::fs;

        if let Some(parent) = template_path.as_ref().parent() {
            fs::create_dir_all(parent)?;
        }

        let mut content = String::from(
            r#"#import "physics-edge-style.typ": palette, massive, massless, dashed, dotted, stroke-style, source-stroke, sink-stroke, fermion-flow, wave, coil, zigzag, default-edge, default-map, style as physics-style

// Auto-generated particle styles from the canonical model. The reusable
// drawing callbacks live in physics-edge-style.typ.
#let generated-map = (
"#,
        );
        for particle in self.particles() {
            content.push_str(&format!(
                "  \"{}\": {},\n",
                particle.name,
                particle.generate_edge_typst_dict(self)
            ));
        }
        content.push_str(
            r#")

#let map = generated-map

// Merge model-specific particles with neutral aliases and caller overrides.
#let style(map: (:), typst-fields: "plain", ..options) = physics-style(
  map: default-map + generated-map + map,
  typst-fields: typst-fields,
  ..options.named(),
)

#let source-style(edge, typst-fields: "plain", ..options) = {
  let callbacks = style(typst-fields: typst-fields, ..options.named())
  (callbacks.source-style)(edge)
}

#let sink-style(edge, typst-fields: "plain", ..options) = {
  let callbacks = style(typst-fields: typst-fields, ..options.named())
  (callbacks.sink-style)(edge)
}

#let edge-label(edge, typst-fields: "plain", ..options) = {
  let callbacks = style(typst-fields: typst-fields, ..options.named())
  (callbacks.edge-label)(edge)
}

#let half-edge-label(half-edge, typst-fields: "plain", ..options) = {
  let callbacks = style(typst-fields: typst-fields, ..options.named())
  (callbacks.half-edge-label)(half-edge)
}

#let half-edge-label-style(half-edge, typst-fields: "plain", ..options) = {
  let callbacks = style(typst-fields: typst-fields, ..options.named())
  (callbacks.half-edge-label-style)(half-edge)
}
"#,
        );
        fs::write(template_path, content)
    }

    fn is_empty(&self) -> bool {
        self.name() == "ModelNotLoaded" || self.particles().is_empty()
    }
}

/// GammaLoop runtime operations on a stable particle reference.
pub trait ParticleIdGammaLoopExt {
    fn resolve(self, model: &Model) -> &Particle;
    fn antiparticle(self, model: &Model) -> ParticleId;
    fn is_self_antiparticle(&self, model: &Model) -> bool;
    fn is_massless(&self, model: &Model) -> bool;
}

impl ParticleIdGammaLoopExt for ParticleId {
    fn resolve(self, model: &Model) -> &Particle {
        model
            .particle_by_id(self)
            .expect("particle IDs stored with a model must resolve in that model")
    }

    fn antiparticle(self, model: &Model) -> ParticleId {
        self.resolve(model).antiparticle
    }

    fn is_self_antiparticle(&self, model: &Model) -> bool {
        model.particle_is_self_conjugate(*self)
    }

    fn is_massless(&self, model: &Model) -> bool {
        model.particle_is_massless(*self)
    }
}

/// GammaLoop runtime operations on a stable vertex-rule reference.
pub trait VertexRuleIdGammaLoopExt {
    fn resolve(self, model: &Model) -> &VertexRule;
}

impl VertexRuleIdGammaLoopExt for VertexRuleId {
    fn resolve(self, model: &Model) -> &VertexRule {
        model
            .vertex_rule_by_id(self)
            .expect("vertex-rule IDs stored with a model must resolve in that model")
    }
}

/// GammaLoop runtime operations on a stable propagator reference.
pub trait PropagatorIdGammaLoopExt {
    fn resolve(self, model: &Model) -> &Propagator;
}

impl PropagatorIdGammaLoopExt for PropagatorId {
    fn resolve(self, model: &Model) -> &Propagator {
        model
            .propagator_by_id(self)
            .expect("propagator IDs stored with a model must resolve in that model")
    }
}

/// Symbolica and tensor operations derived from a canonical particle record.
pub trait ParticleGammaLoopExt {
    fn resolved_mass_value(&self, model: &Model) -> Result<Complex<F<f64>>, Report>;
    fn has_zero_resolved_mass(&self, model: &Model) -> Result<bool, Report>;
    fn random_helicity(&self, seed: u64) -> Helicity;
    fn spin_reps(&self) -> IndexLess<LibraryRep, Aind>;
    fn color_reps(&self, flow: Flow) -> IndexLess;
    /// The completeness relation replacing the paired wavefunctions of the external `edge`,
    /// whose effective `mass`, such as a DOT `mass` override, replaces the particle's model
    /// mass: it selects the massless or massive relation, the averaged state count and
    /// whether a light-like axial gauge applies.
    fn polarization_sum(
        &self,
        model: &Model,
        mass: Atom,
        edge: EdgeIndex,
        average: bool,
        gauge: VectorPolarizationSumGauge,
    ) -> Result<Option<Replacement>, Report>;
}

impl ParticleGammaLoopExt for Particle {
    fn resolved_mass_value(&self, model: &Model) -> Result<Complex<F<f64>>, Report> {
        model
            .parameter_by_id(self.mass)
            .ok()
            .and_then(|parameter| parameter.value)
            .map(|mass| Complex::new(F(mass.re), F(mass.im)))
            .ok_or_else(|| {
                eyre!(
                    "Particle '{}' (PDG {}) requires a resolved value for mass parameter '{}' in model '{}'.",
                    self.name,
                    self.pdg_code,
                    model.parameter_by_id(self.mass).unwrap().name,
                    model.name()
                )
            })
    }

    fn has_zero_resolved_mass(&self, model: &Model) -> Result<bool, Report> {
        let mass = self.resolved_mass_value(model)?;
        Ok(mass.re == F(0.0) && mass.im == F(0.0))
    }

    fn random_helicity(&self, seed: u64) -> Helicity {
        let mut rng = SmallRng::seed_from_u64(seed);
        if self.is_spinor() {
            if rng.random_bool(0.5) {
                Helicity::PLUS
            } else {
                Helicity::MINUS
            }
        } else if self.is_vector() {
            Helicity::try_from(rng.random_range(1..=1)).unwrap()
        } else {
            Helicity::ZERO
        }
    }

    fn spin_reps(&self) -> IndexLess<LibraryRep, Aind> {
        Canonicalized::<IndexLess<LibraryRep, Aind>>::from_iter(match self.spin {
            -1..=1 => vec![],
            spin if spin > 0 && spin % 2 == 0 => {
                vec![Bispinor {}.new_rep(4).cast(); spin.div_euclid(2) as usize]
            }
            spin if spin > 0 => {
                vec![Minkowski {}.new_rep(4).cast(); spin.div_euclid(2) as usize]
            }
            _ => vec![],
        })
        .into_canonical()
    }

    fn color_reps(&self, flow: Flow) -> IndexLess {
        let reps = ColorRepresentation::from_ufo(self.color).map(|representation| {
            match flow {
                Flow::Source => representation,
                Flow::Sink => representation.dual(),
            }
            .representation()
        });
        Canonicalized::<IndexLess>::from_iter(reps).into_canonical()
    }

    fn polarization_sum(
        &self,
        model: &Model,
        mass: Atom,
        edge: EdgeIndex,
        average: bool,
        gauge: VectorPolarizationSumGauge,
    ) -> Result<Option<Replacement>, Report> {
        let sum = SpinSum::new(self, model)?
            .with_mass(mass)?
            .averaged(average)
            .covariant(gauge == VectorPolarizationSumGauge::Feynman);

        Ok(match self.spin {
            1 => None,
            2 => {
                let mu: Slot<Minkowski, AbstractIndex> =
                    Minkowski {}.new_rep(4).slot(AbstractIndex::new_dummy());
                let slash = GS.emr_mom(edge, mu.to_atom())
                    * function!(AGS.gamma, W_.a_, W_.b_, mu.to_atom());
                let rhs = sum.fermion(slash, &W_.a_.into(), &W_.b_.into())?;
                sum.replacement(edge.0, [W_.a_.into(), W_.b_.into()], rhs)
            }
            3 => {
                let reference = match gauge {
                    VectorPolarizationSumGauge::Feynman => None,
                    VectorPolarizationSumGauge::LightLikeAxial if !sum.is_massless() => None,
                    VectorPolarizationSumGauge::LightLikeAxial => {
                        let temporal_component = GS.emr_mom(edge, GS.cind(0));
                        let n_a = temporal_component.clone() * GS.energy_delta(W_.a_)
                            - GS.emr_vec(edge, W_.a_);
                        let n_b = temporal_component.clone() * GS.energy_delta(W_.b_)
                            - GS.emr_vec(edge, W_.b_);
                        // Q3 already carries its Minkowski representation:
                        // Q3·Q3 = -|q|², so q·n = q0² - Q3·Q3.
                        let minkowski = Minkowski {}.new_rep(4).to_symbolic([]);
                        let q_dot_n = temporal_component.pow(2)
                            - function!(
                                spenso::network::tags::SPENSO_TAG.dot,
                                GS.emr_vec(edge, &minkowski),
                                GS.emr_vec(edge, &minkowski)
                            );
                        Some(AxialReference {
                            left: n_a,
                            right: n_b,
                            momentum_dot_reference: q_dot_n,
                            norm_squared: Atom::Zero,
                        })
                    }
                };
                let rhs = sum.vector(
                    [&GS.emr_mom(edge, W_.a_), &GS.emr_mom(edge, W_.b_)],
                    &W_.a_.into(),
                    &W_.b_.into(),
                    reference.as_ref(),
                )?;
                sum.replacement(edge.0, [W_.a_.into(), W_.b_.into()], rhs)
            }
            spin => {
                return Err(eyre!(
                    "Polarization sum replacement for particle '{}' (PDG {}, spin {}) is not implemented yet.",
                    self.name,
                    self.pdg_code,
                    spin
                ));
            }
        })
    }
}

/// Parsed tensor data derived from a canonical UFO vertex rule.
pub trait VertexRuleGammaLoopExt {
    /// The colour structures (index `i`), the couplings (`i` and `j`) and the Lorentz structures
    /// (`j`) of this rule. Their contraction is the vertex: the couplings contain
    /// [`VertexRule::coupling_sign`].
    ///
    /// # Panics
    ///
    /// `model` must be the model of this rule. Panics if it has no Lorentz structure, no coupling
    /// or, for a rule that states an order, no particle with a number of this rule. Another model is
    /// not noticed otherwise.
    fn tensors(
        &self,
        model: &Model,
        i: Aind,
        j: Aind,
    ) -> [ParamTensor<OrderedStructure<Euclidean, Aind>>; 3];
    fn degree_of_divergence(&self, model: &Model) -> i32;
}

impl VertexRuleGammaLoopExt for VertexRule {
    fn tensors(
        &self,
        model: &Model,
        i: Aind,
        j: Aind,
    ) -> [ParamTensor<OrderedStructure<Euclidean, Aind>>; 3] {
        let spin_structure = self
            .lorentz_structures
            .iter()
            .map(|id| {
                model
                    .lorentz_structure_by_id(*id)
                    .unwrap()
                    .structure
                    .clone()
            })
            .collect_vec();
        let color_structure = self.color_structures.clone();

        let color_slot = Euclidean {}.new_slot(color_structure.len(), i);
        let spin_slot = Euclidean {}.new_slot(spin_structure.len(), j);
        let color_structure = ParamTensor::composite(DataTensor::Dense(
            DenseTensor::from_storage_data(
                color_structure,
                Canonicalized::from_iter([color_slot]).into_canonical(),
            )
            .unwrap(),
        ));
        let spin_structure = ParamTensor::composite(DataTensor::Dense(
            DenseTensor::from_storage_data(
                spin_structure,
                Canonicalized::from_iter([spin_slot]).into_canonical(),
            )
            .unwrap(),
        ));
        let coupling_structure = Canonicalized::from_iter([color_slot, spin_slot]);
        let coupling_layout = TensorDataLayout::from_canonicalized(&coupling_structure)
            .expect("vertex coupling dimensions are concrete");
        let mut couplings = ParamTensor::composite(DataTensor::Sparse(SparseTensor::empty(
            coupling_structure.into_canonical(),
            Atom::Zero,
        )));
        let sign = self
            .coupling_sign(model)
            .expect("a vertex rule is used with the model it belongs to");
        for (color, row) in self.couplings.iter().enumerate() {
            for (spin, coupling) in row.iter().enumerate() {
                if let Some(coupling) = coupling {
                    couplings
                        .set(
                            &coupling_layout
                                .logical_expanded_to_storage_expanded(&[color, spin])
                                .expect("vertex coupling coordinates match their dimensions"),
                            Atom::from(UFOSymbol::from(
                                &model.coupling_by_id(*coupling).unwrap().name,
                            )) * sign,
                        )
                        .unwrap();
                }
            }
        }
        [color_structure, couplings, spin_structure]
    }

    fn degree_of_divergence(&self, model: &Model) -> i32 {
        self.lorentz_structures
            .iter()
            .map(|id| {
                model
                    .lorentz_structure_by_id(*id)
                    .unwrap()
                    .structure
                    .all_dod(GS.emr_mom)
                    .expect("model momentum power counting failed")
            })
            .max()
            .unwrap_or_default()
    }
}

/// Parsed expressions derived from a canonical UFO propagator.
pub trait PropagatorGammaLoopExt {
    fn numerator_atom(&self) -> Atom;
    fn denominator_atom(&self) -> Atom;
    fn degree_of_divergence(&self) -> i32;
}

impl PropagatorGammaLoopExt for Propagator {
    fn numerator_atom(&self) -> Atom {
        self.numerator.clone()
    }

    fn denominator_atom(&self) -> Atom {
        self.denominator.clone()
    }

    fn degree_of_divergence(&self) -> i32 {
        (self.numerator_atom() / self.denominator_atom())
            .all_dod(GS.emr_mom)
            .expect("model momentum power counting failed")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numerator::ufo::UFO;
    use feynkit_amplitude::ColorSum;
    use feynkit_generator::FeynmanDiagramRulesExt;
    use feynkit_graph::DotDiagram;
    use idenso::tensor::{ContractSettings, SymbolicTensor};
    use serde_json::{Value, json};
    use spenso::network::library::symbolic::ETS;
    use spenso::structure::TensorStructure;
    use spenso::tensors::data::HasTensorData;

    /// Graphs keep a coupling as a parameter with one value, so nothing expands a definition with
    /// barred or hatted momenta after a graph is checked for them. The model has no value for it.
    #[test]
    fn couplings_defined_through_momenta_have_no_value() {
        let json = include_str!("../../../feynkit-model/tests/fixtures/sm.json");
        let coupling = r#""expression": "1𝑖*UFO::{}::G","#;
        assert_eq!(json.matches(coupling).count(), 1);
        Model::from_json(json)
            .unwrap()
            .recompute_dependents()
            .unwrap();
        for dimension in ["4", "spenso::slice(gammalooprs::dim,0,4)"] {
            let momentum = format!("gammalooprs::Q(0,spenso::mink({dimension}))");
            let split = json.replace(
                coupling,
                &format!(r#""expression": "spenso::dot({momentum},{momentum})","#),
            );
            let mut model = Model::from_json(&split).unwrap();
            assert!(model.recompute_dependents().is_err(), "{dimension}");
        }
    }

    #[test]
    fn the_description_marks_counterterms_only() {
        let version_1 = Model::phi4();
        let mut definition: Value = serde_json::from_str(&version_1.to_json().unwrap()).unwrap();
        definition["schema_version"] = json!(2);
        let describe = |model: &Model| model.get_description(false, false, true, false);
        let version_2 = Model::from_json(&definition.to_string()).unwrap();
        assert_eq!(describe(&version_2), describe(&version_1));

        let order = json!({
            "name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"
        });
        definition["orders"].as_array_mut().unwrap().push(order);
        definition["couplings"][0]["orders"] = json!([["SCALAR", 2], ["CT", 1]]);
        definition["vertex_rules"][0]["role"] = json!("ct_finite");
        definition["vertex_rules"][0]["loop_order"] = json!(1);
        definition["regularization"] = json!({"scheme": "BMHV", "epsilon": "eps"});
        let model = Model::from_json(&definition.to_string()).unwrap();
        let text = describe(&model);
        for part in [
            "\nRegularization                : regulator eps, scheme BMHV\n",
            "CT (expansion order: 99, hierarchy: 1, kind: loop_counterterm)",
            "phi, phi, phi, phi  role: ct_finite, loop order: 1",
        ] {
            assert!(text.contains(part), "{text}");
        }
        assert_eq!(text.matches("kind").count(), 1, "{text}");
        // A counterterm makes no particle unresolved, as in the generator.
        assert!(version_2.unresolved_particles().contains_key("SCALAR"));
        assert!(model.unresolved_particles().is_empty());
    }

    #[test]
    fn runtime_color_ports_match_shared_completeness_for_both_flows() {
        let model = Model::from_json(include_str!(
            "../../../feynkit-model/tests/fixtures/sm.json"
        ))
        .unwrap();
        let mut particle = model
            .particle_by_id(model.particle_id_by_pdg(5).unwrap())
            .unwrap()
            .clone();
        let left = parse!("color_left");
        let right = parse!("color_right");
        for color in [1, 3, -3, 6, -6, 8] {
            particle.color = color;
            let source = particle.color_reps(Flow::Source);
            let sink = particle.color_reps(Flow::Sink);
            let source_reps = source.external_reps_iter().collect::<Vec<_>>();
            let sink_reps = sink.external_reps_iter().collect::<Vec<_>>();
            assert_eq!(source_reps.len(), sink_reps.len());
            let completeness = source_reps.into_iter().zip(sink_reps).fold(
                Atom::one(),
                |product, (source, sink)| {
                    product
                        * ETS.metric(
                            source.to_symbolic([left.clone()]),
                            sink.to_symbolic([right.clone()]),
                        )
                },
            );
            assert_eq!(
                completeness,
                ColorSum::new(&particle)
                    .unwrap()
                    .expression([left.clone(), right.clone()]),
                "runtime ports for UFO color {color}"
            );
            let contracted = SymbolicTensor::infer(
                completeness
                    .replace(right.to_pattern())
                    .with(left.to_pattern()),
            )
            .unwrap()
            .contract(ContractSettings {
                rank_one: false,
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap();
            assert_eq!(
                contracted.expression(),
                &Atom::num(color.unsigned_abs()),
                "completeness trace for UFO color {color}"
            );
        }
    }

    #[test]
    fn vertex_tensors_contain_the_sign_of_the_generated_vertex() {
        let sm = Model::standard_model();
        let version_1 = sm.qed_sector([sm.particle_id("e-").unwrap()]).unwrap();
        // The rule e+ e- a in version 2, with the coupling of version 1 or the opposite one.
        let version_2 = |order: [usize; 2], opposite: bool| {
            let mut definition = serde_json::to_value(&version_1).unwrap();
            definition["schema_version"] = json!(2);
            definition["vertex_rules"][0]["grassmann_order"] = json!(order);
            if opposite {
                let coupling = &mut definition["couplings"][0];
                let negative = format!("-({})", coupling["expression"].as_str().unwrap());
                coupling["expression"] = json!(negative);
                coupling["value"] = json!(null);
            }
            Model::from_json(&definition.to_string()).unwrap()
        };
        let dot = r#"digraph emission {
            ext [style=invis];
            ext -> v [particle="e-"];
            v -> ext [particle="e-"];
            v -> ext [particle="a"];
        }"#;
        // The model and the generator write the one gamma matrix with their own indices. This is
        // the factor beside it.
        let factor = |vertex: &Atom, gamma: Symbol| {
            vertex.replace(function!(gamma, W_.x___)).with(Atom::one())
        };
        let mut factors = Vec::new();
        for model in [
            version_1.clone(),
            version_2([0, 1], false),
            version_2([1, 0], true),
            version_2([1, 0], false),
        ] {
            let [rule] = model.vertex_rules() else {
                panic!("one rule: e+ e- a")
            };
            // The rule has one term, so each tensor has one entry.
            let [color, coupling, spin] =
                rule.tensors(&model, Aind::Dummy(1), Aind::Dummy(2))
                    .map(|tensor| {
                        let [entry]: [Atom; 1] = tensor.data().try_into().unwrap();
                        entry
                    });
            // The sign is in the coupling, and only there.
            assert_eq!([&color, &factor(&spin, UFO.gamma)], [&Atom::one(); 2]);
            let diagram = DotDiagram::from_dot(model.clone(), dot)
                .unwrap()
                .apply_feynman_rules()
                .unwrap();
            let (_, vertex) = diagram.vertices().next().unwrap();
            let generated = factor(vertex.numerator.expression(), AGS.gamma);
            assert_eq!(coupling, generated, "{:?}", rule.grassmann_order);
            factors.push(model.expand_couplings(&coupling));
        }
        // Both ways to write the interaction, and the opposite interaction.
        let [read, same, turned, opposite] = factors.try_into().unwrap();
        assert_eq!([&same, &turned], [&read; 2]);
        assert_eq!(opposite, -read);
    }
}
