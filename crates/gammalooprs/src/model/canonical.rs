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
    ModelFormFactor, ModelFormFactorId, ModelFunction, ModelFunctionId, Order, OrderId, Parameter,
    ParameterId, ParameterNature, ParameterType, Particle, ParticleId, Propagator, PropagatorId,
    VertexRule, VertexRuleId,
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

/// The entries of a model whose bare name in an expression that GammaLoop evaluates is a built-in
/// symbol, such as `gamma` or `pi`, with the value of this symbol if it is a number.
fn built_in_names(model: &Model) -> Vec<(&'static str, &str, Option<f64>)> {
    let parameters = (model.parameters().iter()).map(|it| ("parameter", it.name.as_str()));
    let couplings = (model.couplings().iter()).map(|it| ("coupling", it.name.as_str()));
    let form_factors =
        (model.form_factors().iter()).map(|it| ("form factor", Model::bare_name(&it.name)));
    let mut entries = (parameters.chain(couplings).chain(form_factors))
        .filter(|(_, name)| State::is_builtin(name))
        .peekable();
    // Few models have one, and this runs whenever a parameter changes.
    if entries.peek().is_none() {
        return Vec::new();
    }
    let internal = |it: &&Parameter| it.nature == ParameterNature::Internal;
    let parameters = model.parameters().iter().filter(internal);
    let used = (parameters.filter_map(|it| it.expression.as_ref()))
        .chain(model.couplings().iter().map(|it| &it.expression))
        .chain(model.lorentz_structures().iter().map(|it| &it.structure))
        .chain((model.vertex_rules().iter()).flat_map(|it| &it.color_structures))
        .chain(model.propagators().iter().map(|it| &it.numerator))
        .flat_map(|expression| expression.get_all_symbols(false))
        .collect::<BTreeSet<_>>();
    entries
        .filter_map(|(kind, name)| {
            let qualified_name = format!("symbolica::{name}");
            let symbol = symbolica::get_symbol!(&qualified_name).filter(|it| used.contains(it))?;
            let info = symbol.get_evaluation_info();
            let number = info.and_then(|it| it.evaluate_constant(&[], 53).ok());
            Some((kind, name, number.map(|it| it.re.to_f64())))
        })
        .collect()
}

impl ModelGammaLoopExt for Model {
    fn apply_param_card(&mut self, card: &InputParamCard<F<f64>>) -> Result<(), Report> {
        self.apply_parameter_card(&card.into())?;
        self.recompute_dependents()
    }

    fn recompute_dependents(&mut self) -> Result<(), Report> {
        // `UFO.complexconjugate` replaces every call with one argument when it is created.
        if let Some(function) = self.functions().iter().find(|function| {
            Model::bare_name(&function.name) == "complexconjugate" && function.expression.is_some()
        }) {
            return Err(eyre!(
                "GammaLoop reads a call of the function '{}' of model '{}' with one argument as the \
                 conjugate of UFO, without its expression: rename it",
                function.name,
                self.name()
            ));
        }
        let built_in = built_in_names(self);
        let misread = |kind: &str, name: &str, is: &str| {
            eyre!(
                "'{name}' in an expression of model '{}' is {is}, and not the {kind} of this name: \
                 rename the entry",
                self.name()
            )
        };
        if let Some((kind, name, _)) = built_in.iter().find(|it| it.2.is_none()) {
            return Err(misread(kind, name, "a built-in symbol"));
        }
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
        for coupling in self.couplings() {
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
        let coupling_count = self.couplings().len();
        let evaluated = feynkit_model::EvaluatedValues {
            couplings: self
                .couplings()
                .iter()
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
        for (kind, name, number) in built_in {
            let value = match kind {
                "parameter" => (evaluated.internal_parameters.get(name).copied())
                    .or_else(|| self.parameter(name).ok()?.value),
                "coupling" => evaluated.couplings.get(name).copied(),
                _ => None,
            };
            let number = number.expect("the other built-in symbols are refused above");
            let is_same = value.is_some_and(|it| (it.re - number).hypot(it.im) <= 1e-6 * number);
            if !is_same {
                let error = misread(kind, name, &format!("the number {number}"));
                let note = match kind {
                    "form factor" => "",
                    _ => " (a relative difference of 1e-6 is accepted)",
                };
                return Err(eyre!("{error}{note}"));
            }
        }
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
                    format!(
                        "{} (expansion order: {}, hierarchy: {})",
                        order.name, order.expansion_order, order.hierarchy
                    )
                })
                .join(", ")
        };
        let mut output = format!(
            "\nModel name                    : {}\nRestriction                   : {}\nCoupling orders               : {}\n\n{} particles",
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
                            )),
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
    use feynkit_amplitude::ColorSum;
    use idenso::tensor::{ContractSettings, SymbolicTensor};
    use serde_json::{Value, json};
    use spenso::{network::library::symbolic::ETS, structure::TensorStructure};
    use std::f64::consts::{E, PI};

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

    /// Every call of `complexconjugate` with one argument becomes the conjugate, whatever the
    /// function of the model is.
    #[test]
    fn a_function_of_the_model_is_not_the_conjugate() {
        let json = include_str!("../../../feynkit-model/tests/fixtures/sm.json");
        for (name, expression, accepted) in [
            ("complexconjugate", None, true),
            ("UFO::complexconjugate", None, true),
            ("complexconjugate", Some("z+1"), false),
            ("UFO::complexconjugate", Some("z+1"), false),
        ] {
            let mut file: serde_json::Value = serde_json::from_str(json).unwrap();
            file["functions"] = serde_json::json!([
                {"name": name, "arguments": ["z"], "expression": expression}
            ]);
            let mut model = Model::from_json(&file.to_string()).unwrap();
            match model.recompute_dependents() {
                Ok(()) => assert!(accepted, "{name}"),
                Err(error) => {
                    assert!(!accepted, "{name}: {error}");
                    let error = error.to_string();
                    assert!(
                        error.contains(&format!("'{name}' of model 'sm' with one argument"))
                            && error.contains("rename it"),
                        "{error}"
                    );
                }
            }
        }
    }

    /// The phi^4 model with an external parameter `g` of value 2, an entry `name` in `list`, and the
    /// coupling `expression`. The entry has an expression or a value.
    fn with_entry(list: &str, name: &str, value: Value, expression: &str) -> Model {
        let mut file = serde_json::from_str::<Value>(&Model::phi4().to_json().unwrap()).unwrap();
        let parameter = |name: &str, value: &Value| {
            let (nature, key) = match value {
                Value::String(_) => ("internal", "expression"),
                _ => ("external", "value"),
            };
            let mut parameter = json!({
                "name": name, "lhablock": null, "lhacode": null, "nature": nature,
                "parameter_type": "complex", "value": null, "expression": null
            });
            parameter[key] = value.clone();
            parameter
        };
        let entry = match list {
            "parameters" => parameter(name, &value),
            "couplings" => {
                let mut coupling = file["couplings"][0].clone();
                coupling["name"] = json!(name);
                coupling["expression"] = value;
                coupling
            }
            _ => json!({"name": name, "type": "real", "value": value}),
        };
        file["couplings"][0]["expression"] = json!(expression);
        file["couplings"][0]["value"] = Value::Null;
        let g = parameter("g", &json!([2.0, 0.0]));
        file["parameters"].as_array_mut().unwrap().push(g);
        file[list].as_array_mut().unwrap().push(entry);
        Model::from_json(&file.to_string()).unwrap()
    }

    fn first_coupling(mut model: Model) -> Result<(f64, f64), String> {
        (model.recompute_dependents()).map_err(|error| error.to_string())?;
        let value = model.couplings()[0].value.unwrap();
        Ok((value.re, value.im))
    }

    /// The bare name `gamma` or `pi` in an expression is the built-in symbol, also if the model has
    /// an entry with this name.
    #[test]
    fn a_built_in_symbol_is_not_an_entry_of_the_model() {
        let (pi, e, euler) = (PI, E, 0.577_215_664_901_532_9);
        let numbers = [
            ("pi", pi, "3.14159"),
            ("𝑒", e, "2.71828"),
            ("euler_gamma", euler, "0.577216"),
        ];
        let functions = [
            "gamma", "zeta", "polylog", "sec", "exp", "sin", "log", "sqrt", "conj",
        ];
        let refused = |model: Model, name: &str, kind: &str, is: &str| {
            let error = first_coupling(model).expect_err(name);
            let begin = format!("'{name}' in an expression of model 'phi4' is {is}");
            let rest = format!("the {kind} of this name: rename the entry");
            assert!(
                error.starts_with(&begin) && error.contains(&rest),
                "{error}"
            );
            let has_tolerance = is == "the number " && kind != "form factor";
            assert_eq!(error.contains("1e-6"), has_tolerance, "{error}");
        };
        for (name, is) in (functions.iter().map(|it| (*it, "a built-in symbol")))
            .chain(numbers.iter().map(|it| (it.0, "the number ")))
        {
            let bare = format!("2*{name}");
            for (list, kind) in [
                ("parameters", "parameter"),
                ("couplings", "coupling"),
                ("form_factors", "form factor"),
            ] {
                refused(with_entry(list, name, json!("3*g"), &bare), name, kind, is);
                // No expression has the name.
                let unused = with_entry(list, name, json!("3*g"), "2*g");
                assert_eq!(first_coupling(unused), Ok((4.0, 0.0)), "{name}");
            }
            let form_factor = format!("UFO::{name}");
            refused(
                with_entry("form_factors", &form_factor, json!("3*g"), &bare),
                name,
                "form factor",
                is,
            );
            refused(
                with_entry("parameters", name, json!([6.0, 0.0]), &bare),
                name,
                "parameter",
                is,
            );
            // In the expression of a parameter.
            let parameter = with_entry("parameters", name, json!(bare), "2*g");
            refused(parameter, name, "parameter", is);
            // With its namespace, the name is that of the entry, also in a file that is written.
            let model = with_entry("parameters", name, json!("3*g"), &format!("2*UFO::{name}"));
            let read_again = Model::from_json(&model.to_json().unwrap()).unwrap();
            assert_eq!(first_coupling(model), Ok((12.0, 0.0)), "{name}");
            assert_eq!(first_coupling(read_again), Ok((12.0, 0.0)), "{name}");
        }
        // In the structures and the numerators of propagators. GammaLoop has denominators of its own.
        for (list, key) in [
            ("lorentz_structures", "structure"),
            ("vertex_rules", "color_structures"),
            ("propagators", "numerator"),
        ] {
            for (name, is) in [("gamma", "a built-in symbol"), ("pi", "the number ")] {
                let with = |factor: &str| {
                    let model = with_entry("parameters", name, json!([6.0, 0.0]), "2*g");
                    let mut file: Value = serde_json::from_str(&model.to_json().unwrap()).unwrap();
                    let entry = &mut file[list][0][key];
                    let entry = match entry {
                        Value::Array(all) => &mut all[0],
                        text => text,
                    };
                    *entry = json!(format!("{factor}*({})", entry.as_str().unwrap()));
                    Model::from_json(&file.to_string()).unwrap()
                };
                refused(with(name), name, "parameter", is);
                assert!(first_coupling(with(&format!("UFO::{name}"))).is_ok());
            }
        }
        for (name, number, digits) in numbers {
            let bare = format!("2*{name}");
            let digits = digits.parse::<f64>().unwrap();
            for value in [
                json!([digits, 0.0]),
                json!([number, 0.0]),
                json!(number.to_string()),
            ] {
                let value = first_coupling(with_entry("parameters", name, value, &bare));
                let (re, im) = value.unwrap();
                assert!(
                    (re - 2.0 * number).abs() < 1e-14 && im == 0.0,
                    "{name}: {re} {im}"
                );
            }
            for (re, im) in [(number * (1.0 + 2e-6), 0.0), (number, 1e-5), (-number, 0.0)] {
                let model = with_entry("parameters", name, json!([re, im]), &bare);
                refused(model, name, "parameter", "the number ");
            }
            // Infinity and no number.
            for value in ["exp(1000*g)", "sin(exp(1000*g))"] {
                let model = with_entry("parameters", name, json!(value), &bare);
                refused(model, name, "parameter", "the number ");
            }
            // The value comes later.
            let mut model = with_entry("parameters", name, json!([number, 0.0]), &bare);
            let mut card = model.default_param_card();
            model.apply_param_card(&card).unwrap();
            card.data
                .insert(UFOSymbol::from(name), Complex::new(F(6.0), F(0.0)));
            assert!(model.apply_param_card(&card).is_err(), "{name}");
        }
        // No built-in symbols.
        for name in ["e", "E", "I"] {
            for value in [json!([6.0, 0.0]), json!("3*g")] {
                let model = with_entry("parameters", name, value, &format!("2*{name}"));
                assert_eq!(first_coupling(model), Ok((12.0, 0.0)), "{name}");
            }
        }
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
}
