use std::sync::{Arc, Mutex};

use feynkit_graph::{DotKeys, symbols};
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::involution::{EdgeIndex, Flow, Orientation};
use linnet::parser::DotEdgeData;
use spenso::algebra::complex::Complex;
use spenso::structure::representation::LibraryRep;
use spenso::structure::{IndexLess, IndexedStructure};
use symbolica::domains::float::Complex as SymComplex;
use symbolica::prelude::*;

use crate::integrands::process::ParamBuilder;
use crate::model::{
    Model, ModelGammaLoopExt, ParticleGammaLoopExt, ParticleId, ParticleIdGammaLoopExt, UFOSymbol,
};
use crate::momentum::Helicity;
use crate::numerator::aind::Aind;
use crate::utils::{F, FloatLike};
use crate::uv::uv_graph::UVE;

use super::dot_keys::RuntimeDotKeys;
use super::parse::{NumeratorInterface, ToQuoted};
use crate::graph::Autogen;
use color_eyre::Result;
use eyre::eyre;

/// The model particle of an edge, optionally with a DOT `mass` override.
#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = crate::GammaLoopContext)]
pub enum PossibleParticle {
    Particle(ParticleId),
    MassOverriddenParticle { particle: ParticleId, mass: Atom },
}

impl From<ParticleId> for PossibleParticle {
    fn from(particle: ParticleId) -> Self {
        PossibleParticle::Particle(particle)
    }
}

impl PossibleParticle {
    pub fn reverse(&self, model: &Model) -> Self {
        match self {
            PossibleParticle::Particle(particle) => {
                PossibleParticle::Particle(particle.antiparticle(model))
            }
            PossibleParticle::MassOverriddenParticle { particle, mass } => {
                PossibleParticle::MassOverriddenParticle {
                    particle: particle.antiparticle(model),
                    mass: mass.clone(),
                }
            }
        }
    }

    pub fn orientation(&self, model: &Model) -> Orientation {
        let particle = self.particle().resolve(model);
        if !particle.is_fermion() {
            Orientation::Undirected
        } else if particle.pdg_code < 0 {
            Orientation::Reversed
        } else {
            Orientation::Default
        }
    }

    pub fn is_fermion(&self, model: &Model) -> bool {
        self.particle().resolve(model).is_fermion()
    }

    pub fn is_anticommutating(&self, model: &Model) -> bool {
        self.particle().resolve(model).is_anticommutating()
    }

    pub fn is_self_antiparticle(&self, model: &Model) -> bool {
        self.particle().is_self_antiparticle(model)
    }

    pub fn mass_atom(&self, model: &Model) -> Atom {
        match &self {
            PossibleParticle::Particle(particle) => particle.resolve(model).symbolic_mass(model),
            PossibleParticle::MassOverriddenParticle { mass, .. } => mass.clone(),
        }
    }

    /// Literal ZERO, including constants canonicalized at model construction,
    /// is absent. Adjustable named parameters remain present even at value zero.
    pub(crate) fn chemical_potential_atom(&self, model: &Model) -> Option<Atom> {
        self.particle()
            .resolve(model)
            .chemical_potential
            .map(|mu| {
                let parameter = model
                    .parameter_by_id(mu)
                    .expect("validated chemical potential");
                if parameter.name == "ZERO"
                    || (parameter.nature == crate::model::ParameterNature::Internal
                        && parameter.expression.as_ref().is_some_and(Atom::is_zero))
                {
                    Atom::Zero
                } else {
                    Atom::var(UFOSymbol::from(parameter.name.as_str()).0)
                }
            })
            .filter(|mu| !mu.is_zero())
    }

    pub(crate) fn override_mass(self, mass: Atom) -> Self {
        PossibleParticle::MassOverriddenParticle {
            particle: self.particle(),
            mass,
        }
    }

    pub(crate) fn color_reps(&self, model: &Model, flow: Flow) -> IndexLess {
        self.particle().resolve(model).color_reps(flow)
    }

    pub(crate) fn spin_reps(&self, model: &Model) -> IndexLess<LibraryRep, Aind> {
        self.particle().resolve(model).spin_reps()
    }

    pub(crate) fn particle(&self) -> ParticleId {
        match self {
            PossibleParticle::Particle(particle)
            | PossibleParticle::MassOverriddenParticle { particle, .. } => *particle,
        }
    }

    pub(crate) fn is_massless(&self, model: &Model) -> bool {
        match self {
            PossibleParticle::Particle(particle) => particle.is_massless(model),
            PossibleParticle::MassOverriddenParticle { mass, .. } => mass.is_zero(),
        }
    }

    pub(crate) fn is_massive(&self, model: &Model) -> bool {
        !self.is_massless(model)
    }
}

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = crate::GammaLoopContext)]
#[derive(Default)]
pub struct EdgeExtraData {
    /// This controls the power of the momentum in the momtrop sampler. This does *not* affect other aspects of the treatment of the graph by gammaloop.
    pub momtrop_edge_power: Option<Atom>,
    /// This controls the power of the momentum in the vakint evaluation of the graph. This does *not* affect other aspects of the treatment of the graph by gammaloop.
    pub vakint_edge_power: Option<isize>,
}

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = crate::GammaLoopContext)]
pub struct Edge {
    // #[bincode(with_serde)]
    pub name: Autogen<String>,
    pub extra_data: EdgeExtraData,
    // pub edge_type: EdgeType,
    // pub propagator: ArcPropagator,
    pub particle: PossibleParticle,
    pub mass: EdgeMass,
    pub num: Autogen<SymbolicTensor<IndexedStructure>>,
    // pub spin_num: Atom,
    pub dod: Autogen<i32>,
    pub is_dummy: bool, // #[bincode(with_serde)]
}

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = crate::GammaLoopContext)]
pub enum EdgeMass {
    Zero,
    Value(Complex<F<f64>>),
    ModelVar(Symbol),
    Evaluator(Arc<Mutex<ExpressionEvaluator<Complex<F<f64>>>>>),
}

impl PartialEq for EdgeMass {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (EdgeMass::Zero, EdgeMass::Zero) => true,
            (EdgeMass::Value(a), EdgeMass::Value(b)) => a == b,
            (EdgeMass::ModelVar(a), EdgeMass::ModelVar(b)) => a == b,
            _ => false,
        }
    }
}

impl EdgeMass {
    pub fn from_atom(atom: Atom, model: &Model, paramb: &ParamBuilder) -> Result<Self> {
        if atom.is_zero() {
            return Ok(EdgeMass::Zero);
        } else if let AtomView::Var(v) = atom.as_view() {
            if model.contains_symbol(&UFOSymbol(v.get_symbol())) {
                return Ok(EdgeMass::ModelVar(v.get_symbol()));
            }
        } else if let Ok(a) = SymComplex::<Float>::try_from(&atom) {
            return Ok(EdgeMass::Value(Complex {
                re: F(a.re.to_f64()),
                im: F(a.im.to_f64()),
            }));
        }

        let params: Vec<Atom> = (&paramb.pairs)
            .into_iter()
            .flat_map(|p| p.params.clone())
            .collect();

        let a = atom
            .evaluator(&params)
            .function_map(paramb.fn_map.clone())
            .optimization_settings(OptimizationSettings::default())
            .build()
            .map_err(|a| eyre!(a))?;

        Ok(EdgeMass::Evaluator(Arc::new(Mutex::new(a.map_coeff(
            &|r| Complex::new(F::from(&r.re), F::from(&r.im)),
        )))))
    }

    pub fn value<T: FloatLike>(
        &self,
        model: &Model,
        paramb: &ParamBuilder,
    ) -> Option<Complex<F<T>>> {
        match self {
            EdgeMass::Zero => None,
            EdgeMass::Value(v) => Some(*v),
            EdgeMass::ModelVar(s) => model.get_symbol_value(UFOSymbol(*s)),
            EdgeMass::Evaluator(a) => Some(a.lock().unwrap().evaluate_single(&paramb.values[0])),
        }
        .map(|a| a.map_ref(|a| F::from_ff64(*a)))
    }
}

impl UVE for Edge {
    fn mass_atom(&self, model: &Model) -> Atom {
        self.particle
            .mass_atom(model)
            .replace(UFOSymbol::zero().0)
            .with(Atom::Zero)
    }

    fn particle_pdg_code(&self, model: &Model) -> Option<isize> {
        Some(
            self.particle()
                .resolve(model)
                .pdg_code
                .try_into()
                .expect("validated particle PDG codes must fit in isize"),
        )
    }

    fn is_massive(&self, model: &Model) -> bool {
        self.particle.is_massive(model)
    }

    fn is_fermion(&self, model: &Model) -> bool {
        self.particle.is_fermion(model)
    }

    fn chemical_potential_atom(&self, model: &Model) -> Option<Atom> {
        self.particle.chemical_potential_atom(model)
    }
}

impl Edge {
    /// The numerator of the edge `edge`, owning its private indices; see
    /// [`Vertex::scoped_num`](super::vertex::Vertex::scoped_num).
    pub(crate) fn scoped_num(&self, edge: EdgeIndex) -> Result<SymbolicTensor<IndexedStructure>> {
        Ok(self
            .num
            .value
            .claim_private_indices(symbols::edge_numerator_scope(edge))?)
    }

    pub fn random_helicity(&self, model: &Model, seed: u64) -> Helicity {
        if let PossibleParticle::Particle(particle) = self.particle {
            particle.resolve(model).random_helicity(seed)
        } else {
            Helicity::ZERO
        }
    }

    pub(crate) fn particle(&self) -> ParticleId {
        self.particle.particle()
    }

    pub(crate) fn mass_value<T: FloatLike>(
        &self,
        model: &Model,
        paramb: &ParamBuilder,
    ) -> Option<Complex<F<T>>> {
        self.mass.value(model, paramb)
    }
}

impl Edge {
    /// Compact DOT attributes of edge `edge`, naming the particle so that FeynKit can
    /// import them again, with GammaLoop's keys of [`Self::add_runtime_dot_statements`].
    pub(crate) fn to_dot_data(
        &self,
        edge: EdgeIndex,
        model: &Model,
        include_autogenerated_fields: bool,
    ) -> DotEdgeData {
        let mut e = DotEdgeData::empty();
        e.add_statement(DotKeys::PARTICLE, &self.particle().resolve(model).name);
        if let Some(num) = self.num.exported(include_autogenerated_fields) {
            let (expression, interface) = NumeratorInterface::export(&num.value);
            e.add_statement(DotKeys::NUM, expression.to_quoted());
            if let Some(interface) = interface {
                e.add_statement(DotKeys::NUM_INTERFACE, interface.to_json());
            }
        }
        if self.is_dummy {
            e.add_statement(DotKeys::IS_DUMMY, self.is_dummy);
        }
        self.add_runtime_dot_statements(edge, &mut e, include_autogenerated_fields);
        e
    }

    /// Add GammaLoop's keys of [`RuntimeDotKeys`] for edge `edge` to `data`: the mass
    /// override and propagator powers when set, `dod` unless it was generated, and the
    /// name when import would not restore it. With `include_autogenerated_fields`, every
    /// name and `dod` is written, with the markers of generated values.
    ///
    /// Import names an edge without [`DotKeys::NAME`] `e{edge}`, so a short export
    /// omits that name. `name` on an external leg also names FeynKit's leg, whose
    /// name is this edge's: when `data` already states it, FeynKit owns the statement
    /// and it is not written again.
    pub(crate) fn add_runtime_dot_statements(
        &self,
        edge: EdgeIndex,
        data: &mut DotEdgeData,
        include_autogenerated_fields: bool,
    ) {
        if let Some(name) = self.name.exported(include_autogenerated_fields) {
            match data.statements.get(DotKeys::NAME) {
                Some(leg) => debug_assert_eq!(leg, &name.value, "a leg is named after its edge"),
                None if include_autogenerated_fields || name.value != format!("e{}", edge.0) => {
                    data.add_statement(DotKeys::NAME, &name.value);
                }
                None => {}
            }
        }
        if let PossibleParticle::MassOverriddenParticle { mass, .. } = &self.particle {
            data.add_statement(DotKeys::MASS, mass.to_quoted());
        }
        if let Some(dod) = self.dod.exported(include_autogenerated_fields) {
            data.add_statement(RuntimeDotKeys::DOD, dod.value);
        }
        if let Some(power) = &self.extra_data.momtrop_edge_power {
            data.add_statement(
                RuntimeDotKeys::MOMTROP_EDGE_POWER,
                power.to_canonical_string(),
            );
        }
        if let Some(power) = self.extra_data.vakint_edge_power {
            data.add_statement(RuntimeDotKeys::VAKINT_EDGE_POWER, power);
        }
        if include_autogenerated_fields {
            if self.name.autogenerated {
                data.add_statement(RuntimeDotKeys::NAME_AUTOGEN, true);
            }
            if self.dod.autogenerated {
                data.add_statement(RuntimeDotKeys::DOD_AUTOGEN, true);
            }
        }
    }
}

#[derive(Debug, Clone)]
pub struct ParseEdge {
    pub name: Option<Autogen<String>>,

    pub particle: PossibleParticle,

    pub dod: Option<Autogen<i32>>,
    pub is_dummy: bool,

    /// User provided numerator
    pub num: Option<Atom>,
    pub(crate) num_interface: Option<NumeratorInterface>,
    pub momtrop_edge_power: Option<Atom>,
    pub vakint_edge_power: Option<isize>,
}

impl UVE for ParseEdge {
    fn mass_atom(&self, model: &Model) -> Atom {
        self.particle.mass_atom(model)
    }

    fn particle_pdg_code(&self, model: &Model) -> Option<isize> {
        Some(
            self.particle
                .particle()
                .resolve(model)
                .pdg_code
                .try_into()
                .expect("validated particle PDG codes must fit in isize"),
        )
    }

    fn is_massive(&self, model: &Model) -> bool {
        self.particle.is_massive(model)
    }

    fn is_fermion(&self, model: &Model) -> bool {
        self.particle.is_fermion(model)
    }

    fn chemical_potential_atom(&self, model: &Model) -> Option<Atom> {
        self.particle.chemical_potential_atom(model)
    }
}

impl ParseEdge {
    pub fn new(particle: impl Into<PossibleParticle>) -> Self {
        ParseEdge {
            is_dummy: false,
            name: None,

            particle: particle.into(),
            dod: None,
            num: None,
            num_interface: None,
            momtrop_edge_power: None,
            vakint_edge_power: None,
        }
    }

    pub fn with_label(mut self, label: String) -> Self {
        self.name = Some(Autogen::explicit(label));
        self
    }

    pub fn with_num(mut self, num: Atom) -> Self {
        self.num = Some(num);
        self.num_interface = None;
        self
    }
}
