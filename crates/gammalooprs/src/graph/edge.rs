use std::sync::{Arc, Mutex};

use eyre::Context;
use feynkit_graph::symbols;
use idenso::tensor::SymbolicTensor;
use linnet::{
    half_edge::{
        HedgeGraph,
        involution::{EdgeData, EdgeIndex, Flow, Hedge, HedgePair, Orientation},
    },
    parser::{DotEdgeData, DotHedgeData, DotVertexData},
};
use spenso::{
    algebra::complex::Complex,
    structure::{IndexLess, IndexedStructure, ScalarStructure, representation::LibraryRep},
};
use symbolica::{domains::float::Complex as SymComplex, prelude::*};

use crate::{
    integrands::process::ParamBuilder,
    model::{
        Model, ModelGammaLoopExt, ParticleGammaLoopExt, ParticleId, ParticleIdGammaLoopExt,
        UFOSymbol,
    },
    momentum::{Helicity, sample::LoopIndex},
    numerator::aind::{Aind, NewAind},
    utils::{F, FloatLike, GS},
    uv::uv_graph::UVE,
};

use super::parse::string_utils::{self, consistent_dot_identity};
use super::parse::{NumeratorInterface, StripParse, ToQuoted};
use crate::graph::Autogen;
use color_eyre::Result;
use eyre::eyre;

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = crate::GammaLoopContext)]
pub enum PossibleParticle {
    Particle(ParticleId),
    MassOverriddenParticle { particle: ParticleId, mass: Atom },
    JustMass { expr: Atom },
}

impl From<ParticleId> for PossibleParticle {
    fn from(particle: ParticleId) -> Self {
        PossibleParticle::Particle(particle)
    }
}

impl From<Atom> for PossibleParticle {
    fn from(atom: Atom) -> Self {
        PossibleParticle::JustMass { expr: atom }
    }
}

impl From<()> for PossibleParticle {
    fn from(_: ()) -> Self {
        PossibleParticle::JustMass { expr: Atom::Zero }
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
            PossibleParticle::JustMass { expr } => {
                PossibleParticle::JustMass { expr: expr.clone() }
            }
        }
    }

    pub fn orientation(&self, model: &Model) -> Orientation {
        self.particle()
            .map(|particle| {
                let particle = particle.resolve(model);
                if particle.is_fermion() {
                    if particle.pdg_code < 0 {
                        Orientation::Reversed
                    } else {
                        Orientation::Default
                    }
                } else {
                    Orientation::Undirected
                }
            })
            .unwrap_or(Orientation::Undirected)
    }

    pub fn is_fermion(&self, model: &Model) -> bool {
        match self {
            PossibleParticle::Particle(particle)
            | PossibleParticle::MassOverriddenParticle { particle, .. } => {
                particle.resolve(model).is_fermion()
            }
            PossibleParticle::JustMass { .. } => false,
        }
    }

    pub fn is_anticommutating(&self, model: &Model) -> bool {
        self.particle()
            .is_some_and(|p| p.resolve(model).is_anticommutating())
    }

    pub fn is_self_antiparticle(&self, model: &Model) -> bool {
        match self {
            PossibleParticle::Particle(particle)
            | PossibleParticle::MassOverriddenParticle { particle, .. } => {
                particle.is_self_antiparticle(model)
            }
            PossibleParticle::JustMass { .. } => false,
        }
    }
    pub fn mass_atom(&self, model: &Model) -> Atom {
        match &self {
            PossibleParticle::JustMass { expr, .. } => expr.clone(),
            PossibleParticle::Particle(particle) => particle.resolve(model).symbolic_mass(model),
            PossibleParticle::MassOverriddenParticle { mass, .. } => mass.clone(),
        }
    }

    /// Literal ZERO, including constants canonicalized at model construction,
    /// is absent. Adjustable named parameters remain present even at value zero.
    pub(crate) fn chemical_potential_atom(&self, model: &Model) -> Option<Atom> {
        self.particle()
            .and_then(|particle| particle.resolve(model).chemical_potential)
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
    // pub fn just_mass(mass:Atom,)

    pub fn zero() -> Self {
        ().into()
    }

    pub(crate) fn override_mass(self, mass: Option<Atom>) -> Self {
        let Some(mass) = mass else {
            return self;
        };

        match self {
            PossibleParticle::JustMass { .. } => PossibleParticle::JustMass { expr: mass },
            PossibleParticle::MassOverriddenParticle { particle, .. }
            | PossibleParticle::Particle(particle) => {
                PossibleParticle::MassOverriddenParticle { particle, mass }
            }
        }
    }

    pub(crate) fn color_reps(&self, model: &Model, flow: Flow) -> IndexLess {
        self.particle()
            .map(|particle| particle.resolve(model).color_reps(flow))
            .unwrap_or_else(IndexLess::scalar_structure)
    }

    pub(crate) fn spin_reps(&self, model: &Model) -> IndexLess<LibraryRep, Aind> {
        self.particle()
            .map(|particle| particle.resolve(model).spin_reps())
            .unwrap_or_else(IndexLess::scalar_structure)
    }

    pub(crate) fn particle(&self) -> Option<ParticleId> {
        match self {
            PossibleParticle::Particle(particle)
            | PossibleParticle::MassOverriddenParticle { particle, .. } => Some(*particle),
            _ => None,
        }
    }

    pub(crate) fn is_massless(&self, model: &Model) -> bool {
        match self {
            PossibleParticle::JustMass { expr } => expr.is_zero(),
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
        self.particle().map(|particle| {
            particle
                .resolve(model)
                .pdg_code
                .try_into()
                .expect("validated particle PDG codes must fit in isize")
        })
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

    pub(crate) fn particle(&self) -> Option<ParticleId> {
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

impl ParseEdge {
    /// Particles are written by model name and PDG code rather than by their
    /// position in the model, so that import validates the binding.
    pub(crate) fn to_dot_data(&self, model: &Model) -> DotEdgeData {
        let mut e = DotEdgeData::empty();
        if let Some(name) = &self.name {
            e.add_statement("name", name.clone());
        }
        if let PossibleParticle::JustMass { expr: mass }
        | PossibleParticle::MassOverriddenParticle { mass, .. } = &self.particle
        {
            e.add_statement("mass", mass.to_quoted());
        }
        if let Some(particle) = self.particle.particle() {
            let particle = particle.resolve(model);
            e.add_statement("particle", particle.name.as_str());
            e.add_statement("pdg", particle.pdg_code);
        }
        if let Some(lmb_id) = &self.lmb_id {
            e.add_statement("lmb_id", usize::from(*lmb_id));
        }
        if let Some(cut) = &self.is_cut {
            e.add_statement("is_cut", usize::from(*cut));
        }
        if self.initial_state_connection {
            e.add_statement("initial_state_connection", true);
        }
        if let Some(dod) = &self.dod {
            e.add_statement("dod", *dod);
        }
        if let Some(num) = &self.num {
            e.add_statement("num", num.to_quoted());
        }
        if let Some(interface) = &self.num_interface {
            e.add_statement("num_interface", interface.to_json());
        }

        if let Some(mep) = self.momtrop_edge_power.as_ref() {
            e.add_statement("momtrop_edge_power", mep.to_canonical_string());
        }

        if let Some(vak) = self.vakint_edge_power {
            e.add_statement("vakint_edge_power", vak);
        }

        if self.is_dummy {
            e.add_statement("is_dummy", self.is_dummy);
        }
        // e.add_statement("color_num", value.color_num.to_quoted());
        e
    }
}

impl From<&Edge> for ParseEdge {
    fn from(value: &Edge) -> Self {
        value.to_parse_edge(false)
    }
}

impl Edge {
    pub(crate) fn to_parse_edge(&self, include_autogenerated_fields: bool) -> ParseEdge {
        let (num, num_interface) = if include_autogenerated_fields || !self.num.autogenerated {
            let (expression, interface) = NumeratorInterface::export(&self.num.value);
            (Some(expression), interface)
        } else {
            (None, None)
        };
        ParseEdge {
            name: self
                .name
                .clone()
                .option_with_generated(include_autogenerated_fields),

            particle: self.particle.clone(),
            dod: self.dod.option_with_generated(include_autogenerated_fields),
            is_dummy: self.is_dummy,
            lmb_id: None,
            num,
            num_interface,
            is_cut: None,
            initial_state_connection: false,
            momtrop_edge_power: self.extra_data.momtrop_edge_power.clone(),
            vakint_edge_power: self.extra_data.vakint_edge_power,
        }
    }

    pub(crate) fn to_dot_data(
        &self,
        model: &Model,
        include_autogenerated_fields: bool,
    ) -> DotEdgeData {
        let parse_edge = self.to_parse_edge(include_autogenerated_fields);
        let mut e = parse_edge.to_dot_data(model);
        if include_autogenerated_fields {
            if self.name.autogenerated {
                e.add_statement("name_autogen", true);
            }
            if self.dod.autogenerated {
                e.add_statement("dod_autogen", true);
            }
            if self.num.autogenerated {
                e.add_statement("num_autogen", true);
            }
        }
        e
    }
}

#[derive(Debug, Clone)]
pub struct ParseEdge {
    pub name: Option<String>,

    pub particle: PossibleParticle,

    pub dod: Option<i32>,
    pub is_dummy: bool,
    pub lmb_id: Option<LoopIndex>,

    /// User provided numerator
    pub num: Option<Atom>,
    pub(crate) num_interface: Option<NumeratorInterface>,
    /// Specifies the incoming initial state hedge
    pub is_cut: Option<Hedge>,
    /// Marks `is_cut` as an amplitude initial-state sewing connection rather
    /// than an incomplete cross-section runtime cut.
    pub initial_state_connection: bool,
    pub momtrop_edge_power: Option<Atom>,
    pub vakint_edge_power: Option<isize>,
}

impl UVE for ParseEdge {
    fn mass_atom(&self, model: &Model) -> Atom {
        self.particle.mass_atom(model)
    }

    fn particle_pdg_code(&self, model: &Model) -> Option<isize> {
        self.particle.particle().map(|particle| {
            particle
                .resolve(model)
                .pdg_code
                .try_into()
                .expect("validated particle PDG codes must fit in isize")
        })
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
            lmb_id: None,
            num: None,
            num_interface: None,
            is_cut: None,
            initial_state_connection: false,
            momtrop_edge_power: None,
            vakint_edge_power: None,
        }
    }

    pub fn is_dummy(mut self) -> Self {
        self.is_dummy = true;
        self
    }

    pub fn with_label(mut self, label: String) -> Self {
        self.name = Some(label);
        self
    }

    pub fn with_dod(mut self, dod: i32) -> Self {
        self.dod = Some(dod);
        self
    }

    pub fn with_lmb_id(mut self, lmb_id: LoopIndex) -> Self {
        self.lmb_id = Some(lmb_id);
        self
    }

    pub fn with_num(mut self, num: Atom) -> Self {
        self.num = Some(num);
        self.num_interface = None;
        self
    }
}

impl ParseEdge {
    pub(crate) fn localize_ainds(
        atom: impl AtomCore,
        eid: EdgeIndex,
        hedge_pair: HedgePair,
    ) -> Atom {
        let a = atom
            .replace(GS.edgeid)
            .with(Atom::num(usize::from(eid) as i64))
            .replace_map(|term, _, out| {
                if let AtomView::Fun(f) = term
                    && f.get_symbol() == GS.edgeid
                    && f.get_nargs() == 1
                    && let Ok(i) = i64::try_from(f.iter().next().unwrap())
                    && let Ok(u) = u16::try_from(i)
                {
                    **out = eid.aind(u).into();
                }
            });

        match hedge_pair {
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => a
                .replace(GS.sink_id)
                .with(Atom::num(sink.0 as i64))
                .replace_map(|term, _, out| {
                    if let AtomView::Fun(f) = term
                        && f.get_symbol() == GS.sink_id
                        && f.get_nargs() == 1
                        && let Ok(i) = i64::try_from(f.iter().next().unwrap())
                        && let Ok(u) = u16::try_from(i)
                    {
                        **out = sink.aind(u).into();
                    }
                })
                .replace(GS.source_id)
                .with(Atom::num(source.0 as i64))
                .replace_map(|term, _, out| {
                    if let AtomView::Fun(f) = term
                        && f.get_symbol() == GS.source_id
                        && f.get_nargs() == 1
                        && let Ok(i) = i64::try_from(f.iter().next().unwrap())
                        && let Ok(u) = u16::try_from(i)
                    {
                        **out = source.aind(u).into();
                    }
                }),
            HedgePair::Unpaired { hedge, flow } => match flow {
                Flow::Source => a
                    .replace(GS.source_id)
                    .with(Atom::num(hedge.0 as i64))
                    .replace_map(|term, _, out| {
                        if let AtomView::Fun(f) = term
                            && f.get_symbol() == GS.source_id
                            && f.get_nargs() == 1
                            && let Ok(i) = i64::try_from(f.iter().next().unwrap())
                            && let Ok(u) = u16::try_from(i)
                        {
                            **out = hedge.aind(u).into();
                        }
                    }),
                Flow::Sink => a
                    .replace(GS.sink_id)
                    .with(Atom::num(hedge.0 as i64))
                    .replace_map(|term, _, out| {
                        if let AtomView::Fun(f) = term
                            && f.get_symbol() == GS.sink_id
                            && f.get_nargs() == 1
                            && let Ok(i) = i64::try_from(f.iter().next().unwrap())
                            && let Ok(u) = u16::try_from(i)
                        {
                            **out = hedge.aind(u).into();
                        }
                    }),
            },
        }
    }
    #[allow(clippy::type_complexity)]
    pub(crate) fn parse<'a>(
        model: &'a Model,
        parse_data: &'a super::global::ParseData,
    ) -> impl FnMut(
        &'a HedgeGraph<DotEdgeData, DotVertexData, DotHedgeData>,
        EdgeIndex,
        HedgePair,
        EdgeData<&'a DotEdgeData>,
    ) -> Result<EdgeData<Self>> {
        let local_names = parse_data.local_scalar_names();
        move |_: &'a HedgeGraph<DotEdgeData, DotVertexData, DotHedgeData>,
              eid: EdgeIndex,
              p: HedgePair,
              e_data: EdgeData<&'a DotEdgeData>| {
            let local_scalars = local_names.iter().map(String::as_str).collect::<Vec<_>>();
            let mut edge_locals = Vec::with_capacity(local_scalars.len() + 3);
            edge_locals.extend_from_slice(&local_scalars);
            edge_locals.extend(["eid", "source", "sink"]);
            let e = e_data.data;
            let label = e.get::<_, String>("name").transpose()?;

            let lmb_id: Option<LoopIndex> = e
                .get::<_, usize>("lmb_id")
                .transpose()?
                .map(LoopIndex::from);

            let is_cut: Option<Hedge> = e.get::<_, usize>("is_cut").transpose()?.map(Hedge::from);
            let initial_state_connection = e
                .get::<_, bool>("initial_state_connection")
                .transpose()?
                .unwrap_or(false);

            let dod = e
                .get::<_, String>("dod")
                .transpose()
                .with_context(|| "Error parsing dod".to_string())?
                .map(|a| a.strip_parse())
                .transpose()?;
            let is_dummy = e.get::<_, bool>("is_dummy").transpose()?.unwrap_or(false);

            let num = e
                .get::<_, String>("num")
                .transpose()?
                .map(|a| -> Result<Atom> {
                    Ok(Self::localize_ainds(
                        string_utils::parse_expression_in_scope(&a, model, &edge_locals)?,
                        eid,
                        p,
                    ))
                })
                .transpose()?;
            let num_interface = e
                .get::<_, String>("num_interface")
                .transpose()?
                .map(|value| {
                    NumeratorInterface::parse_in_scope(
                        &value,
                        "gammalooprs",
                        Some(model),
                        &edge_locals,
                    )
                })
                .transpose()?
                .map(|interface| {
                    NumeratorInterface(
                        interface
                            .0
                            .into_iter()
                            .map(|port| Self::localize_ainds(port, eid, p))
                            .collect(),
                    )
                });

            let mass = e
                .get::<_, String>("mass")
                .transpose()?
                .map(|a| string_utils::parse_expression_in_scope(&a, model, &local_scalars))
                .transpose()?;

            let momtrop_edge_power: Option<Atom> = e
                .get::<_, String>("momtrop_edge_power")
                .transpose()?
                .map(|a| string_utils::parse_expression_in_scope(&a, model, &local_scalars))
                .transpose()?;
            let vakint_edge_power: Option<isize> =
                e.get::<_, isize>("vakint_edge_power").transpose()?;

            let particle: PossibleParticle = consistent_dot_identity(
                "particle",
                [
                    e.get::<_, usize>("particle_id")
                        .map(|v| -> Result<_> { Ok(("particle_id", model.particle_id_at(v?)?)) }),
                    e.get::<_, isize>("pdg").map(|v| -> Result<_> {
                        Ok(("pdg", model.try_get_particle_from_pdg(v?)?))
                    }),
                    e.get::<_, String>("particle").map(|v| -> Result<_> {
                        let name: String = v?.strip_parse()?;
                        Ok(("particle", model.try_get_particle(name)?))
                    }),
                ],
                |particle| format!("'{}'", particle.resolve(model).name),
            )
            .with_context(|| format!("Error parsing the particle of edge {eid}"))?
            .map_or_else(|| ().into(), Into::into);

            let orientation = if e.local_statements.contains_key("dir") {
                e_data.orientation
            } else {
                particle.orientation(model)
            };
            Ok(EdgeData::new(
                ParseEdge {
                    num_interface,
                    is_dummy,
                    dod,
                    lmb_id,
                    particle: particle.override_mass(mass),
                    num,
                    is_cut,
                    initial_state_connection,
                    name: label,

                    momtrop_edge_power,
                    vakint_edge_power,
                },
                orientation,
            ))
        }
    }
}
