#![allow(dead_code)]

use aind::Aind;
use feynkit_graph::symbols;
use idenso::tensor::{AlgebraContraction, AlgebraSettings, ContractSettings, SymbolicTensor};
use idenso::{
    CookMode, CookSettings, coad, cof, color::ColorSimplifySettings, color_cas, color_idx,
    dirac::GammaSimplifySettings,
};
use linnet::half_edge::involution::EdgeIndex;
use schemars::JsonSchema;
use tracing::warn;

use spenso::network::library::DummyLibrary;
use spenso::network::parsing::{ParseSettings, ShadowedStructure};
use spenso::network::store::NetworkStore;
use spenso::network::{ContractScalars, MinResultRank, Sequential, SingleSmallestDegree, Steps};
use symbolica_utils::SerializableSymbol;

use spenso::tensors::data::DataTensor;
use spenso::tensors::data::GetTensorData;
use spenso::tensors::data::StorageTensor;
use spenso::tensors::parametric::atomcore::TensorAtomMaps;

use spenso::tensors::parametric::ParamTensor;
use spenso::tensors::parametric::TensorSet;
use std::fmt::Debug;
use std::ops::Deref;
use std::sync::{Arc, Mutex};
use thiserror::Error;
use tracing::{debug, instrument};
// use crate::feyngen::dis::{DisEdge, DisVertex};

use crate::graph::parse::string_utils::ToOrderedSimple;
use crate::momentum::{PolDef, PolType};
use crate::utils::{FUN_LIB, GS, TENSORLIB, W_};
use crate::{model::Model, utils::serde_utils::IsDefault};

use crate::{GammaLoopContextContainer, disable};
use bincode::{Decode, Encode};
use color_eyre::{Report, Result};
use eyre::eyre;
// use gxhash::GxBuildHasher;

use serde::de::DeserializeOwned;
use serde::ser::SerializeStruct;
use serde::{Deserialize, Serialize};

use spenso::contraction::Contract;

use spenso::network::library::symbolic::{ETS, ExplicitKey};

use spenso::structure::IndexedStructure;
use spenso::structure::concrete_index::{ExpandedIndex, FlatIndex};
use spenso::structure::dimension::Dimension;

use spenso::structure::{CanonicalLayout, HasStructure, ScalarTensor, SmartShadowStructure};

use spenso::{
    shadowing::Shadowable,
    structure::{
        NamedStructure, TensorStructure,
        representation::{Lorentz, RepName},
    },
};

use symbolica::state::Workspace;

use crate::numerator::ufo::UFO;
use symbolica::prelude::*;
use symbolica::printer::RenderOptions;

pub mod symbolica_ext;

#[cfg(test)]
pub(crate) mod exact_soft_jet;
#[cfg(test)]
pub(crate) mod pole_certificate;
#[cfg(test)]
pub(crate) mod soft_energy_certificate;

#[cfg(test)]
mod spensotests;

pub mod aind;
pub mod energy_degree;
pub mod ufo;
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq)]
/// Settings for the numerator
pub struct NumeratorSettings {
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub eval_settings: NumeratorEvaluatorOptions,
    /// Parse mode for the numerator, once all processing is done. `Polynomial` turns it into a polynomial in the energies, while `Direct` keeps it as is
    pub parse_mode: NumeratorParseMode,
    /// If set, dump the expression the expression at each step in this format
    pub dump_expression: Option<ExpressionFormat>,
    /// If set, instead of deriving the numerator from feynman rules, use this as the numerator
    /// Will be parsed to a symbolica expression
    // pub global_numerator: Option<String>,
    /// If set, multiply the numerator by this prefactor
    // pub global_prefactor: GlobalPrefactor,
    /// Type of Gamma algebra to use, either symbolic (replacement rules) or concrete (replace by value using spenso)
    pub gamma_algebra: GammaAlgebraMode,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, Encode, Decode, PartialEq)]
pub enum ExpressionFormat {
    Mathematica,
    #[default]
    Symbolica,
}

impl From<ExpressionFormat> for RenderOptions {
    fn from(value: ExpressionFormat) -> Self {
        match value {
            ExpressionFormat::Symbolica => RenderOptions::file(),
            ExpressionFormat::Mathematica => RenderOptions::mathematica(),
        }
    }
}

impl Default for NumeratorSettings {
    fn default() -> Self {
        NumeratorSettings {
            eval_settings: Default::default(),
            // global_numerator: None,
            // global_prefactor: GlobalPrefactor::default(),
            dump_expression: None,
            gamma_algebra: GammaAlgebraMode::Symbolic,
            parse_mode: NumeratorParseMode::Polynomial,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq)]
pub enum GammaAlgebraMode {
    Symbolic,
    Concrete,
}

pub type AtomStructure = SmartShadowStructure<SerializableSymbol, Vec<Atom>>;

pub struct RepeatingIterator<T> {
    elements: Vec<T>,
    positions: std::vec::IntoIter<usize>,
}

pub enum RepeatingIteratorTensorOrScalar<T: HasStructure> {
    Tensors(RepeatingIterator<T>),
    Scalars(RepeatingIterator<T::Scalar>),
}

impl<T> RepeatingIterator<T> {
    pub(crate) fn new(positions: Vec<usize>, elements: Vec<T>) -> Self {
        RepeatingIterator {
            elements,
            positions: positions.into_iter(),
        }
    }

    pub(crate) fn new_not_repeating(elements: Vec<T>) -> Self {
        let positions: Vec<usize> = (0..elements.len()).collect();
        RepeatingIterator {
            elements,
            positions: positions.into_iter(),
        }
    }
}

// #[test]
// fn rep_iter(){
//     let mut r= RepeatingIterator::new_not_repeating(vec![1,2,3,4,5]);
//     while let Some(s) =r.next()  {
//         println!("{}",s);
//     }
// }

impl<T: HasStructure> From<(TensorSet<T>, Vec<usize>)> for RepeatingIteratorTensorOrScalar<T> {
    fn from(value: (TensorSet<T>, Vec<usize>)) -> Self {
        match value.0 {
            TensorSet::Tensors(t) => {
                RepeatingIteratorTensorOrScalar::Tensors(RepeatingIterator::new(value.1, t))
            }
            TensorSet::Scalars(s) => {
                RepeatingIteratorTensorOrScalar::Scalars(RepeatingIterator::new(value.1, s))
            }
        }
    }
}

impl<T: HasStructure> From<TensorSet<T>> for RepeatingIteratorTensorOrScalar<T> {
    fn from(value: TensorSet<T>) -> Self {
        match value {
            TensorSet::Tensors(t) => {
                RepeatingIteratorTensorOrScalar::Tensors(RepeatingIterator::new_not_repeating(t))
            }
            TensorSet::Scalars(s) => {
                RepeatingIteratorTensorOrScalar::Scalars(RepeatingIterator::new_not_repeating(s))
            }
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode)]
pub struct Numerator<State> {
    pub state: State,
}

impl<S: NumeratorState> Numerator<S> {
    pub(crate) fn export(&self) -> String {
        self.state.export()
    }

    pub(crate) fn forget_type(self) -> Numerator<PythonState> {
        Numerator {
            state: self.state.forget_type(),
        }
    }

    pub(crate) fn update_model(&mut self, model: &Model) -> Result<()> {
        self.state.update_model(model)
    }

    fn add_consts_to_fn_map(fn_map: &mut FunctionMap) {
        fn_map
            .add_aliases([(parse!("Nc"), Atom::num(Rational::from(3)))])
            .unwrap();

        fn_map
            .add_aliases([
                (color_idx!(2, cof!(3)), Atom::num(Rational::from((1, 2)))),
                (color_cas!(2, cof!(3)), Atom::num(Rational::from((4, 3)))),
                (color_cas!(2, coad!(8)), Atom::num(3)),
            ])
            .unwrap();
    }
}

impl<S: GetSingleAtom> Numerator<S> {
    pub(crate) fn get_single_atom(&self) -> Result<Atom, NumeratorStateError> {
        self.state.get_single_atom()
    }
}

pub trait TypedNumeratorState:
    NumeratorState + TryFrom<PythonState, Error: std::error::Error + Send + Sync + 'static>
{
    fn apply<F, S: TypedNumeratorState>(
        state: &mut Numerator<PythonState>,
        f: F,
    ) -> Result<(), NumeratorStateError>
    where
        F: FnMut(Numerator<Self>) -> Numerator<S>;
}

impl Numerator<PythonState> {
    pub(crate) fn try_from<S: TypedNumeratorState>(self) -> Result<Numerator<S>, Report> {
        Ok(Numerator {
            state: self.state.try_into()?,
        })
    }

    pub(crate) fn apply<F, S: TypedNumeratorState, T: TypedNumeratorState>(
        &mut self,
        f: F,
    ) -> Result<(), NumeratorStateError>
    where
        F: FnMut(Numerator<S>) -> Numerator<T>,
    {
        S::apply(self, f)
    }
}
pub trait NumeratorState:
    Clone + Debug + Encode + for<'a> Decode<GammaLoopContextContainer<'a>>
{
    fn export(&self) -> String;

    fn forget_type(self) -> PythonState;

    fn update_model(&mut self, model: &Model) -> Result<()>;
    // fn try_from(state: PythonState) -> Result<Self>;
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode)]
pub struct UnInit;

impl Default for UnInit {
    fn default() -> Self {
        let _ = *UFO;
        let _ = *ETS;
        UnInit
    }
}

impl TryFrom<PythonState> for UnInit {
    type Error = NumeratorStateError;

    fn try_from(value: PythonState) -> std::result::Result<Self, Self::Error> {
        match value {
            PythonState::UnInit(s) => {
                if let Some(s) = s {
                    Ok(s)
                } else {
                    Err(NumeratorStateError::NoneVariant)
                }
            }
            _ => Err(NumeratorStateError::NotUnit),
        }
    }
}

impl NumeratorState for UnInit {
    fn export(&self) -> String {
        "Uninitialized".to_string()
    }

    fn forget_type(self) -> PythonState {
        PythonState::UnInit(Some(self))
    }

    fn update_model(&mut self, _model: &Model) -> Result<()> {
        Err(eyre!("Uninitialized, nothing to update"))
    }
}

impl TypedNumeratorState for UnInit {
    fn apply<F, S: TypedNumeratorState>(
        num: &mut Numerator<PythonState>,
        mut f: F,
    ) -> Result<(), NumeratorStateError>
    where
        F: FnMut(Numerator<Self>) -> Numerator<S>,
    {
        if let PythonState::UnInit(s) = &mut num.state {
            if let Some(s) = s.take() {
                *num = f(Numerator { state: s }).forget_type();
                return Ok(());
            } else {
                return Err(NumeratorStateError::NoneVariant);
            }
        }
        Err(NumeratorStateError::NotUnit)
    }
}

#[allow(dead_code)]
#[derive(JsonSchema)]
struct _GlobalPrefactorAny {
    projector: serde_json::Value,
    num: serde_json::Value,
    projector_interface: Option<serde_json::Value>,
    num_interface: Option<serde_json::Value>,
}

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode, PartialEq)]
#[trait_decode(trait = crate::GammaLoopContext)]
pub struct GlobalPrefactor {
    pub projector: SymbolicTensor<IndexedStructure>,
    pub num: SymbolicTensor<IndexedStructure>,
}

impl JsonSchema for GlobalPrefactor {
    fn json_schema(generated: &mut schemars::SchemaGenerator) -> schemars::Schema {
        generated.subschema_for::<_GlobalPrefactorAny>()
    }
    fn schema_name() -> std::borrow::Cow<'static, str> {
        "GlobalPrefactor".into()
    }
}

impl GlobalPrefactor {
    /// The numerator, owning its private indices.
    ///
    /// The numerator and the projector are written independently of each other
    /// and of every vertex and edge numerator, so the contractions each closes
    /// are scoped apart before a product forms. The scopes are FeynKit's
    /// diagram-wide ones, [`symbols::numerator_prefactor_scope`] and
    /// [`symbols::projector_scope`]. The external interface and the retained
    /// tensor are unchanged.
    ///
    /// # Errors
    ///
    /// Returns an error if the index occurrences of the numerator are invalid.
    ///
    /// ```
    /// use gammalooprs::numerator::GlobalPrefactor;
    /// use idenso::tensor::SymbolicTensor;
    /// use symbolica::parse;
    ///
    /// let closed = SymbolicTensor::infer_indexed(parse!(
    ///     "spenso::g(spenso::mink(4, 1), spenso::mink(4, 1))"
    /// ))?;
    /// let prefactor = GlobalPrefactor {
    ///     projector: closed.clone(),
    ///     num: closed,
    /// };
    /// assert!(prefactor.scoped_product()?.is_scalar());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn scoped_num(&self) -> Result<SymbolicTensor<IndexedStructure>> {
        Ok(self
            .num
            .claim_private_indices(symbols::numerator_prefactor_scope())?)
    }

    /// The projector, owning its private indices; see [`Self::scoped_num`].
    ///
    /// # Errors
    ///
    /// Returns an error if the index occurrences of the projector are invalid.
    pub fn scoped_projector(&self) -> Result<SymbolicTensor<IndexedStructure>> {
        Ok(self
            .projector
            .claim_private_indices(symbols::projector_scope())?)
    }

    /// The numerator times the projector, each owning its private indices; see
    /// [`Self::scoped_num`].
    ///
    /// # Errors
    ///
    /// Returns an error if either piece cannot be scoped, or if their open
    /// indices do not compose, for example through an ambiguous pairing.
    pub fn scoped_product(&self) -> Result<SymbolicTensor<IndexedStructure>> {
        Ok(self.scoped_num()?.try_mul(&self.scoped_projector()?)?)
    }

    /// The external polarizations of the scoped prefactor, so that each
    /// polarization slot matches the product the graph numerator uses; see
    /// [`Self::scoped_num`].
    ///
    /// # Errors
    ///
    /// Returns an error if the numerator or the projector cannot be scoped.
    pub fn polarizations(&self) -> Result<Vec<(PolDef, Atom)>> {
        let mut pols = Vec::new();
        // Polarization parameters use the component parser's source index
        // syntax. This observation does not replace either retained tensor.
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let scoped_projector = self.scoped_projector()?;
        let scoped_num = self.scoped_num()?;
        let (left, right) = SymbolicTensor::resolve_private_collisions_between(
            &[&scoped_projector],
            &[&scoped_num],
        )?;
        let full_prefactor =
            cooking.uncook((left[0].expression() * right[0].expression()).as_view());
        let pat = function!(GS.epsilon, W_.e_, W_.i_).to_pattern();
        for m in full_prefactor.pattern_match(&pat, None, None) {
            let Some(e) = m.get(&W_.e_) else {
                continue;
            };
            let Ok(e) = i64::try_from(e) else {
                continue;
            };

            pols.push((
                PolDef {
                    pol_type: PolType::Epsilon,
                    eid: EdgeIndex(e as usize),
                },
                pat.replace_wildcards(&m).unwrap(),
            ));
        }

        let pat = function!(GS.epsilonbar, W_.e_, W_.i_).to_pattern();
        for m in full_prefactor.pattern_match(&pat, None, None) {
            let Some(e) = m.get(&W_.e_) else {
                continue;
            };
            let Ok(e) = i64::try_from(e) else {
                continue;
            };

            pols.push((
                PolDef {
                    pol_type: PolType::EpsilonBar,
                    eid: EdgeIndex(e as usize),
                },
                pat.replace_wildcards(&m).unwrap(),
            ));
        }

        let pat = function!(GS.u, W_.e_, W_.i_).to_pattern();
        for m in full_prefactor.pattern_match(&pat, None, None) {
            let Some(e) = m.get(&W_.e_) else {
                continue;
            };
            let Ok(e) = i64::try_from(e) else {
                continue;
            };

            pols.push((
                PolDef {
                    pol_type: PolType::U,
                    eid: EdgeIndex(e as usize),
                },
                pat.replace_wildcards(&m).unwrap(),
            ));
        }

        let pat = function!(GS.v, W_.e_, W_.i_).to_pattern();
        for m in full_prefactor.pattern_match(&pat, None, None) {
            let Some(e) = m.get(&W_.e_) else {
                continue;
            };
            let Ok(e) = i64::try_from(e) else {
                continue;
            };

            pols.push((
                PolDef {
                    pol_type: PolType::V,
                    eid: EdgeIndex(e as usize),
                },
                pat.replace_wildcards(&m).unwrap(),
            ));
        }

        let pat = function!(GS.ubar, W_.e_, W_.i_).to_pattern();
        for m in full_prefactor.pattern_match(&pat, None, None) {
            let Some(e) = m.get(&W_.e_) else {
                continue;
            };
            let Ok(e) = i64::try_from(e) else {
                continue;
            };

            pols.push((
                PolDef {
                    pol_type: PolType::UBar,
                    eid: EdgeIndex(e as usize),
                },
                pat.replace_wildcards(&m).unwrap(),
            ));
        }

        let pat = function!(GS.vbar, W_.e_, W_.i_).to_pattern();
        for m in full_prefactor.pattern_match(&pat, None, None) {
            let Some(e) = m.get(&W_.e_) else {
                continue;
            };
            let Ok(e) = i64::try_from(e) else {
                continue;
            };

            pols.push((
                PolDef {
                    pol_type: PolType::VBar,
                    eid: EdgeIndex(e as usize),
                },
                pat.replace_wildcards(&m).unwrap(),
            ));
        }

        pols.sort_by_key(|a| a.0);

        Ok(pols)
    }
}

impl Default for GlobalPrefactor {
    fn default() -> Self {
        GlobalPrefactor {
            projector: SymbolicTensor::infer_indexed(Atom::one()).expect("one is a scalar tensor"),
            num: SymbolicTensor::infer_indexed(Atom::one()).expect("one is a scalar tensor"),
        }
    }
}

impl Serialize for GlobalPrefactor {
    fn serialize<S>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        let (projector, projector_interface) =
            feynkit_graph::NumeratorInterface::export(&self.projector);
        let (num, num_interface) = feynkit_graph::NumeratorInterface::export(&self.num);
        let mut state = serializer.serialize_struct(
            "GlobalPrefactor",
            2 + usize::from(projector_interface.is_some()) + usize::from(num_interface.is_some()),
        )?;
        // Source fields must not use the display printer, whose compact tensor
        // notation can omit the slots retained by the interface declaration.
        state.serialize_field("projector", &projector.to_canonical_string())?;
        state.serialize_field("num", &num.to_canonical_string())?;
        if let Some(interface) = projector_interface {
            state.serialize_field("projector_interface", &interface.to_json())?;
        }
        if let Some(interface) = num_interface {
            state.serialize_field("num_interface", &interface.to_json())?;
        }

        state.end()
    }
}

impl<'de> Deserialize<'de> for GlobalPrefactor {
    fn deserialize<D>(deserializer: D) -> std::result::Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        #[derive(Deserialize)]
        struct GlobalPrefactorHelper {
            num: String,
            projector: String,
            #[serde(default)]
            num_interface: Option<String>,
            #[serde(default)]
            projector_interface: Option<String>,
        }
        let helper = GlobalPrefactorHelper::deserialize(deserializer)?;
        let admit = |source: &str,
                     interface: Option<String>|
         -> std::result::Result<SymbolicTensor<IndexedStructure>, D::Error> {
            let expression = try_parse!(source).map_err(serde::de::Error::custom)?;
            let interface = interface
                .map(|source| feynkit_graph::NumeratorInterface::parse(&source))
                .transpose()
                .map_err(serde::de::Error::custom)?;
            feynkit_graph::NumeratorInterface::admit(expression, interface)
                .map_err(serde::de::Error::custom)?
                .try_into_indexed()
                .map_err(serde::de::Error::custom)
        };
        Ok(GlobalPrefactor {
            projector: admit(&helper.projector, helper.projector_interface)?,
            num: admit(&helper.num, helper.num_interface)?,
        })
    }
}

pub trait NumeratorNode {}

pub mod graph;
pub mod uninit;
#[allow(clippy::default_constructed_unit_structs)]
impl Default for Numerator<UnInit> {
    fn default() -> Self {
        Numerator {
            state: UnInit::default(),
        }
    }
}

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
pub struct SymbolicExpression<State> {
    pub expr: SymbolicTensor<IndexedStructure>,
    pub state: State,
}

pub trait GetSingleAtom {
    fn get_single_atom(&self) -> Result<Atom, NumeratorStateError>;
}

pub trait UnexpandedNumerator: NumeratorState + GetSingleAtom {
    // fn expr(&self) -> Result<Atom, NumeratorStateError>;

    fn map_color(self, f: impl Fn(Atom) -> Atom) -> Self;

    fn map_color_mut(&mut self, f: impl FnMut(&mut Atom));

    fn map_colorless(self, f: impl Fn(Atom) -> Atom) -> Self;
}

impl<E: ExpressionState> GetSingleAtom for SymbolicExpression<E> {
    fn get_single_atom(&self) -> Result<Atom, NumeratorStateError> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        Ok(cooking.uncook(self.expr.expression().as_view()))
    }
}

impl<E: ExpressionState> SymbolicExpression<E> {
    // // #[allow(dead_code)]
    // fn map_color(self, f: impl Fn(Atom) -> Atom) -> Self {
    //     SymbolicExpression {
    //         colorless: self.colorless,
    //         color: self.color.map_data_self(f),
    //         state: self.state,
    //     }
    // }

    // // #[allow(dead_code)]
    // fn map_color_mut(&mut self, f: impl FnMut(&mut Atom)) {
    //     self.color.map_data_mut(f);
    // }
    // // #[allow(dead_code)]
    // fn map_colorless(self, f: impl Fn(Atom) -> Atom) -> Self {
    //     SymbolicExpression {
    //         colorless: self.colorless.map_data_self(f),
    //         color: self.color,
    //         state: self.state,
    //     }
    // }
}

impl<E: ExpressionState> SymbolicExpression<E> {
    pub(crate) fn new(expression: Atom) -> Result<Self> {
        E::new(expression)
    }
    pub(crate) fn new_color(expression: Atom) -> Result<Self> {
        E::new_color(expression)
    }

    /// Keep the interface and established facts of an admitted numerator.
    pub(crate) fn from_tensor(expression: SymbolicTensor<IndexedStructure>) -> Self {
        Self {
            expr: expression,
            state: E::default(),
        }
    }
}

pub trait ExpressionState:
    Serialize
    + Clone
    + DeserializeOwned
    + Debug
    + Encode
    + for<'a> Decode<GammaLoopContextContainer<'a>>
    + Default
{
    fn forget_type(data: SymbolicExpression<Self>) -> PythonState;

    fn new(expression: Atom) -> Result<SymbolicExpression<Self>> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        Ok(SymbolicExpression::from_tensor(
            SymbolicTensor::infer_indexed(cooking.try_cook(expression.as_view())?)?,
        ))
    }

    fn new_color(expression: Atom) -> Result<SymbolicExpression<Self>> {
        Self::new(expression)
    }

    fn get_expression(
        num: &mut PythonState,
    ) -> Result<SymbolicExpression<Self>, NumeratorStateError>;
}

impl<E: ExpressionState> TypedNumeratorState for SymbolicExpression<E> {
    fn apply<F, S: TypedNumeratorState>(
        num: &mut Numerator<PythonState>,
        mut f: F,
    ) -> Result<(), NumeratorStateError>
    where
        F: FnMut(Numerator<Self>) -> Numerator<S>,
    {
        let s = Self::try_from(&mut num.state)?;
        *num = f(Numerator { state: s }).forget_type();
        Ok(())
    }
}

impl<E: ExpressionState> TryFrom<&mut PythonState> for SymbolicExpression<E> {
    type Error = NumeratorStateError;

    fn try_from(value: &mut PythonState) -> std::result::Result<Self, Self::Error> {
        let a = E::get_expression(value)?;
        Ok(a)
    }
}

impl<E: ExpressionState> TryFrom<PythonState> for SymbolicExpression<E> {
    type Error = NumeratorStateError;

    fn try_from(mut value: PythonState) -> std::result::Result<Self, Self::Error> {
        let a = E::get_expression(&mut value)?;
        Ok(a)
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, Encode, Decode, Default)]
pub struct Local {}
pub type AppliedFeynmanRule = SymbolicExpression<Local>;

impl ExpressionState for Local {
    fn forget_type(data: SymbolicExpression<Self>) -> PythonState {
        PythonState::AppliedFeynmanRule(Some(data))
    }

    fn get_expression(
        num: &mut PythonState,
    ) -> Result<SymbolicExpression<Self>, NumeratorStateError> {
        if let PythonState::AppliedFeynmanRule(s) = num {
            if let Some(s) = s.take() {
                Ok(s)
            } else {
                Err(NumeratorStateError::NoneVariant)
            }
        } else {
            Err(NumeratorStateError::NotAppliedFeynmanRule)
        }
    }
}

#[derive(Debug, Copy, Clone, Serialize, Deserialize, Encode, Decode, Default)]
pub struct NonLocal {}
pub type Global = SymbolicExpression<NonLocal>;

impl ExpressionState for NonLocal {
    fn forget_type(data: SymbolicExpression<Self>) -> PythonState {
        PythonState::Global(Some(data))
    }

    fn get_expression(
        num: &mut PythonState,
    ) -> Result<SymbolicExpression<Self>, NumeratorStateError> {
        if let PythonState::Global(s) = num {
            if let Some(s) = s.take() {
                Ok(s)
            } else {
                Err(NumeratorStateError::NoneVariant)
            }
        } else {
            Err(NumeratorStateError::NotGlobal)
        }
    }
}

impl Numerator<Global> {
    #[instrument(skip(self))]
    pub(crate) fn color_simplify(self) -> Result<Numerator<ColorSimplified>> {
        // debug!("Color simplifying global numerator");
        // let mut fully_simplified = true;

        let state = ColorSimplified {
            expr: {
                self.state
                    .expr
                    .simplify_algebra(&AlgebraSettings {
                        color: Some(ColorSimplifySettings::default()),
                        // Color prerequisites must not distribute fermion numerators
                        // or collect Dirac chains before local Taylor operations.
                        contract: AlgebraContraction::None,
                        ..Default::default()
                    })?
                    .contract(ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        expand: false,
                        ..Default::default()
                    })?
            },
            state: Color::Fully,
        };
        // debug!("Color simplified numerator:{}", state.expr);
        Ok(Numerator { state })
    }
}

#[derive(Debug, Copy, Clone, Serialize, Deserialize, Encode, Decode, Default)]
pub enum Color {
    #[default]
    Fully,
    Partially,
}
pub type ColorSimplified = SymbolicExpression<Color>;

impl ExpressionState for Color {
    fn forget_type(data: SymbolicExpression<Self>) -> PythonState {
        PythonState::ColorSimplified(Some(data))
    }

    fn get_expression(
        num: &mut PythonState,
    ) -> Result<SymbolicExpression<Self>, NumeratorStateError> {
        if let PythonState::ColorSimplified(s) = num {
            if let Some(s) = s.take() {
                Ok(s)
            } else {
                Err(NumeratorStateError::NoneVariant)
            }
        } else {
            Err(NumeratorStateError::NotColorSimplified)
        }
    }
}

// #[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, Default)]
// pub struct Projected {}
// pub type ColorProjected = SymbolicExpression<Projected>;

// impl ExpressionState for Projected {
//     fn forget_type(data: SymbolicExpression<Self>) -> PythonState {
//         PythonState::ColorProjected(Some(data))
//     }

//     fn get_expression(
//         num: &mut PythonState,
//     ) -> Result<SymbolicExpression<Self>, NumeratorStateError> {
//         if let PythonState::ColorProjected(s) = num {
//             if let Some(s) = s.take() {
//                 Ok(s)
//             } else {
//                 Err(NumeratorStateError::NoneVariant)
//             }
//         } else {
//             Err(NumeratorStateError::NotColorProjected)
//         }
//     }
// }

#[derive(Debug, Copy, Clone, Serialize, Deserialize, Encode, Decode, Default)]
pub struct Gamma {}
pub type GammaSimplified = SymbolicExpression<Gamma>;

impl ExpressionState for Gamma {
    fn forget_type(data: SymbolicExpression<Self>) -> PythonState {
        PythonState::GammaSimplified(Some(data))
    }

    fn get_expression(
        num: &mut PythonState,
    ) -> Result<SymbolicExpression<Self>, NumeratorStateError> {
        if let PythonState::GammaSimplified(s) = num {
            if let Some(s) = s.take() {
                Ok(s)
            } else {
                Err(NumeratorStateError::NoneVariant)
            }
        } else {
            Err(NumeratorStateError::NotGammaSymplified)
        }
    }
}

impl<State: ExpressionState> NumeratorState for SymbolicExpression<State> {
    fn export(&self) -> String {
        self.get_single_atom().unwrap().to_canonical_string()
    }

    fn forget_type(self) -> PythonState {
        State::forget_type(self)
    }

    fn update_model(&mut self, _model: &Model) -> Result<()> {
        Err(eyre!("Only an expression, nothing to update"))
    }
}

impl Numerator<AppliedFeynmanRule> {
    #[allow(clippy::wrong_self_convention)]
    pub(crate) fn to_d_dim(mut self, dim: impl Into<Dimension>) -> Result<Self> {
        self.state.expr = self.state.expr.with_lorentz_dimension(dim.into())?;
        Ok(self)
    }

    #[instrument(skip(self), fields(expr=%self.state.expr.expression().to_ordered_simple()))]
    pub(crate) fn color_simplify(self) -> Result<Numerator<ColorSimplified>> {
        // debug!("Color simplifying global numerator");
        // let mut fully_simplified = true;

        let state = ColorSimplified {
            expr: {
                self.state
                    .expr
                    .simplify_algebra(&AlgebraSettings {
                        color: Some(ColorSimplifySettings::default()),
                        // Color prerequisites must not distribute fermion numerators
                        // or collect Dirac chains before local Taylor operations.
                        contract: AlgebraContraction::None,
                        ..Default::default()
                    })?
                    .contract(ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        expand: false,
                        ..Default::default()
                    })?
            },
            state: Color::Fully,
        };
        debug!(
            "Color simplified numerator:{}",
            state.expr.expression().to_ordered_simple()
        );
        Ok(Numerator { state })
    }
}

// #[derive(Debug, Error)]
// pub enum ColorError {
//     #[error("Not fully simplified: {0}")]
//     NotFully(Atom),
// }

impl Numerator<ColorSimplified> {
    pub(crate) fn gamma_simplify(self) -> Result<Numerator<GammaSimplified>> {
        debug!("Gamma simplifying color symplified numerator");
        let expr = self
            .state
            .expr
            .simplify_algebra(&idenso::tensor::AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })?
            .contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })?;
        crate::debug_tags!(#generation, #inspect, #dump;
            stage = "numerator_after_simplify_gamma",
            log.after_gamma = expr.expression(),
            "Numerator after gamma simplification"
        );

        Ok(Numerator {
            state: GammaSimplified {
                expr,
                state: Default::default(),
            },
        })
    }
}

#[cfg(test)]
mod typed_expression_tests {
    use super::*;
    use crate::initialisation::test_initialise;
    use idenso::bis;
    use idenso::dirac::AGS;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::{g, mink, p, q};

    #[test]
    fn color_stage_preserves_factorized_fermion_numerators() {
        test_initialise().unwrap();
        let [i, j, k, l] = [91, 92, 93, 94].map(|index| bis!(4, Atom::num(index)));
        let [mu, nu] = [95, 96].map(|index| mink!(4, Atom::num(index)));
        let mass = Atom::var(symbol!("color_stage_fermion_mass"));
        let expression = (&mass * g!(&i, &j) + function!(AGS.gamma, &j, &i, p!(mink!(4))))
            * (&mass * g!(&k, &l) + function!(AGS.gamma, &l, &k, q!(mink!(4))))
            * function!(AGS.gamma, &i, &l, &mu)
            * function!(AGS.gamma, &k, &j, &nu);
        let local = Numerator {
            state: AppliedFeynmanRule::new(expression.clone()).unwrap(),
        }
        .color_simplify()
        .unwrap();
        let global = Numerator {
            state: Global::new(expression).unwrap(),
        }
        .color_simplify()
        .unwrap();
        for result in [local, global] {
            assert!(
                !result
                    .state
                    .expr
                    .expression()
                    .contains_symbol(SPENSO_TAG.trace),
                "the color stage must leave Dirac collection to the gamma stage",
            );
            let AtomView::Mul(product) = result.state.expr.expression().as_view() else {
                panic!("the color stage must retain the fermion numerator product");
            };
            assert_eq!(
                product
                    .iter()
                    .filter(|factor| matches!(factor, AtomView::Add(_)))
                    .count(),
                2,
                "the two propagator numerators must remain independent factors",
            );
        }
    }

    #[test]
    fn admitted_numerator_keeps_its_interface_through_color_and_gamma_stages() {
        let input = function!(
            spenso::tensor_symbol!("gammalooprs::typed_numerator_vector"),
            spenso::mink!(4, 81)
        );
        let admitted = AppliedFeynmanRule::new(input.clone()).unwrap();
        assert_eq!(admitted.expr.rank(), 1);
        assert_eq!(admitted.get_single_atom().unwrap(), input);
        let expected = admitted.expr.clone();
        let simplified = Numerator { state: admitted }
            .color_simplify()
            .unwrap()
            .gamma_simplify()
            .unwrap();
        assert!(simplified.state.expr.same_value(&expected));
    }

    #[test]
    fn numerator_admission_requires_indexed_external_ports_but_keeps_closed_compact_dots() {
        let head = spenso::vector_symbol!("gammalooprs::indexed_admission_vector");
        let compact = function!(head, spenso::mink!(4));
        assert!(AppliedFeynmanRule::new(compact.clone()).is_err());
        let closed = AppliedFeynmanRule::new(spenso::dot!(&compact, &compact)).unwrap();
        assert!(closed.expr.is_scalar());
        let explicit = AppliedFeynmanRule::new(function!(head, spenso::mink!(4, 87))).unwrap();
        assert_eq!(explicit.expr.rank(), 1);
        let zero = explicit.expr.with_checked_expression(Atom::Zero).unwrap();
        assert!(zero.is_zero());
        assert_eq!(zero.structure(), explicit.expr.structure());
    }

    #[test]
    fn zero_numerator_retains_open_tensor_rank_across_symbolic_states() {
        let vector = AppliedFeynmanRule::new(function!(
            spenso::tensor_symbol!("gammalooprs::typed_zero_numerator_vector"),
            spenso::mink!(4, 83)
        ))
        .unwrap();
        let zero = vector.expr.with_algebra_result(Atom::Zero).unwrap();
        let expected = zero.structure().clone();
        let simplified = Numerator {
            state: AppliedFeynmanRule::from_tensor(zero),
        }
        .to_d_dim(GS.dim)
        .unwrap()
        .color_simplify()
        .unwrap()
        .gamma_simplify()
        .unwrap();
        assert!(simplified.state.expr.is_zero());
        assert_eq!(simplified.state.expr.rank(), 1);
        assert_ne!(simplified.state.expr.structure(), &expected);
        assert_eq!(simplified.state.expr.structure().canonical().order(), 1);
    }
}

pub type Gloopoly =
    symbolica::poly::polynomial::MultivariatePolynomial<symbolica::domains::atom::AtomField, u8>;

#[derive(Debug, Clone)]
// #[trait_decode(trait = symbolica::state::HasStateMap)]
pub struct PolySplit {
    pub colorless: DataTensor<Gloopoly, ShadowedStructure<Aind>>,
    pub var_map: Arc<Vec<PolyVariable>>,
    pub energies: Vec<usize>,
    pub color: ParamTensor<ShadowedStructure<Aind>>,
    pub colorsimplified: Color,
}

impl Encode for PolySplit {
    fn encode<E: bincode::enc::Encoder>(
        &self,
        _encoder: &mut E,
    ) -> std::result::Result<(), bincode::error::EncodeError> {
        todo!()
    }
}

impl PolySplit {
    pub(crate) fn from_color_out(
        _color_simplified: Numerator<ColorSimplified>,
    ) -> DataTensor<Atom> {
        disable!(

        let colorless_parsed = color_simplified
            .state
            .colorless
            .map_data(|a| {
                let mut net =
                    TensorNetwork::<MixedTensor<f64, AtomStructure>, Atom>::try_from(
                        a.as_view(),
                    )
                    .unwrap();
                net.contract().unwrap();
                net.to_fully_parametric()
                    .result_tensor_smart()
                    .unwrap()
                    .tensor
                    .map_structure(OrderedStructure::from)
            })
            .flatten(&Atom::num(0))
            .unwrap();

        colorless_parsed
        );
        todo!()
    }

    fn to_shadowed_poly_impl(
        poly: &Gloopoly,
        workspace: &Workspace,
        reps: Arc<Mutex<Vec<Atom>>>,
    ) -> Atom {
        if poly.is_zero() {
            return Atom::num(0);
        }

        let mut add = Atom::num(0);
        let coef = symbol!("coef");
        let shift = reps.as_ref().lock().unwrap().len();

        let mut mul_h;
        let mut var_h = workspace.new_atom();
        let mut num_h = workspace.new_atom();
        let mut pow_h = workspace.new_atom();

        for (i, monomial) in poly.into_iter().enumerate() {
            mul_h = Atom::num(1);
            for (var_id, &pow) in poly.variables().iter().zip(monomial.exponents) {
                if pow > 0 {
                    match var_id {
                        PolyVariable::Symbol(v) => {
                            var_h.to_var(*v);
                        }
                        PolyVariable::Temporary(_) => {
                            unreachable!("Temporary variable in expression")
                        }
                        PolyVariable::Function(_, a) | PolyVariable::Power(a) => {
                            var_h.set_from_view(&a.as_view());
                        }
                    }

                    if pow > 0 {
                        num_h.to_num(pow as i64);
                        pow_h.to_pow(var_h.as_view(), num_h.as_view());
                        mul_h *= pow_h.as_view();
                    } else {
                        mul_h *= var_h.as_view();
                    }
                }
            }

            reps.lock()
                .as_mut()
                .unwrap()
                .push(monomial.coefficient.clone());

            mul_h *= function!(coef, Atom::num((i + shift) as i64));
            add += mul_h.as_view();
        }

        add
    }
    fn shadow_poly(poly: Gloopoly, reps: Arc<Mutex<Vec<Atom>>>) -> Atom {
        Workspace::get_local().with(|ws| Self::to_shadowed_poly_impl(&poly, ws, reps))
    }

    pub(crate) fn optimize(self) -> PolyContracted {
        let reps = Arc::new(Mutex::new(Vec::new()));

        let colorless = self
            .colorless
            .map_data(|a| Self::shadow_poly(a, reps.clone()));

        let out = match self.colorsimplified {
            Color::Fully => ParamTensor::composite(colorless)
                .contract(&self.color)
                .unwrap(),
            Color::Partially => {
                warn!(
                    "Not fully color-simplified, taking the colorless part associated to {}",
                    self.color.get_owned_linear(FlatIndex::from(0)).unwrap()
                );
                ParamTensor::new_scalar(colorless.get_owned_linear(FlatIndex::from(0)).unwrap())
            }
        };

        let reps = Arc::try_unwrap(reps).unwrap().into_inner().unwrap();

        PolyContracted {
            tensor: out,
            coef_map: reps,
        }
    }
}

impl Numerator<PolySplit> {
    pub(crate) fn contract(self) -> Result<Numerator<PolyContracted>> {
        match self.validate_squared_energies_impl() {
            Err(_) => {
                debug!("Trying to contract polynomial");
                let state = self.state.optimize();
                debug!("PolyContracted: {}", state.tensor);
                Ok(Numerator { state })
            }
            Ok(r) => Err(eyre!("has higher powers here: {}", r)),
        }
    }

    fn validate_squared_energies_impl(
        &self,
    ) -> Result<DataTensor<ExpandedIndex, ShadowedStructure<Aind>>, ()> {
        self.state.colorless.map_data_ref_result(|p| {
            let mut square: Result<Vec<usize>, ()> = Err(());
            for (i, &e) in p.exponents.iter().enumerate() {
                if e > 1 {
                    if let Ok(sq) = &mut square {
                        sq.push(i);
                    } else {
                        square = Ok(vec![i]);
                    }
                }
            }
            square.map(ExpandedIndex::from)
        })
    }

    pub(crate) fn validate_squared_energies(&self) -> bool {
        self.validate_squared_energies_impl().is_err()
    }
}

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
pub struct PolyContracted {
    pub tensor: ParamTensor<ShadowedStructure<Aind>>,
    pub coef_map: Vec<Atom>,
}

impl Numerator<PolyContracted> {
    #[allow(clippy::wrong_self_convention)]
    pub(crate) fn to_contracted(self) -> Numerator<Contracted> {
        let coefs: Vec<_> = (0..self.state.coef_map.len())
            .map(|i| function!(GS.coeff, Atom::num(i as i64)).to_pattern())
            .collect();

        let coefs_reps: Vec<_> = self.state.coef_map.iter().map(|a| a.to_pattern()).collect();

        let reps: Vec<_> = coefs
            .into_iter()
            .zip(coefs_reps)
            .map(|(p, rhs)| Replacement::new(p, rhs))
            .collect();

        Numerator {
            state: Contracted {
                tensor: self.state.tensor.replace_multiple(&reps),
            },
        }
    }

    fn generate_fn_map(&self) -> FunctionMap {
        let mut fn_map = FunctionMap::new();

        for (v, k) in self.state.coef_map.clone().iter().enumerate() {
            fn_map
                .add_tagged_function::<Symbol>(
                    GS.coeff,
                    vec![Atom::num(v as i64)],
                    vec![],
                    k.clone(),
                )
                .unwrap();
        }

        Numerator::<Contracted>::add_consts_to_fn_map(&mut fn_map);
        fn_map
    }
}

impl NumeratorState for PolyContracted {
    fn export(&self) -> String {
        self.tensor.to_string()
    }
    fn forget_type(self) -> PythonState {
        PythonState::PolyContracted(Some(self))
    }

    fn update_model(&mut self, _model: &Model) -> Result<()> {
        Err(eyre!(
            "Only applied feynman rule, simplified color, gamma, parsed into network and contracted, nothing to update"
        ))
    }
}

impl PolyContracted {}

impl GammaSimplified {
    pub(crate) fn parse(self) -> Network {
        let lib = DummyLibrary::<ParamTensor<ShadowedStructure<Aind>>, _>::new();
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let (net, layout) = self
            .expr
            .into_network(
                &lib,
                &spenso::network::library::panicing::ErroringLibrary::<Symbol>::new(),
                &ParseSettings::default(),
                Some(&cooking),
            )
            .unwrap()
            .into_parts();

        // println!("net scalar{}", net.scalar.as_ref().unwrap());
        Network { net, layout }
    }

    // pub(crate) fn parse_only_colorless(self) -> Network {
    //     let lib = DummyLibrary::<(), _>::new();
    //     let net = ParsingNet::try_from_view(
    //         self.colorless
    //             .clone()
    //             .scalar()
    //             .ok_or(NumeratorStateError::Any(eyre!("not a scalar")))
    //             .unwrap()
    //             .as_view(),
    //         &lib,
    //     )
    //     .unwrap();

    //     // println!("net scalar{}", net.scalar.as_ref().unwrap());
    //     Network { net }
    // }
}

impl Numerator<GammaSimplified> {
    pub(crate) fn parse(self) -> Result<Numerator<Network>> {
        // debug!("GammaSymplified numerator: {}", self.export());
        debug!("Parsing gamma simplified numerator into tensor network");
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let (net, layout) = self
            .state
            .expr
            .into_network(
                TENSORLIB.read().unwrap().deref(),
                &spenso::network::library::panicing::ErroringLibrary::<Symbol>::new(),
                &ParseSettings::default(),
                Some(&cooking),
            )?
            .into_parts();
        Ok(Numerator {
            state: Network { net, layout },
        })
    }

    // pub(crate) fn parse_only_colorless(self) -> Numerator<Network> {
    //     debug!("Parsing only colorless gamma simplified numerator into tensor network");
    //     Numerator {
    //         state: self.state.parse_only_colorless(),
    //     }
    // }
}

pub type ParsingNet = spenso::network::Network<
    NetworkStore<ParamTensor<ShadowedStructure<Aind>>, Atom>,
    ExplicitKey<Aind>,
    Symbol,
    Aind,
>;

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
pub struct Network {
    // #[bincode(with_serde
    pub net: ParsingNet,
    /// Map canonical component axes to the numerator's declared logical axes.
    pub layout: CanonicalLayout,
}

impl TryFrom<PythonState> for Network {
    type Error = NumeratorStateError;

    fn try_from(value: PythonState) -> std::result::Result<Self, Self::Error> {
        match value {
            PythonState::Network(s) => {
                if let Some(s) = s {
                    Ok(s)
                } else {
                    Err(NumeratorStateError::NoneVariant)
                }
            }
            _ => Err(NumeratorStateError::NotNetwork),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct ContractionSettings {
    n_steps: Option<usize>,
    mode: ExecutionMode,
}

impl From<()> for ContractionSettings {
    fn from(_: ()) -> Self {
        Self {
            n_steps: None,
            mode: ExecutionMode::All,
        }
    }
}

impl Default for ContractionSettings {
    fn default() -> Self {
        Self {
            n_steps: None,
            mode: ExecutionMode::All,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum ExecutionMode {
    Single,
    Scalar,
    All,
}

impl Network {
    pub(crate) fn parse_impl(expr: AtomView) -> Self {
        let lib = DummyLibrary::<ParamTensor<ShadowedStructure<Aind>>, _>::new();
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let (net, layout) = AppliedFeynmanRule::new(expr.to_owned())
            .unwrap()
            .expr
            .into_network(
                &lib,
                &spenso::network::library::panicing::ErroringLibrary::<Symbol>::new(),
                &ParseSettings::default(),
                Some(&cooking),
            )
            .unwrap()
            .into_parts();

        // println!("net scalar{}", net.scalar.as_ref().unwrap());
        Network { net, layout }
    }

    pub(crate) fn contract(&mut self, settings: impl Into<ContractionSettings>) -> Result<()> {
        let lib = TENSORLIB.read().unwrap();
        let fnlib = FUN_LIB.deref();
        let settings = settings.into();
        debug!(
            "Contracting network:{} with settings: {:#?}",
            self.net.dot(),
            settings
        );
        if let Some(n) = settings.n_steps {
            for _ in 0..n {
                match settings.mode {
                    ExecutionMode::All => self
                        .net
                        .execute::<Steps<1>, MinResultRank, _, _, _>(lib.deref(), fnlib)?,
                    ExecutionMode::Scalar => self
                        .net
                        .execute::<Steps<1>, ContractScalars, _, _, _>(lib.deref(), fnlib)?,
                    ExecutionMode::Single => self
                        .net
                        .execute::<Steps<1>, SingleSmallestDegree<false>, _, _, _>(
                            lib.deref(),
                            fnlib,
                        )?,
                }
            }
        } else {
            match settings.mode {
                ExecutionMode::All => {
                    self.net
                        .execute::<Sequential, MinResultRank, _, _, _>(lib.deref(), fnlib)?;
                }
                ExecutionMode::Scalar => {
                    self.net
                        .execute::<Sequential, ContractScalars, _, _, _>(lib.deref(), fnlib)?;
                }
                ExecutionMode::Single => {
                    self.net
                        .execute::<Sequential, SingleSmallestDegree<false>, _, _, _>(
                            lib.deref(),
                            fnlib,
                        )?;
                }
            }
        }
        Ok(())
    }
}

impl NumeratorState for Network {
    fn export(&self) -> String {
        " self.expression.to_string()".to_string()
    }

    fn forget_type(self) -> PythonState {
        PythonState::Network(Some(self))
    }

    fn update_model(&mut self, _model: &Model) -> Result<()> {
        Err(eyre!(
            "Only applied feynman rule, simplified color, gamma and parsed into network, nothing to update"
        ))
    }
}

impl TypedNumeratorState for Network {
    fn apply<F, S: TypedNumeratorState>(
        num: &mut Numerator<PythonState>,
        mut f: F,
    ) -> Result<(), NumeratorStateError>
    where
        F: FnMut(Numerator<Self>) -> Numerator<S>,
    {
        if let PythonState::Network(s) = &mut num.state {
            if let Some(s) = s.take() {
                *num = f(Numerator { state: s }).forget_type();
                return Ok(());
            } else {
                return Err(NumeratorStateError::NoneVariant);
            }
        }
        Err(NumeratorStateError::NotNetwork)
    }
}

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
pub struct Contracted {
    pub tensor: ParamTensor<ShadowedStructure<Aind>>,
}

impl TryFrom<PythonState> for Contracted {
    type Error = NumeratorStateError;

    fn try_from(value: PythonState) -> std::result::Result<Self, Self::Error> {
        match value {
            PythonState::Contracted(s) => {
                if let Some(s) = s {
                    Ok(s)
                } else {
                    Err(NumeratorStateError::NoneVariant)
                }
            }
            _ => Err(NumeratorStateError::NotContracted),
        }
    }
}

impl Contracted {
    pub(crate) fn one() -> Self {
        Contracted {
            tensor: ParamTensor::new_scalar(Atom::one()),
        }
    }

    pub(crate) fn zero() -> Self {
        Contracted {
            tensor: ParamTensor::new_scalar(Atom::Zero),
        }
    }

    pub(crate) fn generate_kinematic_params_impl(
        n_edges: usize,
        pol_data: Vec<(String, i64, usize)>,
    ) -> Vec<Atom> {
        fn atoms_for_pol(name: String, num: i64, size: usize) -> Vec<Atom> {
            let mut data = vec![];
            for index in 0..size {
                let e = FunctionBuilder::new(symbol!(&name));
                data.push(
                    e.add_arg(Atom::num(num))
                        .add_arg(parse!(&format!("cind({})", index)))
                        .finish(),
                );
            }
            data
        }
        let mut params: Vec<Atom> = vec![];

        let mut pols = Vec::new();

        for i in 0..n_edges {
            let named_structure: NamedStructure<String> =
                NamedStructure::from_iter([Lorentz {}.new_slot(4, i)], "Q".into(), Some(i))
                    .into_canonical();
            params.extend(
                named_structure
                    .to_shell()
                    .expanded_shadow()
                    .unwrap()
                    .data
                    .clone(),
            );
        }

        for (name, num, size) in pol_data {
            pols.extend(atoms_for_pol(name, num, size));
        }

        params.extend(pols);
        params.push(Atom::i());

        params
    }
}

impl NumeratorState for Contracted {
    fn export(&self) -> String {
        self.tensor.to_string()
    }
    fn forget_type(self) -> PythonState {
        PythonState::Contracted(Some(self))
    }

    fn update_model(&mut self, _model: &Model) -> Result<()> {
        Err(eyre!(
            "Only applied feynman rule, simplified color, gamma, parsed into network and contracted, nothing to update"
        ))
    }
}

impl TypedNumeratorState for Contracted {
    fn apply<F, S: TypedNumeratorState>(
        num: &mut Numerator<PythonState>,
        mut f: F,
    ) -> Result<(), NumeratorStateError>
    where
        F: FnMut(Numerator<Self>) -> Numerator<S>,
    {
        if let PythonState::Contracted(s) = &mut num.state {
            if let Some(s) = s.take() {
                *num = f(Numerator { state: s }).forget_type();
                return Ok(());
            } else {
                return Err(NumeratorStateError::NoneVariant);
            }
        }
        Err(NumeratorStateError::NotContracted)
    }
}

impl Numerator<Contracted> {
    fn generate_fn_map(&self) -> FunctionMap {
        let mut map = FunctionMap::new();
        Numerator::<Contracted>::add_consts_to_fn_map(&mut map);
        map
    }
    // #[allow(clippy::too_many_arguments)]
    // pub(crate) fn generate_evaluators_from_params(
    //     self,
    //     n_edges: usize,
    //     name: &str,
    //     model_params_start: usize,
    //     params: &[Atom],
    //     double_param_values: Vec<Complex<F<f64>>>,
    //     quad_param_values: Vec<Complex<F<f128>>>,
    //     extra_info: &ExtraInfo,
    //     export_settings: &GenerationSettings,
    // ) -> Numerator<Evaluators> {
    //     let o = &export_settings.numerator_settings.eval_settings;
    //     let owned_fn_map = self.generate_fn_map();

    //     let inline_asm = export_settings.compile.inline_asm();
    //     let compile_options = export_settings
    //         .compile
    //         .to_symbolica_compile_options();

    //     let eval_settings = NumeratorEvaluatorSettings {
    //         options: o,
    //         inline_asm,
    //         compile_options,
    //     };

    //     let fn_map: FunctionMap = owned_fn_map;
    //     let single = self.state.evaluator(
    //         extra_info.path.clone(),
    //         name,
    //         &eval_settings,
    //         params,
    //         &fn_map,
    //     );

    //     match o {
    //         NumeratorEvaluatorOptions::Joint(_) => Numerator {
    //             state: Evaluators {
    //                 orientated: Some(single.orientated_joint_impl(
    //                     n_edges,
    //                     name,
    //                     params,
    //                     extra_info,
    //                     &eval_settings,
    //                     &fn_map,
    //                 )),
    //                 single,
    //                 choice: SingleOrCombined::Combined,
    //                 orientations: extra_info.orientations.clone(),
    //                 quad_param_values,
    //                 double_param_values,
    //                 model_params_start,
    //                 emr_len: n_edges,
    //                 fn_map,
    //             },
    //         },
    //         NumeratorEvaluatorOptions::Iterative(IterativeOptions {
    //             iterations,
    //             n_cores,
    //             verbose,
    //             ..
    //         }) => Numerator {
    //             state: Evaluators {
    //                 orientated: Some(single.orientated_iterative_impl(
    //                     n_edges,
    //                     name,
    //                     params,
    //                     extra_info,
    //                     &eval_settings,
    //                     *iterations,
    //                     *n_cores,
    //                     *verbose,
    //                     &fn_map,
    //                 )),
    //                 single,
    //                 choice: SingleOrCombined::Combined,
    //                 orientations: extra_info.orientations.clone(),
    //                 quad_param_values,
    //                 double_param_values,
    //                 model_params_start,
    //                 emr_len: n_edges,
    //                 fn_map,
    //             },
    //         },
    //         _ => Numerator {
    //             state: Evaluators {
    //                 orientated: None,
    //                 single,
    //                 choice: SingleOrCombined::Single,
    //                 orientations: extra_info.orientations.clone(),
    //                 quad_param_values,
    //                 double_param_values,
    //                 model_params_start,
    //                 emr_len: n_edges,
    //                 fn_map,
    //             },
    //         },
    //     }
    // }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq)]
pub struct IterativeOptions {
    pub eval_options: EvaluatorOptions,
    pub iterations: usize,
    pub n_cores: usize,
    pub verbose: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq)]
pub enum NumeratorParseMode {
    Polynomial,
    Direct,
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq)]
#[serde(tag = "type")]
pub enum NumeratorEvaluatorOptions {
    #[serde(rename = "Single")]
    Single(EvaluatorOptions),
    #[serde(rename = "Joint")]
    Joint(EvaluatorOptions),
    #[serde(rename = "Iterative")]
    Iterative(IterativeOptions),
}

#[derive(Clone)]
pub struct NumeratorEvaluatorSettings<'a> {
    pub options: &'a NumeratorEvaluatorOptions,
    pub inline_asm: InlineASM,
    pub compile_options: CompileOptions,
}

impl Default for NumeratorEvaluatorOptions {
    fn default() -> Self {
        NumeratorEvaluatorOptions::Single(EvaluatorOptions::default())
    }
}

impl NumeratorEvaluatorOptions {
    pub(crate) fn compile_options(&self) -> NumeratorCompileOptions {
        match self {
            NumeratorEvaluatorOptions::Single(options) => options.compile_options,
            NumeratorEvaluatorOptions::Joint(options) => options.compile_options,
            NumeratorEvaluatorOptions::Iterative(options) => options.eval_options.compile_options,
        }
    }

    pub(crate) fn cpe_rounds(&self) -> Option<usize> {
        match self {
            NumeratorEvaluatorOptions::Single(options) => options.cpe_rounds,
            NumeratorEvaluatorOptions::Joint(options) => options.cpe_rounds,
            NumeratorEvaluatorOptions::Iterative(options) => options.eval_options.cpe_rounds,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Copy, PartialEq, Eq, Hash, Encode, Decode)]
pub struct EvaluatorOptions {
    pub cpe_rounds: Option<usize>,
    pub compile_options: NumeratorCompileOptions,
}

impl Default for EvaluatorOptions {
    fn default() -> Self {
        EvaluatorOptions {
            cpe_rounds: Some(1),
            compile_options: NumeratorCompileOptions::Compiled,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Copy, PartialEq, Eq, Hash, Encode, Decode)]
#[serde(tag = "subtype")]
pub enum NumeratorCompileOptions {
    #[serde(rename = "Compiled")]
    Compiled,
    #[serde(rename = "NotCompiled")]
    NotCompiled,
}

impl NumeratorCompileOptions {
    pub(crate) fn compile(&self) -> bool {
        matches!(self, NumeratorCompileOptions::Compiled)
    }
}

#[derive(Error, Debug)]
pub enum NumeratorStateError {
    #[error("Not UnInit")]
    NotUnit,
    #[error("Not AppliedFeynmanRule")]
    NotAppliedFeynmanRule,
    #[error("Not ColorProjected")]
    NotColorProjected,
    #[error("Not Global")]
    NotGlobal,
    #[error("Not ColorSimplified")]
    NotColorSimplified,
    #[error("Not GammaSymplified")]
    NotGammaSymplified,
    #[error("Not Network")]
    NotNetwork,
    #[error("Not Contracted")]
    NotContracted,
    #[error("Not Evaluators")]
    NotEvaluators,
    #[error("None variant")]
    NoneVariant,
    #[error("Expanded")]
    Expanded,
    #[error("Any")]
    Any(#[from] eyre::Report),
}

#[derive(Debug, Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
#[allow(clippy::large_enum_variant)]
pub enum PythonState {
    UnInit(Option<UnInit>),
    Global(Option<Global>),
    AppliedFeynmanRule(Option<AppliedFeynmanRule>),
    ColorSimplified(Option<ColorSimplified>),
    // ColorProjected(Option<ColorProjected>),
    GammaSimplified(Option<GammaSimplified>),
    Network(Option<Network>),
    Contracted(Option<Contracted>),
    PolyContracted(Option<PolyContracted>),
}

impl Default for PythonState {
    fn default() -> Self {
        PythonState::UnInit(Some(UnInit))
    }
}

impl NumeratorState for PythonState {
    fn export(&self) -> String {
        match self {
            PythonState::UnInit(state) => {
                if let Some(s) = state {
                    s.export()
                } else {
                    "None".into()
                }
            }
            PythonState::Global(state) => {
                if let Some(s) = state {
                    s.export()
                } else {
                    "None".into()
                }
            }
            PythonState::AppliedFeynmanRule(state) => {
                if let Some(s) = state {
                    s.export()
                } else {
                    "None".into()
                }
            }
            PythonState::ColorSimplified(state) => {
                if let Some(s) = state {
                    s.export()
                } else {
                    "None".into()
                }
            }

            // PythonState::ColorProjected(state) => {
            //     if let Some(s) = state {
            //         s.export()
            //     } else {
            //         "None".into()
            //     }
            // }
            PythonState::GammaSimplified(state) => {
                if let Some(s) = state {
                    s.export()
                } else {
                    "None".into()
                }
            }
            PythonState::Network(state) => {
                if let Some(s) = state {
                    s.export()
                } else {
                    "None".into()
                }
            }
            PythonState::Contracted(state) => {
                if let Some(s) = state {
                    s.export()
                } else {
                    "None".into()
                }
            }
            PythonState::PolyContracted(state) => {
                if let Some(s) = state {
                    s.export()
                } else {
                    "None".into()
                }
            }
        }
    }

    fn forget_type(self) -> PythonState {
        self
    }

    fn update_model(&mut self, model: &Model) -> Result<()> {
        match self {
            PythonState::Global(state) => {
                if let Some(s) = state {
                    s.update_model(model)
                } else {
                    Err(NumeratorStateError::NoneVariant.into())
                }
            }
            PythonState::AppliedFeynmanRule(state) => {
                if let Some(s) = state {
                    s.update_model(model)
                } else {
                    Err(NumeratorStateError::NoneVariant.into())
                }
            }
            PythonState::ColorSimplified(state) => {
                if let Some(s) = state {
                    s.update_model(model)
                } else {
                    Err(NumeratorStateError::NoneVariant.into())
                }
            }
            PythonState::GammaSimplified(state) => {
                if let Some(s) = state {
                    s.update_model(model)
                } else {
                    Err(NumeratorStateError::NoneVariant.into())
                }
            }
            PythonState::Network(state) => {
                if let Some(s) = state {
                    s.update_model(model)
                } else {
                    Err(NumeratorStateError::NoneVariant.into())
                }
            }
            PythonState::Contracted(state) => {
                if let Some(s) = state {
                    s.update_model(model)
                } else {
                    Err(NumeratorStateError::NoneVariant.into())
                }
            }
            PythonState::PolyContracted(state) => {
                if let Some(s) = state {
                    s.update_model(model)
                } else {
                    Err(NumeratorStateError::NoneVariant.into())
                }
            }

            _ => Err(eyre!("No model to update")),
        }
    }
}

impl GetSingleAtom for PythonState {
    fn get_single_atom(&self) -> Result<Atom, NumeratorStateError> {
        match self {
            PythonState::Global(state) => {
                if let Some(s) = state {
                    s.get_single_atom()
                } else {
                    Err(NumeratorStateError::NoneVariant)
                }
            }
            PythonState::AppliedFeynmanRule(state) => {
                if let Some(s) = state {
                    s.get_single_atom()
                } else {
                    Err(NumeratorStateError::NoneVariant)
                }
            }
            PythonState::ColorSimplified(state) => {
                if let Some(s) = state {
                    s.get_single_atom()
                } else {
                    Err(NumeratorStateError::NoneVariant)
                }
            }
            PythonState::GammaSimplified(state) => {
                if let Some(s) = state {
                    s.get_single_atom()
                } else {
                    Err(NumeratorStateError::NoneVariant)
                }
            }
            _ => Err(NumeratorStateError::Expanded),
        }
    }
}
