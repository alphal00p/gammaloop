use eyre::eyre;
use nu_ansi_term::Color::Blue;
use std::collections::HashMap;
#[cfg(test)]
use symbolica::printer::{ColorMode, RenderOptions};
use symbolica::{
    atom::{Atom, AtomOrView, AtomView, Symbol},
    function,
    printer::{PrintFragment, RenderExt},
    symbol,
};

use crate::algebra::algebraic_traits::IsZero;
use crate::{
    network::{
        library::{FunctionLibrary, FunctionLibraryError},
        tags::SPENSO_TAG,
        tags::structured::unscoped_options,
    },
    shadowing::symbolica_utils::SpensoPrintSettings,
    structure::{HasStructure, TensorStructure},
    tensors::{
        data::{DataTensor, SparseOrDense, StorageTensor},
        parametric::{ParamOrConcrete, ParamTensor, to_param::ToParam},
    },
};

impl<T> FunctionLibrary<T, Atom> for SymbolLib<T, super::panicing::ErroringLibrary<Symbol>> {
    type Key = Symbol;

    fn apply(&self, key: &Symbol, tensor: T) -> Result<T, FunctionLibraryError<Symbol>> {
        if let Some(function) = self.functions.get(key) {
            function(tensor)
        } else {
            <super::panicing::ErroringLibrary<Symbol> as FunctionLibrary<T, Atom>>::apply(
                &self._missing,
                key,
                tensor,
            )
        }
    }

    fn apply_scalar(
        &self,
        key: &Symbol,
        scalar: Atom,
    ) -> Result<Atom, FunctionLibraryError<Symbol>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else {
            <super::panicing::ErroringLibrary<Symbol> as FunctionLibrary<T, Atom>>::apply_scalar(
                &self._missing,
                key,
                scalar,
            )
        }
    }
}

pub struct Inbuilts {
    pub conj: Symbol,
}

impl Inbuilts {
    pub fn conj<'a, A: Into<AtomOrView<'a>>>(&self, atom: A) -> Atom {
        let a = atom.into();
        function!(self.conj, a.as_view())
    }
}
crate::symbolica_init_lazy_static! {
    pub static INBUILTS, INBUILTS_INNER: Inbuilts = || Inbuilts {
        conj: symbol!(
            "spenso::conj",
            tag = SPENSO_TAG.broadcast,
            norm = |view, out| {
                if let AtomView::Fun(dind1) = view
                    && dind1.get_nargs() == 1
                {
                    let arg = dind1.iter().next().unwrap();
                    if let AtomView::Fun(arg) = arg
                        && arg.get_nargs() == 1
                        && arg.get_symbol() == symbol!("spenso::conj")
                    {
                        **out = arg.iter().next().unwrap().to_owned();
                    }
                }
            },
            print = |a, ctx| {
                let opt = ctx.options();
                // Other languages have their own syntax for a conjugate.
                if opt.mode.is_symbolica() && opt.style.color_builtin_symbols {
                    let opt = &unscoped_options(opt);
                    let mut fmt = SpensoPrintSettings::highlight(opt, Blue, "conj");
                    if let AtomView::Fun(f) = a {
                        fmt.push('(');
                        let n_args = f.get_nargs();
                        for (i, a) in f.iter().enumerate() {
                            fmt.push_str(&a.render().with(opt).to_string());
                            if i < n_args - 1 {
                                fmt.push(',');
                            }
                        }
                        fmt.push(')');
                    }

                    Some(PrintFragment::raw(fmt))
                } else {
                    None
                }
            }
        ),
    };
}

/// Functions by symbol: those of tensors `T`, which a network applies to components, and those
/// of its scalars `Sc`. `Missing` decides what happens to a function that is not registered.
pub struct SymbolLib<T, Missing, Sc = Atom> {
    #[allow(clippy::type_complexity)]
    pub functions:
        HashMap<Symbol, Box<dyn Fn(T) -> Result<T, FunctionLibraryError<Symbol>> + Send + Sync>>,
    #[allow(clippy::type_complexity)]
    pub scalar_functions:
        HashMap<Symbol, Box<dyn Fn(Sc) -> Result<Sc, FunctionLibraryError<Symbol>> + Send + Sync>>,
    pub _missing: Missing,
}

impl<T, Missing, Sc> SymbolLib<T, Missing, Sc> {
    /// A library without functions, for any scalar type.
    ///
    /// ```rust
    /// use spenso::network::library::FunctionLibrary;
    /// use spenso::network::library::function_lib::{INBUILTS, Panic, SymbolLib};
    /// use spenso::structure::OrderedStructure;
    /// use spenso::structure::representation::Euclidean;
    /// use spenso::tensors::data::DataTensor;
    ///
    /// type Tensor = DataTensor<f64, OrderedStructure<Euclidean>>;
    ///
    /// let mut functions = SymbolLib::<Tensor, Panic, f64>::new(Panic);
    /// assert!(functions.apply_scalar(&INBUILTS.conj, 2.0).is_err());
    /// functions.insert_scalar(INBUILTS.conj, |value| value);
    /// assert_eq!(functions.apply_scalar(&INBUILTS.conj, 2.0).unwrap(), 2.0);
    /// ```
    pub fn new(missing: Missing) -> Self {
        Self {
            functions: HashMap::new(),
            scalar_functions: HashMap::new(),
            _missing: missing,
        }
    }

    pub fn insert<F>(&mut self, key: Symbol, func: F)
    where
        F: Fn(T) -> T + Send + Sync + 'static,
    {
        self.insert_fallible(key, move |tensor| Ok(func(tensor)));
    }

    pub fn insert_fallible<F>(&mut self, key: Symbol, func: F)
    where
        F: Fn(T) -> Result<T, FunctionLibraryError<Symbol>> + Send + Sync + 'static,
    {
        self.functions.insert(key, Box::new(func));
    }

    /// Registers a function of scalars, as in the example of [`Self::new`].
    pub fn insert_scalar<F>(&mut self, key: Symbol, func: F)
    where
        F: Fn(Sc) -> Sc + Send + Sync + 'static,
    {
        self.insert_scalar_fallible(key, move |scalar| Ok(func(scalar)));
    }

    pub fn insert_scalar_fallible<F>(&mut self, key: Symbol, func: F)
    where
        F: Fn(Sc) -> Result<Sc, FunctionLibraryError<Symbol>> + Send + Sync + 'static,
    {
        self.scalar_functions.insert(key, Box::new(func));
    }
}

pub struct Panic;
impl Panic {
    pub fn new_lib<T>() -> SymbolLib<T, Self> {
        SymbolLib::new(Self)
    }
}

impl<S: TensorStructure> FunctionLibrary<ParamTensor<S>, Atom>
    for SymbolLib<ParamTensor<S>, Panic>
{
    type Key = Symbol;

    fn apply(
        &self,
        key: &Self::Key,
        tensor: ParamTensor<S>,
    ) -> Result<ParamTensor<S>, FunctionLibraryError<Symbol>> {
        if let Some(func) = self.functions.get(key) {
            func(tensor)
        } else {
            Err(FunctionLibraryError::NotFound(*key))
        }
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: Atom,
    ) -> eyre::Result<Atom, FunctionLibraryError<Self::Key>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else {
            Ok(function!(*key, scalar))
        }
    }
}

/// Components that are not symbolic have no form for an unknown function, so a tensor or scalar
/// function that is not registered is an error.
impl<D: IsZero + Clone, S: TensorStructure + Clone> FunctionLibrary<DataTensor<D, S>, D>
    for SymbolLib<DataTensor<D, S>, Panic, D>
{
    type Key = Symbol;

    fn apply(
        &self,
        key: &Self::Key,
        tensor: DataTensor<D, S>,
    ) -> Result<DataTensor<D, S>, FunctionLibraryError<Symbol>> {
        let tensor = match self.functions.get(key) {
            Some(function) => function(tensor)?,
            None => return Err(FunctionLibraryError::NotFound(*key)),
        };
        // Sparse contractions skip absent entries. A broadcast that changes
        // their zero value must materialize those components before contraction.
        if let DataTensor::Sparse(sparse) = &tensor
            && !sparse.zero.is_zero()
        {
            Ok(DataTensor::Dense(sparse.to_dense()))
        } else {
            Ok(tensor)
        }
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: D,
    ) -> Result<D, FunctionLibraryError<Self::Key>> {
        match self.scalar_functions.get(key) {
            Some(function) => function(scalar),
            None => Err(FunctionLibraryError::NotFound(*key)),
        }
    }
}

pub struct Wrap;
impl Wrap {
    pub fn new_lib<T>() -> SymbolLib<T, Self> {
        SymbolLib::new(Self)
    }
}
impl<S: TensorStructure + Clone> FunctionLibrary<ParamTensor<S>, Atom>
    for SymbolLib<ParamTensor<S>, Wrap>
{
    type Key = Symbol;

    fn apply(
        &self,
        key: &Self::Key,
        tensor: ParamTensor<S>,
    ) -> Result<ParamTensor<S>, FunctionLibraryError<Symbol>> {
        let tensor = if let Some(func) = self.functions.get(key) {
            func(tensor)?
        } else {
            tensor.map_data_self(|a| function!(*key, a))
        };
        // Sparse contractions skip absent entries. A broadcast that changes
        // their zero value must materialize those components before contraction.
        if matches!(&tensor.tensor, DataTensor::Sparse(sparse) if !sparse.zero.is_zero()) {
            Ok(tensor.to_dense())
        } else {
            Ok(tensor)
        }
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: Atom,
    ) -> eyre::Result<Atom, FunctionLibraryError<Self::Key>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else {
            Ok(function!(*key, scalar))
        }
    }
}

impl<S: TensorStructure + Clone, C: ToParam + HasStructure<Structure = S>>
    FunctionLibrary<ParamOrConcrete<C, S>, Atom> for SymbolLib<C, Wrap>
{
    type Key = Symbol;

    fn apply(
        &self,
        key: &Self::Key,
        tensor: ParamOrConcrete<C, S>,
    ) -> Result<ParamOrConcrete<C, S>, FunctionLibraryError<Symbol>> {
        Ok(match tensor {
            ParamOrConcrete::Concrete(c) => {
                if let Some(func) = self.functions.get(key) {
                    ParamOrConcrete::Concrete(func(c)?)
                } else {
                    ParamOrConcrete::Param(c.to_param().map_data_self(|a| function!(*key, a)))
                }
            }
            ParamOrConcrete::Param(p) => {
                ParamOrConcrete::Param(p.map_data_self(|a| function!(*key, a)))
            }
        })
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: Atom,
    ) -> eyre::Result<Atom, FunctionLibraryError<Self::Key>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else {
            Ok(function!(*key, scalar))
        }
    }
}

pub struct PanicMissingConcrete;
impl PanicMissingConcrete {
    pub fn new_lib<T>() -> SymbolLib<T, Self> {
        SymbolLib::new(Self)
    }
}

impl<S: TensorStructure + Clone, C: ToParam + HasStructure<Structure = S>>
    FunctionLibrary<ParamOrConcrete<C, S>, Atom> for SymbolLib<C, PanicMissingConcrete>
{
    type Key = Symbol;

    fn apply(
        &self,
        key: &Self::Key,
        tensor: ParamOrConcrete<C, S>,
    ) -> Result<ParamOrConcrete<C, S>, FunctionLibraryError<Symbol>> {
        match tensor {
            ParamOrConcrete::Concrete(c) => {
                if let Some(func) = self.functions.get(key) {
                    Ok(ParamOrConcrete::Concrete(func(c)?))
                } else {
                    Err(FunctionLibraryError::Other(eyre!(
                        "no concrete callback registered for broadcast function `{key}`"
                    )))
                }
            }
            ParamOrConcrete::Param(p) => Ok(ParamOrConcrete::Param(
                p.map_data_self(|a| function!(*key, a)),
            )),
        }
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: Atom,
    ) -> eyre::Result<Atom, FunctionLibraryError<Self::Key>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else if symbolica::domains::float::Complex::<f64>::try_from(scalar.as_view()).is_ok() {
            Err(FunctionLibraryError::Other(eyre!(
                "no concrete callback registered for broadcast function `{key}`"
            )))
        } else {
            Ok(function!(*key, scalar))
        }
    }
}

impl<S: TensorStructure + Clone, C: ToParam + HasStructure<Structure = S>>
    FunctionLibrary<ParamOrConcrete<C, S>, Atom> for SymbolLib<C, Panic>
{
    type Key = Symbol;

    fn apply(
        &self,
        key: &Self::Key,
        tensor: ParamOrConcrete<C, S>,
    ) -> Result<ParamOrConcrete<C, S>, FunctionLibraryError<Symbol>> {
        if let Some(func) = self.functions.get(key) {
            if let ParamOrConcrete::Concrete(c) = tensor {
                Ok(ParamOrConcrete::Concrete(func(c)?))
            } else {
                Err(FunctionLibraryError::Other(eyre!(
                    "Cannot map parametric tensor"
                )))
            }
        } else {
            Err(FunctionLibraryError::Other(eyre!(
                "no concrete callback registered for broadcast function `{key}`"
            )))
        }
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: Atom,
    ) -> eyre::Result<Atom, FunctionLibraryError<Self::Key>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else {
            Ok(function!(*key, scalar))
        }
    }
}

impl<S: TensorStructure + Clone, C: ToParam + HasStructure<Structure = S>>
    FunctionLibrary<ParamOrConcrete<C, S>, Atom> for SymbolLib<ParamOrConcrete<C, S>, Wrap>
{
    type Key = Symbol;

    fn apply(
        &self,
        key: &Self::Key,
        tensor: ParamOrConcrete<C, S>,
    ) -> Result<ParamOrConcrete<C, S>, FunctionLibraryError<Symbol>> {
        if let Some(func) = self.functions.get(key) {
            func(tensor)
        } else {
            Ok(ParamOrConcrete::Param(
                match tensor {
                    ParamOrConcrete::Concrete(c) => c.to_param(),
                    ParamOrConcrete::Param(p) => p,
                }
                .map_data_self(|a| function!(*key, a)),
            ))
        }
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: Atom,
    ) -> eyre::Result<Atom, FunctionLibraryError<Self::Key>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else {
            Ok(function!(*key, scalar))
        }
    }
}

impl<S: TensorStructure + Clone, C> FunctionLibrary<ParamOrConcrete<C, S>, Atom>
    for SymbolLib<ParamOrConcrete<C, S>, PanicMissingConcrete>
{
    type Key = Symbol;

    fn apply(
        &self,
        key: &Self::Key,
        tensor: ParamOrConcrete<C, S>,
    ) -> Result<ParamOrConcrete<C, S>, FunctionLibraryError<Symbol>> {
        if let Some(func) = self.functions.get(key) {
            func(tensor)
        } else if let ParamOrConcrete::Param(p) = tensor {
            Ok(ParamOrConcrete::Param(
                p.map_data_self(|a| function!(*key, a)),
            ))
        } else {
            Err(FunctionLibraryError::NotFound(*key))
        }
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: Atom,
    ) -> eyre::Result<Atom, FunctionLibraryError<Self::Key>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else if symbolica::domains::float::Complex::<f64>::try_from(scalar.as_view()).is_ok() {
            Err(FunctionLibraryError::Other(eyre!(
                "no concrete callback registered for broadcast function `{key}`"
            )))
        } else {
            Ok(function!(*key, scalar))
        }
    }
}

impl<S: TensorStructure + Clone, C: ToParam + HasStructure<Structure = S>>
    FunctionLibrary<ParamOrConcrete<C, S>, Atom> for SymbolLib<ParamOrConcrete<C, S>, Panic>
{
    type Key = Symbol;
    fn apply(
        &self,
        key: &Self::Key,
        tensor: ParamOrConcrete<C, S>,
    ) -> Result<ParamOrConcrete<C, S>, FunctionLibraryError<Symbol>> {
        if let Some(func) = self.functions.get(key) {
            func(tensor)
        } else {
            Err(FunctionLibraryError::NotFound(*key))
        }
    }

    fn apply_scalar(
        &self,
        key: &Self::Key,
        scalar: Atom,
    ) -> eyre::Result<Atom, FunctionLibraryError<Self::Key>> {
        if let Some(function) = self.scalar_functions.get(key) {
            function(scalar)
        } else {
            Ok(function!(*key, scalar))
        }
    }
}

#[test]
fn conj_construction() {
    // let a=  symbol!("spenso::conj", tag = SPENSO_TAG.tag);
}

#[test]
fn infallible_function_adapter_preserves_results() {
    let key = symbol!("spenso::test_infallible_function_adapter");
    let mut library = Panic::new_lib();
    library.insert(key, |value: i32| value + 1);

    assert_eq!(library.functions[&key](1).unwrap(), 2);
}

#[test]
fn fallible_function_adapter_preserves_errors() {
    let key = symbol!("spenso::test_fallible_function_adapter");
    let mut library = Panic::new_lib();
    library.insert_fallible(key, |_value: i32| {
        Err(FunctionLibraryError::Other(eyre!("callback failed")))
    });

    assert_eq!(
        library.functions[&key](1).unwrap_err().to_string(),
        "callback failed"
    );
}

#[test]
fn parametric_broadcast_preserves_implicit_components_through_contraction() {
    use symbolica::atom::AtomCore;

    use crate::{
        network::{
            ExecutionResult, Network, SequentialRef, SmallestDegree,
            library::{DummyKey, DummyLibrary},
            store::NetworkStore,
        },
        structure::{
            OrderedStructure,
            representation::{Euclidean, RepName},
        },
        tensors::data::{DenseTensor, SparseTensor},
    };

    type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
    type Net = Network<NetworkStore<Tensor, Atom>, DummyKey, Symbol>;

    let structure = OrderedStructure::new(vec![
        Euclidean {}.new_slot(2, 1),
        Euclidean {}.new_slot(2, 2),
    ])
    .into_canonical();
    let metric = ParamTensor::param(DataTensor::Sparse(SparseTensor {
        elements: [[0, 0], [1, 1]]
            .into_iter()
            .map(|index| (structure.flat_index(index).unwrap(), Atom::num(1)))
            .collect(),
        zero: Atom::Zero,
        structure,
    }));
    let h = crate::broadcast_symbol!("spenso::test_sparse_broadcast_h");
    let mut functions = Wrap::new_lib();
    functions.insert(INBUILTS.conj, |tensor: Tensor| {
        tensor.map_data_self(|atom| atom.conj())
    });
    let mapped = functions.apply(&h, metric.clone()).unwrap();
    assert_eq!(mapped.structure(), metric.structure());
    assert_eq!(mapped.param_type, metric.param_type);
    let conjugated = functions.apply(&INBUILTS.conj, metric.clone()).unwrap();
    assert!(matches!(conjugated.tensor, DataTensor::Sparse(_)));
    assert_eq!(conjugated, metric);

    let ones = |index| {
        let structure =
            OrderedStructure::new(vec![Euclidean {}.new_slot(2, index)]).into_canonical();
        ParamTensor::composite(
            DenseTensor::from_storage_data(vec![Atom::num(1); 2], structure)
                .unwrap()
                .into(),
        )
    };
    let mut net =
        Net::from_tensor(metric).fun(h) * Net::from_tensor(ones(1)) * Net::from_tensor(ones(2));
    net.execute::<SequentialRef, SmallestDegree, _, _, _>(
        &DummyLibrary::<Tensor>::new(),
        &functions,
    )
    .unwrap();
    let ExecutionResult::Val(actual) = net.result_scalar().unwrap() else {
        panic!("expected a scalar contraction of the broadcast metric");
    };
    // Grouped Atom contraction sums each component with one `Atom::sum`, which
    // flattens the identical summands `h(0) + h(1)` instead of factoring them.
    assert_eq!(
        actual.as_ref(),
        &(Atom::num(2) * function!(h, 1) + Atom::num(2) * function!(h, 0))
    );
}

#[test]
fn conjugates_follow_the_color_policy_of_the_terminal() {
    let atom = INBUILTS.conj(Atom::var(symbol!("spenso::test_conj_print")));
    let printed = |options: RenderOptions| atom.render().with(&options).to_string();
    let terminal = RenderOptions::new().hide_all_namespaces(true);
    assert!(terminal.style.color_builtin_symbols);
    assert_eq!(
        printed(terminal.clone().color_mode(ColorMode::Never)),
        "conj(test_conj_print)"
    );
    assert_eq!(
        printed(terminal.color_mode(ColorMode::Always)),
        "\u{1b}[34mconj\u{1b}[0m(test_conj_print)"
    );
    // Other output is left to Symbolica, even when colors are requested.
    for options in [
        RenderOptions::latex(),
        RenderOptions::typst(),
        RenderOptions::mathml(),
        RenderOptions::sympy(),
        RenderOptions::mathematica(),
    ] {
        let plain = printed(options.clone().color_builtin_symbols(false));
        let colored = printed(
            options
                .color_builtin_symbols(true)
                .color_mode(ColorMode::Always),
        );
        assert!(!colored.contains('\u{1b}'), "{colored:?}");
        assert_eq!(colored, plain);
    }
}
