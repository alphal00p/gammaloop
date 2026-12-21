use super::ModuleInit;
use super::expression;
use super::expression::TensorExpression;
use super::tensor_printer::TensorPrinter;
use idenso::color::CS;
use idenso::dirac::AGS;
use idenso::representations::{Bispinor, ColorAdjoint, ColorFundamental, ColorSextet};
use idenso::tensor::inference::InterfaceInference;
use linnet_render_py::PyErrExt;
use pyo3::PyTypeInfo;
use pyo3::exceptions;
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::pybacked::PyBackedStr;
use pyo3::types::{PyAny, PyDict, PyInt, PyTuple};
use spenso::network::library::symbolic::ETS;
use spenso::network::parsing::ShadowedStructure;
use spenso::network::tags;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::{Dimension, DimensionError};
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{
    Euclidean, LibraryRep, Minkowski, RepName, Representation,
};
use spenso::structure::slot::{DualSlotTo, IsAbstractSlot, Slot};
use spenso::structure::{Canonicalized, TensorStructure};
use std::collections::BTreeMap;
use symbolica::api::python::{
    ConvertibleToExpression, PythonExpression, PythonNormalization, PythonPrint, PythonUserData,
    get_namespace,
};
use symbolica::atom::{
    Atom, AtomView, DefaultNamespace, FunctionBuilder, NamespacedSymbol, Symbol, SymbolAttribute,
    SymbolBuilder,
};
use symbolica::symbol;
use symbolica_notation::{DisplayText, MathMlSubset, Notation};

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::*;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::generate::MethodType;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::inventory::submit;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::type_info::{
    MethodInfo, ParameterDefault, ParameterInfo, ParameterKind, PyMethodsInfo,
};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{PyStubType, impl_stub_type};
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;

pub struct ConvertibleToSpensoName(pub SpensoName, pub Vec<Atom>);

impl<'a, 'py> FromPyObject<'a, 'py> for ConvertibleToSpensoName {
    type Error = PyErr;

    fn extract(structure: pyo3::Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if let Ok(structure) = structure.extract::<SpensoName>() {
            Ok(ConvertibleToSpensoName(structure, Vec::new()))
        } else if let Ok(expression) = structure.extract::<PyRef<'_, TensorExpression>>() {
            if !expression.interface().canonical().is_scalar() {
                return Err(PyTypeError::new_err(
                    "a TensorExpression used as a name must have rank zero",
                ));
            }
            let AtomView::Fun(function) = expression.atom().as_view() else {
                return Err(PyTypeError::new_err(
                    "a TensorExpression used as a name must be an atomic tensor call",
                ));
            };
            if !function.get_symbol().has_tag(&SPENSO_TAG.tensor) {
                return Err(PyTypeError::new_err(
                    "a TensorExpression used as a name must be an atomic tensor call",
                ));
            }
            let mut args = Vec::new();
            for argument in function.iter() {
                if Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_ok()
                    || Representation::<LibraryRep>::try_from(argument).is_ok()
                {
                    return Err(PyTypeError::new_err(
                        "a TensorExpression used as a name cannot have structural ports",
                    ));
                }
                args.push(argument.to_owned());
            }
            Ok(ConvertibleToSpensoName(
                SpensoName {
                    name: function.get_symbol(),
                },
                args,
            ))
        } else if let Ok(s) = structure.extract::<String>() {
            Ok(ConvertibleToSpensoName(
                SpensoName::symbol_shorthand(
                    structure.py(),
                    s,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                )?,
                Vec::new(),
            ))
        } else if let Ok(s) = structure.extract::<PythonExpression>() {
            if let AtomView::Var(a) = s.as_view() {
                Ok(ConvertibleToSpensoName(
                    SpensoName {
                        name: a.get_symbol(),
                    },
                    Vec::new(),
                ))
            } else {
                Err(PyTypeError::new_err(
                    "Tensor name cannot be built from non-variable expressions",
                ))
            }
        } else {
            Err(PyTypeError::new_err("Invalid input type for tensor name"))
        }
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for ConvertibleToSpensoName {
    fn type_output() -> pyo3_stub_gen::TypeInfo {
        SpensoName::type_output()
            | String::type_output()
            | PythonExpression::type_output()
            | TensorExpression::type_output()
    }
}
pub enum SpensoSlotOrArgOrRep {
    Slot(SpensoSlot),
    Arg(PythonExpression),
    Rep(SpensoRepresentation),
}

impl<'a, 'py> FromPyObject<'a, 'py> for SpensoSlotOrArgOrRep {
    type Error = PyErr;

    fn extract(structure: pyo3::Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if let Ok(structure) = structure.extract::<SpensoSlot>() {
            Ok(SpensoSlotOrArgOrRep::Slot(structure))
        } else if let Ok(s) = structure.extract::<SpensoRepresentation>() {
            Ok(SpensoSlotOrArgOrRep::Rep(s))
        } else if let Ok(s) = structure.extract::<PyRef<'_, TensorExpression>>() {
            if !s.interface().canonical().is_scalar() {
                return Err(PyTypeError::new_err(
                    "tensor key arguments must be scalar expressions",
                ));
            }
            Ok(SpensoSlotOrArgOrRep::Arg(PythonExpression {
                expr: s.atom().clone(),
            }))
        } else if let Ok(s) = structure.extract::<ConvertibleToExpression>() {
            Ok(SpensoSlotOrArgOrRep::Arg(s.to_expression()))
        } else {
            Err(PyTypeError::new_err(
                "Invalid input type for tensor slot, representation, or argument",
            ))
        }
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for SpensoSlotOrArgOrRep {
    fn type_output() -> pyo3_stub_gen::TypeInfo {
        SpensoSlot::type_output()
            | SpensoRepresentation::type_output()
            | ConvertibleToExpression::type_output()
    }
}

/// A registered function name for symbolic tensors of arbitrary index spaces.
///
/// Call a name with scalar arguments followed by Slots or Representations to
/// create a TensorExpression. The latter leave axes unresolved for later indexing.
/// Use ``vector`` for a rank-one name that also supports compact dot notation.
/// Predefined accessors identify standard tensors; use TensorExpression factories
/// to construct their correctly ordered axes and TensorPattern for matching.
///
/// Examples
/// --------
/// >>> from symbolica.community.tensor import Representation, TensorName, TensorExpression
/// >>> space = Representation.euc(3)
/// >>> A = TensorName("A")(space, space)
/// >>> A("i", "j").rank
/// 2
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    from_py_object,
    name = "TensorName",
    module = "symbolica.community.tensor"
)]
#[derive(Clone)]
pub struct SpensoName {
    pub name: Symbol,
    // pub args: Vec<Atom>,
}

impl ModuleInit for SpensoName {}

impl SpensoName {
    /// Separate Spenso's head notation from definitions Symbolica installs itself.
    ///
    /// A mapping only names the tensor head. A callable or a `Print` template owns
    /// the complete display, so it is forwarded to `PythonExpression::symbol`:
    /// templates become the symbol's static display, which identifies itself, while
    /// callables need the process-local ownership flag.
    fn prepare_print(
        py: Python<'_>,
        print: Option<Py<PyAny>>,
    ) -> PyResult<(Option<Py<PyAny>>, Option<Notation>)> {
        let Some(print) = print else {
            return Ok((None, None));
        };
        if let Ok(mapping) = print.bind(py).cast::<PyDict>() {
            let sources = mapping.extract::<BTreeMap<String, String>>()?;
            let mut notation = Notation::default();
            for (backend, source) in sources {
                if !matches!(backend.as_str(), "plain" | "latex" | "typst" | "mathml") {
                    return Err(PyValueError::new_err(
                        "print mapping keys must be 'plain', 'latex', 'typst', or 'mathml'",
                    ));
                }
                if backend == "mathml" {
                    notation.mathml = Some(MathMlSubset::parse(&source).map_err(|error| {
                        PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                    })?);
                } else {
                    let text = DisplayText::new(source).map_err(|error| {
                        PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                    })?;
                    match backend.as_str() {
                        "plain" => notation.text.plain = Some(text),
                        "latex" => notation.text.latex = Some(text),
                        "typst" => notation.text.typst = Some(text),
                        _ => unreachable!("backend validated above"),
                    }
                }
            }
            Ok((None, Some(notation)))
        } else if print.bind(py).extract::<PythonPrint>().is_ok() {
            Ok((Some(print), None))
        } else if print.bind(py).is_callable() {
            let print = Py::new(py, TensorPrinter::new(print))?.into_any();
            Ok((
                Some(print),
                Some(Notation {
                    custom_print: true,
                    ..Notation::default()
                }),
            ))
        } else {
            Err(PyTypeError::new_err(
                "print must be a mapping of backend names to strings, a Print template, a callable, or None",
            ))
        }
    }

    /// The name in the namespace of the calling Python module, as `symbolica.S` reads it.
    fn namespaced(py: Python<'_>, name: &str) -> PyResult<NamespacedSymbol> {
        let namespace = DefaultNamespace {
            namespace: get_namespace(py)?.into(),
            data: "",
            file: "".into(),
            line: 0,
        };
        Ok(namespace.attach_namespace(name))
    }

    /// Reject head notation that an existing display would hide, and the reverse.
    ///
    /// A `Print` template is the symbol's static display and owns its complete
    /// output, so head notation registered beside it would never be shown. A
    /// template added after head notation would likewise hide it.
    fn check_display_owner(
        name: NamespacedSymbol,
        template: bool,
        notation: Option<&Notation>,
    ) -> PyResult<()> {
        let Some(symbol) = Symbol::get_symbol(name) else {
            return Ok(());
        };
        let head = notation.is_some_and(|notation| !notation.custom_print);
        if head && symbol.get_display().is_some() {
            return Err(PyValueError::new_err(format!(
                "{} already has a Print template, which owns its complete display; \
                 a print mapping for its head would never be shown",
                symbol.get_name()
            )));
        }
        let registered = Notation::lookup(symbol)
            .map_err(|error| PyValueError::new_err(error.to_string()).with_rust_cause(&error))?;
        if template && registered.is_some_and(|notation| !notation.custom_print) {
            return Err(PyValueError::new_err(format!(
                "{} already has head notation from a print mapping; \
                 a Print template would replace its complete display",
                symbol.get_name()
            )));
        }
        Ok(())
    }

    /// Give a new tensor name Spenso's notation as its print callback, as
    /// [`tags::register_tensor_symbol`] does for Rust declarations.
    ///
    /// `PythonExpression::symbol` attaches only Python printers, so the symbol is
    /// declared here first with the attributes, tags and aliases that it is about to
    /// receive. Symbolica then compares that declaration as for any repeated one: it
    /// accepts the existing printer when no other is given, and reports every other
    /// difference. An existing symbol, or conflicting symmetries that Symbolica
    /// rejects with its own message, is left to that comparison.
    fn declare_tensor_print(
        name: NamespacedSymbol,
        flags: &[(Option<bool>, SymbolAttribute)],
        tensor_tags: &[String],
        aliases: &[String],
    ) -> PyResult<()> {
        // The first three flags are the exclusive symmetries.
        let symmetries = flags[..3]
            .iter()
            .filter(|(flag, _)| *flag == Some(true))
            .count();
        if symmetries > 1 || Symbol::get_symbol(name.clone()).is_some() {
            return Ok(());
        }
        let attributes = flags
            .iter()
            .filter(|(flag, _)| *flag == Some(true))
            .map(|(_, attribute)| attribute.clone())
            .collect::<Vec<_>>();
        // Symbolica places tags without a namespace in `python`, but passes aliases
        // through unchanged and reports build errors as `TypeError`; both are matched
        // here so that its comparison sees the same declaration.
        let tensor_tags = tensor_tags
            .iter()
            .map(|tag| {
                if tag.contains("::") {
                    tag.clone()
                } else {
                    format!("python::{tag}")
                }
            })
            .collect::<Vec<_>>();
        SymbolBuilder::new(name)
            .with_attributes(attributes)
            .with_tags(tensor_tags)
            .with_aliases(aliases)
            .with_print_output(tags::tensor_print)
            .build()
            .map(drop)
            .map_err(|error| PyTypeError::new_err(error.to_string()))
    }

    /// Whether this name declares a rank-one tensor.
    pub fn is_vector(&self) -> bool {
        self.name.has_tag(&SPENSO_TAG.rank1)
    }

    pub(crate) fn builtin_factory(&self) -> Option<&'static str> {
        if self.name == ETS.metric {
            Some("g")
        } else if self.name == ETS.flat {
            Some("flat")
        } else if self.name == ETS.proj {
            Some("proj")
        } else if self.name == AGS.gamma {
            Some("dirac_gamma")
        } else if self.name == AGS.gamma5 {
            Some("gamma5")
        } else if self.name == AGS.projm {
            Some("projm")
        } else if self.name == AGS.projp {
            Some("projp")
        } else if self.name == AGS.sigma {
            Some("sigma")
        } else if self.name == CS.f {
            Some("color_f")
        } else if self.name == CS.t {
            Some("color_t")
        } else {
            None
        }
    }
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage, on_success)]
#[pymethods]
impl SpensoName {
    fn _repr_html_(&self, py: Python<'_>) -> Option<String> {
        crate::display::atom_to_html(
            py,
            &self.to_expression().expr,
            &crate::display::DisplaySettings::default(),
            None,
        )
        .ok()
    }

    fn _repr_latex_(&self) -> String {
        crate::display::atom_to_latex(&self.to_expression().expr, &Default::default(), None)
    }

    /// Register a tensor function name.
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Symbolica function name. Passing only a previously registered name
    ///     reuses its attributes and printers.
    /// rank : int, optional
    ///     None permits arbitrary rank. Only rank=1 is supported as a fixed rank;
    ///     it requires exactly one structural axis in each call.
    /// is_symmetric, is_antisymmetric, is_cyclesymmetric : bool, optional
    ///     Symmetry of the function arguments under all permutations, signed
    ///     permutations, or cyclic rotations. These affect scalar arguments as
    ///     well as index arguments. Repeated arguments in an antisymmetric call
    ///     make that call zero.
    /// is_linear : bool, optional
    ///     Distribute the function over sums in its arguments.
    /// is_flat : bool, optional
    ///     Flatten nested calls with the same head.
    /// is_scalar : bool, optional
    ///     Declare calls scalar for Symbolica's algebra. Do not use True for a
    ///     tensor head with free indices.
    /// is_real, is_integer, is_positive : bool, optional
    ///     Assumptions used by Symbolica for the registered symbol.
    /// tags : sequence of str, optional
    ///     Additional Symbolica tags; Spenso's required tags are included automatically.
    /// aliases : sequence of str, optional
    ///     Additional names for the same Symbolica symbol.
    /// normalization : Transformer or callable, optional
    ///     Normalize a newly constructed call. A callable receives an Expression
    ///     and returns its normalized Expression; tensor interfaces must remain valid.
    /// print : dict of str to str, Print, or callable, optional
    ///     A mapping with keys "plain", "latex", "typst", or "mathml" changes just the
    ///     displayed tensor name. Plain, LaTeX and Typst values are bounded display
    ///     text without math delimiters, for example {"typst": "overline(J)"}.
    ///     MathML accepts a bounded presentation subset with validated attributes;
    ///     executable markup, namespaces and unknown entities raise ValueError.
    ///     Notation is process-local and is not saved with expressions. Equal
    ///     re-registration succeeds; conflicting notation raises ValueError.
    ///     Spenso adds arguments and indices.
    ///     A ``symbolica.Print`` template replaces the complete display in every
    ///     output mode. Its argument numbers address the arguments of the call; a
    ///     call without a selected argument uses Symbolica's ordinary notation.
    ///     A callable uses Symbolica's print callback convention and replaces
    ///     the complete display. It may return a ``Print`` template or a string;
    ///     returning None selects the standard display. It receives
    ///     ``(expression, **settings)``, or ``(expression, ctx)`` with a
    ///     ``symbolica.PrintContext`` when its second parameter is named ``ctx`` or
    ///     ``context``. ``ctx.has_role(name)`` tells whether the tensor is shown inside
    ///     "spenso::trace", "spenso::chain", "spenso::dot", "spenso::slash" or
    ///     "spenso::braket" notation.
    /// derivative, series, eval : callable, optional
    ///     Symbolica callbacks for differentiation, series expansion, and numerical
    ///     evaluation. Their arguments and results follow ``symbolica.S``.
    /// data : object, optional
    ///     Symbolica user data attached to the symbol, such as a dict, list, or bytes.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     A callable name for constructing symbolic tensors.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName, Representation
    /// >>> J = TensorName("Jbar", print={"typst": "overline(J)"})
    /// >>> vector = J(Representation.euc(3))
    /// >>> vector.rank
    /// 1
    #[new]
    #[pyo3(signature = (name, *, rank=None, is_symmetric=None, is_antisymmetric=None, is_cyclesymmetric=None, is_linear=None, is_flat=None, is_scalar=None, is_real=None, is_integer=None, is_positive=None, tags=None, aliases=None, normalization=None, print=None, derivative=None, series=None, eval=None, data=None))]
    #[allow(clippy::too_many_arguments)]
    fn symbol_shorthand(
        py: Python<'_>,
        name: String,
        rank: Option<usize>,
        is_symmetric: Option<bool>,
        is_antisymmetric: Option<bool>,
        is_cyclesymmetric: Option<bool>,
        is_linear: Option<bool>,
        is_flat: Option<bool>,
        is_scalar: Option<bool>,
        is_real: Option<bool>,
        is_integer: Option<bool>,
        is_positive: Option<bool>,
        tags: Option<Vec<String>>,
        aliases: Option<Vec<String>>,
        #[gen_stub(override_type(
            type_repr = "typing.Optional[symbolica.core.Transformer | typing.Callable[[symbolica.core.Expression], symbolica.core.Expression]]",
            imports = ("typing", "symbolica.core")
        ))]
        normalization: Option<PythonNormalization>,
        #[gen_stub(override_type(
            type_repr = "typing.Optional[dict[str, str] | symbolica.core.Print | typing.Callable[..., symbolica.core.Print | str | None]]",
            imports = ("typing", "symbolica.core")
        ))]
        print: Option<Py<PyAny>>,
        derivative: Option<Py<PyAny>>,
        series: Option<Py<PyAny>>,
        eval: Option<Py<PyAny>>,
        data: Option<PythonUserData>,
    ) -> PyResult<Self> {
        if rank.is_none()
            && [
                is_symmetric,
                is_antisymmetric,
                is_cyclesymmetric,
                is_linear,
                is_flat,
                is_scalar,
                is_real,
                is_integer,
                is_positive,
            ]
            .iter()
            .all(Option::is_none)
            && tags.is_none()
            && aliases.is_none()
            && normalization.is_none()
            && print.is_none()
            && derivative.is_none()
            && series.is_none()
            && eval.is_none()
            && data.is_none()
            && let Some(name) = Symbol::get_symbol(Self::namespaced(py, &name)?)
            && name.has_tag(&SPENSO_TAG.tensor)
        {
            return Ok(Self { name });
        }
        let rank_one = match rank {
            None => false,
            Some(1) => true,
            Some(rank) => {
                return Err(PyValueError::new_err(format!(
                    "TensorName only supports rank=None or rank=1, got rank={rank}"
                )));
            }
        };

        let mut tags = tags.unwrap_or_default();
        if !tags.iter().any(|tag| tag == &SPENSO_TAG.tensor) {
            tags.push(SPENSO_TAG.tensor.clone());
        }
        if rank_one && !tags.iter().any(|tag| tag == &SPENSO_TAG.rank1) {
            tags.push(SPENSO_TAG.rank1.clone());
        }

        let (print, notation) = Self::prepare_print(py, print)?;
        Self::check_display_owner(
            Self::namespaced(py, &name)?,
            print.is_some() && notation.is_none(),
            notation.as_ref(),
        )?;
        // Python callbacks and user data can only be attached by Symbolica itself.
        // Without Spenso's print callback, a plain `Expression` shows the symbol
        // name; head notation from a print mapping is still registered and shown
        // by `TensorExpression` and its networks, which render tensor notation
        // themselves.
        if print.is_none()
            && normalization.is_none()
            && derivative.is_none()
            && series.is_none()
            && eval.is_none()
            && data.is_none()
        {
            let flags = [
                (is_symmetric, SymbolAttribute::Symmetric),
                (is_antisymmetric, SymbolAttribute::Antisymmetric),
                (is_cyclesymmetric, SymbolAttribute::Cyclesymmetric),
                (is_linear, SymbolAttribute::Linear),
                (is_flat, SymbolAttribute::Flat),
                (is_scalar, SymbolAttribute::Scalar),
                (is_real, SymbolAttribute::Real),
                (is_integer, SymbolAttribute::Integer),
                (is_positive, SymbolAttribute::Positive),
            ];
            Self::declare_tensor_print(
                Self::namespaced(py, &name)?,
                &flags,
                &tags,
                aliases.as_deref().unwrap_or_default(),
            )?;
        }
        let names = PyTuple::new(py, [name])?;
        let expression_type = PythonExpression::type_object(py);

        // Symbolica's public constructor owns all callback adapters, including
        // normalization and custom printing, so their behavior stays identical to S().
        let expression = PythonExpression::symbol(
            &expression_type,
            py,
            &names,
            is_symmetric,
            is_antisymmetric,
            is_cyclesymmetric,
            is_linear,
            is_flat,
            is_scalar,
            is_real,
            is_integer,
            is_positive,
            Some(tags),
            aliases,
            normalization,
            print,
            derivative,
            series,
            eval,
            data,
        )?
        .extract::<PythonExpression>(py)?;

        let AtomView::Var(name) = expression.as_view() else {
            unreachable!("a single Symbolica symbol constructor result is a variable")
        };
        if let Some(notation) = notation {
            notation.register(name.get_symbol()).map_err(|error| {
                PyValueError::new_err(error.to_string()).with_rust_cause(&error)
            })?;
        }
        Ok(SpensoName {
            name: name.get_symbol(),
        })
    }

    /// Register a tensor function with exactly one axis.
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Symbolica function name. Passing only a previously registered name
    ///     reuses its attributes and printers.
    /// is_symmetric, is_antisymmetric, is_cyclesymmetric : bool, optional
    ///     Symmetry of the function arguments under all permutations, signed
    ///     permutations, or cyclic rotations. These affect scalar arguments as
    ///     well as index arguments. Repeated arguments in an antisymmetric call
    ///     make that call zero.
    /// is_linear : bool, optional
    ///     Distribute the function over sums in its arguments.
    /// is_flat : bool, optional
    ///     Flatten nested calls with the same head.
    /// is_scalar : bool, optional
    ///     Declare calls scalar for Symbolica's algebra. Do not use True for a
    ///     tensor head with free indices.
    /// is_real, is_integer, is_positive : bool, optional
    ///     Assumptions used by Symbolica for the registered symbol.
    /// tags : sequence of str, optional
    ///     Additional Symbolica tags; Spenso's required tags are included automatically.
    /// aliases : sequence of str, optional
    ///     Additional names for the same Symbolica symbol.
    /// normalization : Transformer or callable, optional
    ///     Normalize a newly constructed call. A callable receives an Expression
    ///     and returns its normalized Expression; tensor interfaces must remain valid.
    /// print : dict of str to str, Print, or callable, optional
    ///     A mapping with keys "plain", "latex", "typst", or "mathml" changes just the
    ///     displayed tensor name. Plain, LaTeX and Typst values are bounded display
    ///     text without math delimiters, for example {"typst": "overline(J)"}.
    ///     MathML accepts a bounded presentation subset with validated attributes;
    ///     executable markup, namespaces and unknown entities raise ValueError.
    ///     Notation is process-local and is not saved with expressions. Equal
    ///     re-registration succeeds; conflicting notation raises ValueError.
    ///     Spenso adds arguments and indices.
    ///     A ``symbolica.Print`` template replaces the complete display in every
    ///     output mode. Its argument numbers address the arguments of the call; a
    ///     call without a selected argument uses Symbolica's ordinary notation.
    ///     A callable uses Symbolica's print callback convention and replaces
    ///     the complete display. It may return a ``Print`` template or a string;
    ///     returning None selects the standard display. It receives
    ///     ``(expression, **settings)``, or ``(expression, ctx)`` with a
    ///     ``symbolica.PrintContext`` when its second parameter is named ``ctx`` or
    ///     ``context``. ``ctx.has_role(name)`` tells whether the tensor is shown inside
    ///     "spenso::trace", "spenso::chain", "spenso::dot", "spenso::slash" or
    ///     "spenso::braket" notation.
    /// derivative, series, eval : callable, optional
    ///     Symbolica callbacks for differentiation, series expansion, and numerical
    ///     evaluation. Their arguments and results follow ``symbolica.S``.
    /// data : object, optional
    ///     Symbolica user data attached to the symbol, such as a dict, list, or bytes.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     A callable name for constructing symbolic tensors. Call it with typed slots to
    ///     build a TensorExpression. Calling to_expression() on the name gives a raw
    ///     Symbolica expression.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName, Representation
    /// >>> J = TensorName.vector("Jbar_vector", print={"typst": "overline(J)"})
    /// >>> vector = J(Representation.euc(3))
    /// >>> vector.rank
    /// 1
    /// >>> i = Representation.euc(3)("i")
    /// >>> (J(i) * J(i)).contract().to_dots().rank
    /// 0
    #[staticmethod]
    #[pyo3(signature = (name, *, is_symmetric=None, is_antisymmetric=None, is_cyclesymmetric=None, is_linear=None, is_flat=None, is_scalar=None, is_real=None, is_integer=None, is_positive=None, tags=None, aliases=None, normalization=None, print=None, derivative=None, series=None, eval=None, data=None))]
    #[allow(clippy::too_many_arguments)]
    fn vector(
        py: Python<'_>,
        name: String,
        is_symmetric: Option<bool>,
        is_antisymmetric: Option<bool>,
        is_cyclesymmetric: Option<bool>,
        is_linear: Option<bool>,
        is_flat: Option<bool>,
        is_scalar: Option<bool>,
        is_real: Option<bool>,
        is_integer: Option<bool>,
        is_positive: Option<bool>,
        tags: Option<Vec<String>>,
        aliases: Option<Vec<String>>,
        #[gen_stub(override_type(
            type_repr = "typing.Optional[symbolica.core.Transformer | typing.Callable[[symbolica.core.Expression], symbolica.core.Expression]]",
            imports = ("typing", "symbolica.core")
        ))]
        normalization: Option<PythonNormalization>,
        #[gen_stub(override_type(
            type_repr = "typing.Optional[dict[str, str] | symbolica.core.Print | typing.Callable[..., symbolica.core.Print | str | None]]",
            imports = ("typing", "symbolica.core")
        ))]
        print: Option<Py<PyAny>>,
        derivative: Option<Py<PyAny>>,
        series: Option<Py<PyAny>>,
        eval: Option<Py<PyAny>>,
        data: Option<PythonUserData>,
    ) -> PyResult<Self> {
        Self::symbol_shorthand(
            py,
            name,
            Some(1),
            is_symmetric,
            is_antisymmetric,
            is_cyclesymmetric,
            is_linear,
            is_flat,
            is_scalar,
            is_real,
            is_integer,
            is_positive,
            tags,
            aliases,
            normalization,
            print,
            derivative,
            series,
            eval,
            data,
        )
    }

    #[doc = python_doc!("TensorName.__call__")]
    #[pyo3(signature = (*args))]
    #[gen_stub(skip)]
    fn __call__(
        &self,
        py: Python<'_>,
        args: &Bound<'_, PyTuple>,
    ) -> PyResult<Py<TensorExpression>> {
        if let Some(factory) = self.builtin_factory() {
            return Err(PyTypeError::new_err(format!(
                "predefined tensor `{factory}` has a fixed structure; use \
                 TensorExpression.{factory}(...) for concrete tensors or \
                 TensorPattern.{factory}(...) for patterns"
            )));
        }

        let mut scalar_args = Vec::new();
        let mut ports = Vec::new();
        let mut port_atoms = Vec::new();
        let rank_one = self.name.has_tag(&SPENSO_TAG.rank1);
        let mut structural_seen = false;
        let mut next_open = 0;
        let mut bound_ports = false;
        let mut inference = InterfaceInference::default();

        for arg_bound in args.iter() {
            let convertible = arg_bound.extract::<SpensoSlotOrArgOrRep>()?;

            match convertible {
                SpensoSlotOrArgOrRep::Arg(expr) => {
                    if !rank_one && inference.compact_vector_port(expr.expr.as_view()) {
                        structural_seen = true;
                        bound_ports = true;
                        port_atoms.push(expr.expr);
                        continue;
                    }
                    if structural_seen {
                        return Err(PyValueError::new_err(
                            "tensor scalar arguments must precede every slot or representation",
                        ));
                    }
                    scalar_args.push(expr.expr);
                }
                SpensoSlotOrArgOrRep::Slot(slot) => {
                    structural_seen = true;
                    ports.push(
                        slot.slot
                            .rep()
                            .slot(PartialIndex::Explicit(slot.slot.aind())),
                    );
                    port_atoms.push(slot.slot.to_atom());
                }
                SpensoSlotOrArgOrRep::Rep(rep) => {
                    structural_seen = true;
                    ports.push(rep.representation.slot(PartialIndex::open(next_open)));
                    port_atoms.push(rep.representation.to_symbolic([]));
                    next_open += 1;
                }
            }
        }

        if rank_one && ports.len() != 1 {
            return Err(PyValueError::new_err(format!(
                "rank-one tensor names require exactly one slot or representation, got {}",
                ports.len()
            )));
        }
        let atom = FunctionBuilder::new(self.name)
            .add_args(&scalar_args)
            .add_args(&port_atoms)
            .finish();
        let interface = PartialStructure::from_logical_slots(ports);
        if bound_ports
            || !scalar_args.is_empty()
            || self.name.get_normalization_function().is_some()
            || self.name.get_evaluation_info().is_some()
        {
            idenso::tensor::SymbolicTensor::validate_interface(&atom, &interface)
                .map_err(|error| PyValueError::new_err(error.to_string()))?;
        }
        let (name, arguments) = if bound_ports {
            // A bound vertex is a contraction, not the stored tensor with its
            // surviving signature. Keep the bound operands in the expression.
            (None, Vec::new())
        } else {
            (Some(self.name), scalar_args)
        };
        TensorExpression::from_known_parts(py, atom, interface, name, arguments)
    }

    /// Return a readable object description for inspection.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> name = sp.TensorName("docs::A")
    /// >>> text = repr(name)
    fn __repr__(&self) -> String {
        format!("TensorName({:?})", self.name.get_name())
    }

    /// Return a readable text representation.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> name = sp.TensorName("docs::A")
    /// >>> text = str(name)
    fn __str__(&self) -> String {
        crate::display::colorless_text(&Atom::var(self.name))
    }

    /// Return this function name as a Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> name = sp.TensorName("docs::A")
    /// >>> symbolic_head = name.to_expression()
    ///
    /// Returns
    /// -------
    /// Expression
    ///     The bare function head, without arguments or tensor structure.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> name = TensorName("tagged_TensorName", tags=["example::example"])
    /// >>> head = name.to_expression()
    fn to_expression(&self) -> PythonExpression {
        PythonExpression::from(Atom::var(self.name))
    }

    /// Check whether the registered function carries a tag.
    ///
    /// Parameters
    /// ----------
    /// tag : str
    ///     Exact tag name. An unqualified name also matches its "python::" form.
    ///
    /// Returns
    /// -------
    /// bool
    ///     Whether the tag is present.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> name = TensorName("tagged_TensorName", tags=["example::example"])
    /// >>> name.has_tag("example::example")
    /// True
    fn has_tag(&self, tag: &str) -> bool {
        self.name.has_tag(tag)
            || (!tag.contains("::")
                && self
                    .name
                    .get_tags()
                    .iter()
                    .any(|candidate| candidate.strip_prefix("python::") == Some(tag)))
    }

    /// List the tags attached to the registered function.
    ///
    /// Returns
    /// -------
    /// list of str
    ///     Fully qualified tags, including the tags required by Spenso.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> name = TensorName("tagged_TensorName", tags=["example::example"])
    /// >>> "example::example" in name.get_tags()
    /// True
    fn get_tags(&self) -> Vec<String> {
        self.name.get_tags().to_vec()
    }

    /// Return the registered name of the metric pairing.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.g`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.g`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.g().to_expression()
    #[staticmethod]
    fn g() -> SpensoName {
        SpensoName { name: ETS.metric }
    }

    /// Return the registered name of the metric map for raising or lowering an index.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.flat`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.flat`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.flat().to_expression()
    #[staticmethod]
    fn flat() -> SpensoName {
        SpensoName { name: ETS.flat }
    }

    /// Return the registered name of the projection between subspaces.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head ``spenso::Π``, including its tags
    ///     and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.proj`` or ``Representation.proj`` to construct a
    /// tensor, or ``TensorPattern.proj`` to construct a rewrite pattern. The
    /// projection relates slots of slices of one space, see
    /// ``Representation.slice``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.proj().to_expression()
    #[staticmethod]
    fn proj() -> SpensoName {
        SpensoName { name: ETS.proj }
    }

    /// Return the registered name of the Dirac gamma matrices for Clifford algebra.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.dirac_gamma`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.dirac_gamma`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.dirac_gamma().to_expression()
    #[staticmethod]
    fn dirac_gamma() -> SpensoName {
        SpensoName { name: AGS.gamma }
    }

    /// Return the registered name of the time-component Dirac matrix gamma^0.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.gamma0`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.gamma0`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.gamma0().to_expression()
    #[staticmethod]
    fn gamma0() -> SpensoName {
        SpensoName { name: AGS.gamma0 }
    }

    /// Return the registered name of the Dirac charge-conjugation matrix.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.charge_conjugation`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.charge_conjugation`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.charge_conjugation().to_expression()
    #[staticmethod]
    fn charge_conjugation() -> SpensoName {
        SpensoName {
            name: AGS.charge_conjugation,
        }
    }

    /// Return the registered name of the totally antisymmetric Levi-Civita tensor.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.levi_civita`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.levi_civita`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.levi_civita().to_expression()
    #[staticmethod]
    fn levi_civita() -> SpensoName {
        SpensoName {
            name: *idenso::epsilon::EPSILON_SYMBOL,
        }
    }

    /// Return the registered name of the Dirac chirality matrix gamma^5.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.gamma5`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.gamma5`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.gamma5().to_expression()
    #[staticmethod]
    fn gamma5() -> SpensoName {
        SpensoName { name: AGS.gamma5 }
    }

    /// Return the registered name of the left-chiral Dirac projector (I - gamma^5)/2.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.projm`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.projm`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.projm().to_expression()
    #[staticmethod]
    fn projm() -> SpensoName {
        SpensoName { name: AGS.projm }
    }

    /// Return the registered name of the right-chiral Dirac projector (I + gamma^5)/2.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.projp`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.projp`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.projp().to_expression()
    #[staticmethod]
    fn projp() -> SpensoName {
        SpensoName { name: AGS.projp }
    }

    /// Return the registered name of the antisymmetric Dirac sigma tensor.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.sigma`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.sigma`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.sigma().to_expression()
    #[staticmethod]
    fn sigma() -> SpensoName {
        SpensoName { name: AGS.sigma }
    }

    /// Return the registered name of the antisymmetric color structure constants f^{abc}.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.color_f`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.color_f`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.color_f().to_expression()
    #[staticmethod]
    fn color_f() -> SpensoName {
        SpensoName { name: CS.f }
    }

    /// Return the registered name of the fundamental color generators T^a.
    ///
    /// Returns
    /// -------
    /// TensorName
    ///     The existing symbolic function head, including its tags and symmetries.
    ///
    /// Notes
    /// -----
    /// Use ``TensorExpression.color_t`` to construct a tensor with distinct unresolved
    /// axes, or ``TensorPattern.color_t`` to construct a rewrite pattern. The Python
    /// accessor name does not change the underlying Symbolica symbol.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import TensorName
    /// >>> head = TensorName.color_t().to_expression()
    #[staticmethod]
    fn color_t() -> SpensoName {
        SpensoName { name: CS.t }
    }
}

/// Internal indexed structure used while constructing a `TensorExpression`.
#[derive(Clone)]
pub(crate) struct SpensoIndices {
    pub(crate) structure: Canonicalized<ShadowedStructure<AbstractIndex>>,
}

pub enum ArithmeticStructure {
    Tensor(Py<TensorExpression>),
    Convertible(ConvertibleToExpression),
}

#[cfg(feature = "python-stubs")]
impl PyStubType for ArithmeticStructure {
    fn type_output() -> pyo3_stub_gen::TypeInfo {
        ConvertibleToExpression::type_input() | TensorExpression::type_input()
    }
}

impl ArithmeticStructure {
    pub fn to_expression(self) -> PyResult<PythonExpression> {
        match self {
            ArithmeticStructure::Tensor(expression) => Python::attach(|py| {
                let expression = expression.bind(py).borrow();
                Ok(PythonExpression {
                    expr: TensorExpression::materialized_atom(&expression)?,
                })
            }),
            ArithmeticStructure::Convertible(expr) => Ok(expr.to_expression()),
        }
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for ArithmeticStructure {
    type Error = PyErr;

    fn extract(ob: pyo3::Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if let Ok(ob) = ob.extract::<Py<TensorExpression>>() {
            Ok(ArithmeticStructure::Tensor(ob))
        } else if let Ok(ob) = ob.extract::<ConvertibleToExpression>() {
            Ok(ArithmeticStructure::Convertible(ob))
        } else {
            Err(exceptions::PyTypeError::new_err(
                "expected a TensorExpression or Symbolica expression",
            ))
        }
    }
}

/// An index space with a dimension and a rule for pairing indices.
///
/// Use representations to distinguish axes that have the same size but different
/// mathematical meanings. A self-dual space pairs with itself; a dualizable space
/// pairs with its ``dual()``. Calling a representation assigns an index label.
/// Built-in spaces include Euclidean and Minkowski vectors, Dirac spinors, and
/// color representations; custom spaces work with the same tensor operations.
///
/// Examples
/// --------
/// >>> from symbolica.community.tensor import Representation, TensorName
/// >>> space = Representation.euc(3)
/// >>> vector = TensorName.vector("v")(space)
/// >>> vector("i").rank
/// 1
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    from_py_object,
    eq,
    name = "Representation",
    module = "symbolica.community.tensor"
)]
#[derive(Clone, PartialEq, Eq)]
pub struct SpensoRepresentation {
    pub representation: Representation<LibraryRep>,
}

impl ModuleInit for SpensoRepresentation {}

pub enum ConvertibleToAbstractIndex {
    Aind(AbstractIndex),
    Atom(PythonExpression),
    Separator,
}

impl<'a, 'py> FromPyObject<'a, 'py> for ConvertibleToAbstractIndex {
    type Error = PyErr;

    fn extract(aind: pyo3::Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        let aind = if let Ok(i) = aind.extract::<char>() {
            if i == ';' {
                ConvertibleToAbstractIndex::Separator
            } else {
                let mut tmp = [0u8; 4];
                let name = i.encode_utf8(&mut tmp);
                ConvertibleToAbstractIndex::Aind(AbstractIndex::Symbol(symbol!(&name).into()))
            }
        } else if let Ok(i) = aind.extract::<isize>() {
            ConvertibleToAbstractIndex::Aind(i.into())
        } else if aind.is_instance_of::<PyInt>() {
            let expression = aind.extract::<ConvertibleToExpression>()?.to_expression();
            let index = AbstractIndex::try_from(expression.expr.as_view())
                .map_err(|error| PyValueError::new_err(error.to_string()))?;
            ConvertibleToAbstractIndex::Aind(index)
        } else if let Ok(expr) = aind.extract::<PythonExpression>() {
            match expr.expr.as_view() {
                AtomView::Var(v) => {
                    ConvertibleToAbstractIndex::Aind(AbstractIndex::Symbol(v.get_symbol().into()))
                }
                _ => ConvertibleToAbstractIndex::Atom(expr),
            }
        } else if let Ok(s) = aind.extract::<PyBackedStr>() {
            let id = symbol!(&s);
            ConvertibleToAbstractIndex::Aind(AbstractIndex::Symbol(id.into()))
        } else {
            return Err(PyTypeError::new_err(
                "Argument must be an index label (int, str, or Expression), or the separator ';'",
            ));
        };

        Ok(aind)
    }
}

#[cfg(feature = "python-stubs")]
impl_stub_type!(ConvertibleToAbstractIndex = isize | PythonExpression | PyBackedStr);

pub struct ConvertibleToDimension(pub(crate) Dimension);

impl<'a, 'py> FromPyObject<'a, 'py> for ConvertibleToDimension {
    type Error = PyErr;

    fn extract(dimension: pyo3::Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        let dim = if let Ok(i) = dimension.extract::<usize>() {
            Dimension::from(i)
        } else if let Ok(expr) = dimension.extract::<PythonExpression>() {
            Dimension::try_from(expr.expr.as_view()).map_err(dimension_error)?
        } else if let Ok(s) = dimension.extract::<PyBackedStr>() {
            let ns = "spenso_python";
            let id = SymbolBuilder::new(NamespacedSymbol {
                symbol: format!("{}::{}", ns, s).into(),
                namespace: ns.into(),
                file: file!().into(),
                line: line!() as usize,
            })
            .build()
            .unwrap();

            Dimension::from(id)
        } else {
            return Err(PyTypeError::new_err(
                "dimension must be a non-negative integer, an Expression or a str",
            ));
        };
        Ok(ConvertibleToDimension(dim))
    }
}

/// Present an invalid dimension, such as an out-of-bounds slice, as a Python
/// `ValueError` keeping the Rust error as its cause.
fn dimension_error(error: DimensionError) -> PyErr {
    PyValueError::new_err(format!("invalid dimension: {error}")).with_rust_cause(&error)
}

#[cfg(feature = "python-stubs")]
impl_stub_type!(ConvertibleToDimension = usize | PythonExpression | PyBackedStr);

struct ConvertibleToInvariantDegree(Atom);

impl ConvertibleToInvariantDegree {
    fn quadratic() -> Self {
        Self(Atom::num(2))
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for ConvertibleToInvariantDegree {
    type Error = PyErr;

    fn extract(value: pyo3::Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        value
            .extract::<ConvertibleToExpression>()
            .map(|degree| Self(degree.to_expression().expr))
    }
}

impl<'py> IntoPyObject<'py> for ConvertibleToInvariantDegree {
    type Target = PythonExpression;
    type Output = Bound<'py, PythonExpression>;
    type Error = PyErr;

    fn into_pyobject(self, py: Python<'py>) -> Result<Self::Output, Self::Error> {
        PythonExpression::from(self.0).into_pyobject(py)
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for ConvertibleToInvariantDegree {
    fn type_input() -> pyo3_stub_gen::TypeInfo {
        ConvertibleToExpression::type_input()
    }

    fn type_output() -> pyo3_stub_gen::TypeInfo {
        PythonExpression::type_output()
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage, on_success)]
#[pymethods]
impl SpensoRepresentation {
    fn _repr_html_(&self) -> String {
        self.to_html()
    }

    /// Render a compact HTML view of this tensor metadata.
    ///
    /// Returns
    /// -------
    /// str
    ///     HTML fragment for display in a notebook or page.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> value = Representation.euc(3)
    /// >>> html = value.to_html()
    fn to_html(&self) -> String {
        crate::display::metadata::representation(self.representation)
    }

    /// The registered space identity and duality, without its dimension.
    ///
    /// Returns
    /// -------
    /// RepresentationName
    ///     Metadata shared by this representation at different dimensions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> Representation.euc(3).name == Representation.euc(5).name
    /// True
    #[getter]
    fn name(&self) -> crate::metadata::SpensoRepresentationName {
        crate::metadata::SpensoRepresentationName {
            rep: self.representation.rep,
        }
    }

    fn _repr_latex_(&self) -> String {
        crate::display::atom_to_latex(&self.to_expression().expr, &Default::default(), None)
    }

    /// Create or reuse a named index space.
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Registered name distinguishing this space from other representations.
    /// dimension : int, Expression, or str
    ///     Number of components in this index space, or a symbol naming that number.
    ///     An Expression may also be a composite dimension, such as ``nc**2 - 1``,
    ///     or a slice ``spenso::slice(d, offset, length)``; see ``Representation.slice``.
    /// is_self_dual : bool, default True
    ///     Whether indices pair with the same space. False creates a space with
    ///     a distinct dual; use ``dual()`` to obtain it.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The requested space, ready to use as an unresolved tensor axis.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> space = Representation("Flavor", 5, is_self_dual=False)
    /// >>> space.dual().dual() == space
    /// True
    #[new]
    #[pyo3(signature =(name,dimension,is_self_dual=true))]
    pub fn register_new(
        name: String,
        dimension: ConvertibleToDimension,
        is_self_dual: bool,
    ) -> PyResult<Self> {
        let dim = dimension.0;

        let rep = if is_self_dual {
            LibraryRep::new_self_dual(&name).unwrap().new_rep(dim)
        } else {
            LibraryRep::new_dual(&name).unwrap().new_rep(dim)
        };
        Ok(SpensoRepresentation {
            representation: rep,
        })
    }

    /// Return the space that pairs with this one under contraction.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The same space for a self-dual representation; its partner otherwise.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> Representation.euc(3).dual() == Representation.euc(3)
    /// True
    /// >>> Representation.cof(3).dual().dual() == Representation.cof(3)
    /// True
    fn dual(&self) -> Self {
        Self {
            representation: self.representation.dual(),
        }
    }

    /// The dimension of this index space as a Symbolica expression.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     An integer-valued expression, a dimension symbol, a composite
    ///     dimension, or a slice ``spenso::slice(root, offset, length)``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> Representation.euc(3).dimension == 3
    /// True
    #[getter]
    fn dimension(&self) -> PythonExpression {
        self.representation.dim.to_symbolic().into()
    }

    /// The same space restricted to ``length`` coordinates starting at ``offset``.
    ///
    /// Parameters
    /// ----------
    /// offset : int, Expression, or str
    ///     The first selected coordinate, counted from zero in this space.
    /// length : int, Expression, or str
    ///     The number of selected coordinates.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The orthogonal coordinate subspace ``spenso::slice(root, offset, length)``
    ///     of this space's root. Selecting every coordinate returns this space.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If concrete bounds exceed this space, or a bound is itself a slice.
    ///
    /// Notes
    /// -----
    /// A slice keeps its provenance: ``Representation.mink(d).slice(0, 4)`` has
    /// four coordinates but differs from ``Representation.mink(4)``. Slicing a
    /// slice composes offsets onto the root, and concrete bounds are checked
    /// against the slice's own length. Symbolic bounds stay algebraic: no
    /// relation such as ``4 + dh = d`` is assumed. Slots of slices of one space
    /// are related by the projection ``TensorExpression.proj``. Metric signs
    /// follow the root coordinates, so ``Representation.mink(4).slice(1, 3)``
    /// is the negative-definite spatial subspace.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation
    /// >>> d, dh = S("slice_docs::d", "slice_docs::dh")
    /// >>> full = Representation.mink(d)
    /// >>> bar, hat = full.slice(0, 4), full.slice(4, dh)
    /// >>> bar == Representation.mink(4)
    /// False
    /// >>> bar.slice(1, 3) == full.slice(1, 3)
    /// True
    /// >>> full.slice(0, d) == full
    /// True
    fn slice(
        &self,
        offset: ConvertibleToDimension,
        length: ConvertibleToDimension,
    ) -> PyResult<Self> {
        Ok(Self {
            representation: self
                .representation
                .slice(offset.0, length.0)
                .map_err(dimension_error)?,
        })
    }

    /// Construct the degree-dependent Casimir eigenvalue.
    ///
    /// Parameters
    /// ----------
    /// degree : scalar expression, default 2
    ///     Degree of the invariant. The default is the quadratic invariant.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     A symbolic scalar invariant; constructing it does not evaluate a
    ///     group-specific formula.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> invariant = Representation.cof(3).casimir()
    #[pyo3(
        signature = (degree = ConvertibleToInvariantDegree::quadratic()),
        text_signature = "($self, degree=2)"
    )]
    fn casimir(&self, degree: ConvertibleToInvariantDegree) -> PythonExpression {
        CS.cas(degree.0, self.representation.to_symbolic([])).into()
    }

    /// Construct the degree-dependent Dynkin index.
    ///
    /// Parameters
    /// ----------
    /// degree : scalar expression, default 2
    ///     Degree of the invariant. The default is the quadratic invariant.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     A symbolic scalar invariant; constructing it does not evaluate a
    ///     group-specific formula.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> invariant = Representation.cof(3).dynkin_index()
    #[pyo3(
        signature = (degree = ConvertibleToInvariantDegree::quadratic()),
        text_signature = "($self, degree=2)"
    )]
    fn dynkin_index(&self, degree: ConvertibleToInvariantDegree) -> PythonExpression {
        CS.idx(degree.0, self.representation.to_symbolic([])).into()
    }

    /// Construct a Gram invariant for two representations.
    ///
    /// Parameters
    /// ----------
    /// degree : scalar expression
    ///     Degree of the invariant.
    /// other : Representation, optional
    ///     Second representation. Defaults to this representation.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     A symbolic Gram invariant, without evaluating a group-specific formula.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> invariant = Representation.cof(3).gram(2)
    #[pyo3(signature = (degree, other = None))]
    fn gram(
        &self,
        degree: ConvertibleToInvariantDegree,
        other: Option<&SpensoRepresentation>,
    ) -> PythonExpression {
        let other = other.unwrap_or(self);
        CS.gram(
            degree.0,
            self.representation.to_symbolic([]),
            other.representation.to_symbolic([]),
        )
        .into()
    }

    #[doc = python_doc!("Representation.__call__")]
    #[gen_stub(skip)]
    fn __call__(&self, py: Python<'_>, aind: ConvertibleToAbstractIndex) -> PyResult<Py<PyAny>> {
        match aind {
            ConvertibleToAbstractIndex::Separator => {
                Err(PyValueError::new_err("separator cannot be an index"))
            }
            ConvertibleToAbstractIndex::Aind(aind) => Ok(SpensoSlot {
                slot: self.representation.slot(aind),
            }
            .into_pyobject(py)
            .map(|a| a.unbind())?
            .into_any()),
            ConvertibleToAbstractIndex::Atom(a) => {
                let a: PythonExpression = self.representation.to_symbolic([a.expr]).into();

                Ok(a.into_pyobject(py).map(|a| a.unbind())?.into_any())
            }
        }
    }

    /// Create the metric with two explicit index labels.
    ///
    /// Parameters
    /// ----------
    /// i, j : int, str, or Expression
    ///     Abstract index labels accepted by the shared tensor-structure parser,
    ///     including numeric, symbolic, tagged named, and scoped indices.
    ///
    /// Returns
    /// -------
    /// TensorExpression
    ///     The indexed rank-two tensor, or its contraction when the labels pair.
    ///
    /// Notes
    /// -----
    /// Both ports belong to this representation. For a pairing between a space
    /// and its dual, use ``id`` or ``TensorExpression.g(rep, rep.dual())``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> tensor = Representation.euc(3).g("i", "j")
    /// >>> tensor.rank
    /// 2
    fn g(
        &self,
        py: Python<'_>,
        i: ConvertibleToAbstractIndex,
        j: ConvertibleToAbstractIndex,
    ) -> PyResult<Py<TensorExpression>> {
        let i = expression::index_value(i, None)?;
        let j = expression::index_value(j, None)?;
        let structure = ShadowedStructure::<AbstractIndex>::from_iter(
            [self.representation.slot(i), self.representation.slot(j)],
            ETS.metric,
            None,
        );
        TensorExpression::from_indices(py, &SpensoIndices { structure })
    }

    /// Create the metric map used to lower or raise an index.
    ///
    /// Parameters
    /// ----------
    /// i, j : int, str, or Expression
    ///     Abstract index labels accepted by the shared tensor-structure parser,
    ///     including numeric, symbolic, tagged named, and scoped indices.
    ///
    /// Returns
    /// -------
    /// TensorExpression
    ///     The indexed rank-two tensor, or its contraction when the labels pair.
    ///
    /// Notes
    /// -----
    /// Both ports belong to this representation. The flat map accounts for the
    /// metric signs when identifying vectors and covectors.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> tensor = Representation.euc(3).flat("i", "j")
    /// >>> tensor.rank
    /// 2
    fn flat(
        &self,
        py: Python<'_>,
        i: ConvertibleToAbstractIndex,
        j: ConvertibleToAbstractIndex,
    ) -> PyResult<Py<TensorExpression>> {
        let i = expression::index_value(i, None)?;
        let j = expression::index_value(j, None)?;
        let structure = ShadowedStructure::<AbstractIndex>::from_iter(
            [self.representation.slot(i), self.representation.slot(j)],
            ETS.flat,
            None,
        );
        TensorExpression::from_indices(py, &SpensoIndices { structure })
    }

    /// Create the identity pairing between this space and its dual.
    ///
    /// Parameters
    /// ----------
    /// i, j : int, str, or Expression
    ///     Abstract index labels accepted by the shared tensor-structure parser,
    ///     including numeric, symbolic, tagged named, and scoped indices.
    ///
    /// Returns
    /// -------
    /// TensorExpression
    ///     The indexed rank-two tensor, or its contraction when the labels pair.
    ///
    /// Notes
    /// -----
    /// The first port is in ``self.dual()`` and the second in ``self``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> tensor = Representation.euc(3).id("i", "j")
    /// >>> tensor.rank
    /// 2
    fn id(
        &self,
        py: Python<'_>,
        i: ConvertibleToAbstractIndex,
        j: ConvertibleToAbstractIndex,
    ) -> PyResult<Py<TensorExpression>> {
        let i = expression::index_value(i, None)?;
        let j = expression::index_value(j, None)?;
        let structure = ShadowedStructure::<AbstractIndex>::from_iter(
            [
                self.representation.slot(i).dual(),
                self.representation.slot(j),
            ],
            ETS.metric,
            None,
        );
        TensorExpression::from_indices(py, &SpensoIndices { structure })
    }

    /// Create the projection or inclusion from this space onto a subspace of
    /// the same root space, with two explicit index labels.
    ///
    /// Parameters
    /// ----------
    /// i : int, str, or Expression
    ///     Index label of the port in ``self.dual()``.
    /// target : Representation
    ///     The other space: a slice of the same root, or the root itself.
    /// j : int, str, or Expression
    ///     Index label of the port in ``target``.
    ///
    /// Returns
    /// -------
    /// TensorExpression
    ///     ``spenso::Π``, the identity on the coordinates shared by both spaces;
    ///     the metric for equal spaces and zero for disjoint ones.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If ``target`` is not a subspace of this space's root, or if it has
    ///     the opposite variance of this dualizable space.
    ///
    /// Notes
    /// -----
    /// Like ``id``, the first port is in ``self.dual()``, so ``target`` has
    /// the variance of ``self``. Use
    /// ``TensorExpression.proj`` to choose both ports or leave them unresolved.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> spacetime = Representation.mink(4)
    /// >>> time, space = spacetime.slice(0, 1), spacetime.slice(1, 3)
    /// >>> time.proj("i", space, "j").to_expression() == 0
    /// True
    /// >>> space.proj("i", space, "j") == space.g("i", "j")
    /// True
    fn proj(
        &self,
        py: Python<'_>,
        i: ConvertibleToAbstractIndex,
        target: &SpensoRepresentation,
        j: ConvertibleToAbstractIndex,
    ) -> PyResult<Py<TensorExpression>> {
        let i = expression::index_value(i, None)?;
        let j = expression::index_value(j, None)?;
        TensorExpression::projection(
            py,
            self.representation.dual().slot(PartialIndex::Explicit(i)),
            target.representation.slot(PartialIndex::Explicit(j)),
        )
    }

    /// Return a readable object description for inspection.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> r = sp.Representation.mink(4)
    /// >>> text = repr(r)
    fn __repr__(&self) -> String {
        format!("Representation({})", self.__str__())
    }

    /// Return a readable text representation.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> r = sp.Representation.mink(4)
    /// >>> text = str(r)
    fn __str__(&self) -> String {
        crate::display::colorless_text(&self.representation.to_symbolic([]))
    }

    /// Return the symbolic encoding of the space and its dimension.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     Representation syntax without an index label. Use the Representation
    ///     itself when constructing tensor axes.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> encoded = Representation.euc(3).to_expression()
    fn to_expression(&self) -> PythonExpression {
        PythonExpression::from(self.representation.to_symbolic([]))
    }

    /// Create the Dirac bispinor space.
    ///
    /// Parameters
    /// ----------
    /// dimension : int, Expression, or str
    ///     Number of components in this index space, or a symbol naming that number.
    ///     An Expression may also be a composite dimension, such as ``nc**2 - 1``,
    ///     or a slice ``spenso::slice(d, offset, length)``; see ``Representation.slice``.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The built-in index space with the supplied dimension.
    ///
    /// Notes
    /// -----
    /// This is the self-dual spinor index space used by the Dirac-matrix helpers.
    /// Its dimension counts spinor components, not space-time coordinates.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> space = Representation.bis(4)
    /// >>> space.dimension == 4
    /// True
    #[staticmethod]
    fn bis(dimension: ConvertibleToDimension) -> Self {
        let dim = dimension.0;
        let rep = Bispinor {}.new_rep(dim).cast();
        Self {
            representation: rep,
        }
    }

    /// Create the Euclidean vector space.
    ///
    /// Parameters
    /// ----------
    /// dimension : int, Expression, or str
    ///     Number of components in this index space, or a symbol naming that number.
    ///     An Expression may also be a composite dimension, such as ``nc**2 - 1``,
    ///     or a slice ``spenso::slice(d, offset, length)``; see ``Representation.slice``.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The built-in index space with the supplied dimension.
    ///
    /// Notes
    /// -----
    /// The space is self-dual, with positive metric signs on every component.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> space = Representation.euc(3)
    /// >>> space.dimension == 3
    /// True
    #[staticmethod]
    fn euc(dimension: ConvertibleToDimension) -> Self {
        let dim = dimension.0;
        let rep = Euclidean {}.new_rep(dim).cast();
        Self {
            representation: rep,
        }
    }

    /// Create the Minkowski vector space.
    ///
    /// Parameters
    /// ----------
    /// dimension : int, Expression, or str
    ///     Number of components in this index space, or a symbol naming that number.
    ///     An Expression may also be a composite dimension, such as ``nc**2 - 1``,
    ///     or a slice ``spenso::slice(d, offset, length)``; see ``Representation.slice``.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The built-in index space with the supplied dimension.
    ///
    /// Notes
    /// -----
    /// The space is self-dual, with metric signature (+, -, ..., -).
    /// Component zero is the time coordinate.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> space = Representation.mink(4)
    /// >>> space.dimension == 4
    /// True
    #[staticmethod]
    fn mink(dimension: ConvertibleToDimension) -> Self {
        let dim = dimension.0;
        let rep = Minkowski {}.new_rep(dim).cast();
        Self {
            representation: rep,
        }
    }

    /// Create the fundamental color representation.
    ///
    /// Parameters
    /// ----------
    /// dimension : int, Expression, or str
    ///     Number of components in this index space, or a symbol naming that number.
    ///     An Expression may also be a composite dimension, such as ``nc**2 - 1``,
    ///     or a slice ``spenso::slice(d, offset, length)``; see ``Representation.slice``.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The built-in index space with the supplied dimension.
    ///
    /// Notes
    /// -----
    /// For SU(N), the dimension is N. This space pairs with its distinct dual,
    /// the antifundamental representation.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> space = Representation.cof(3)
    /// >>> space.dimension == 3
    /// True
    #[staticmethod]
    fn cof(dimension: ConvertibleToDimension) -> Self {
        let dim = dimension.0;
        let rep = ColorFundamental {}.new_rep(dim).cast();
        Self {
            representation: rep,
        }
    }

    /// Create the adjoint color representation.
    ///
    /// Parameters
    /// ----------
    /// dimension : int, Expression, or str
    ///     Number of components in this index space, or a symbol naming that number.
    ///     An Expression may also be a composite dimension, such as ``nc**2 - 1``,
    ///     or a slice ``spenso::slice(d, offset, length)``; see ``Representation.slice``.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The built-in index space with the supplied dimension.
    ///
    /// Notes
    /// -----
    /// For SU(N), pass N**2 - 1 (for example 8 for SU(3)). This space is self-dual.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> space = Representation.coad(8)
    /// >>> space.dimension == 8
    /// True
    #[staticmethod]
    fn coad(dimension: ConvertibleToDimension) -> Self {
        let dim = dimension.0;
        let rep = ColorAdjoint {}.new_rep(dim).cast();
        Self {
            representation: rep,
        }
    }

    /// Create the sextet color representation.
    ///
    /// Parameters
    /// ----------
    /// dimension : int, Expression, or str
    ///     Number of components in this index space, or a symbol naming that number.
    ///     An Expression may also be a composite dimension, such as ``nc**2 - 1``,
    ///     or a slice ``spenso::slice(d, offset, length)``; see ``Representation.slice``.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     The built-in index space with the supplied dimension.
    ///
    /// Notes
    /// -----
    /// The SU(3) sextet has dimension 6 and a distinct dual representation.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> space = Representation.cos(6)
    /// >>> space.dimension == 6
    /// True
    #[staticmethod]
    fn cos(dimension: ConvertibleToDimension) -> Self {
        let dim = dimension.0;
        let rep = ColorSextet {}.new_rep(dim).cast();
        Self {
            representation: rep,
        }
    }
}

/// One abstract tensor index together with its representation.
///
/// An index label identifies a possible contraction; it is not a component
/// coordinate. Prefer ``space("i")`` to construct a slot for an existing space.
///
/// Examples
/// --------
/// >>> from symbolica.community.tensor import Representation
/// >>> slot = Representation.euc(3)("i")
/// >>> slot.representation == Representation.euc(3)
/// True
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    from_py_object,
    eq,
    name = "Slot",
    module = "symbolica.community.tensor"
)]
#[derive(Clone, PartialEq, Eq)]
pub struct SpensoSlot {
    pub slot: Slot<LibraryRep>,
}

impl ModuleInit for SpensoSlot {}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::record_usage, on_success)]
#[pymethods]
impl SpensoSlot {
    /// Hash the immutable representation and index label for dictionaries and sets.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> r = sp.Representation.euc(2)
    /// >>> labels = {r("i"): "free index"}
    /// >>> assert labels[r("i")] == "free index"
    fn __hash__(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        self.slot.hash(&mut hasher);
        hasher.finish()
    }

    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        self.to_html(py, None)
    }

    /// Render a compact HTML view of this tensor metadata.
    ///
    /// Parameters
    /// ----------
    /// settings : DisplaySettings, optional
    ///     Index and tensor presentation choices; defaults to DisplaySettings().
    ///
    /// Returns
    /// -------
    /// str
    ///     HTML fragment for display in a notebook or page.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> value = Representation.euc(3)("i")
    /// >>> html = value.to_html()
    #[pyo3(signature = (*, settings=None))]
    fn to_html(
        &self,
        py: Python<'_>,
        settings: Option<crate::display::DisplaySettings>,
    ) -> PyResult<String> {
        crate::display::metadata::slot(py, self.slot, &settings.unwrap_or_default())
    }

    /// The abstract label carried by this slot.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     Symbolic label or integer; not a component coordinate.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> slot = Representation.euc(3)("i")
    /// >>> label = slot.index
    #[getter]
    fn index(&self) -> PythonExpression {
        Atom::from(self.slot.aind).into()
    }

    fn _repr_latex_(&self) -> String {
        crate::display::atom_to_latex(&self.to_expression().expr, &Default::default(), None)
    }

    /// Return a readable object description for inspection.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> slot = sp.Representation.mink(4)("mu")
    /// >>> text = repr(slot)
    fn __repr__(&self) -> String {
        format!("Slot({})", self.__str__())
    }

    /// Return a readable text representation.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import tensor as sp
    /// >>> slot = sp.Representation.mink(4)("mu")
    /// >>> text = str(slot)
    fn __str__(&self) -> String {
        crate::display::colorless_text(&self.slot.to_atom())
    }

    /// The dimensioned space to which this index belongs.
    ///
    /// Returns
    /// -------
    /// Representation
    ///     Includes the duality of the slot.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> slot = Representation.euc(3)("i")
    /// >>> space = slot.representation
    #[getter]
    fn representation(&self) -> SpensoRepresentation {
        SpensoRepresentation {
            representation: self.slot.rep(),
        }
    }

    /// Pair this index label with the dual representation.
    ///
    /// Returns
    /// -------
    /// Slot
    ///     A new slot with the same label.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> slot = Representation.euc(3)("i")
    /// >>> paired = slot.dual()
    fn dual(&self) -> Self {
        SpensoSlot {
            slot: self.slot.dual(),
        }
    }

    /// Create a labeled index in a registered representation.
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Registered representation name.
    /// dimension : int
    ///     Dimension of the index space.
    /// aind : int, str, or Expression
    ///     Abstract index label accepted by the shared tensor-structure parser,
    ///     including numeric, symbolic, tagged named, and scoped indices.
    /// dual : bool, default False
    ///     Whether to use the dual of the named representation.
    ///
    /// Returns
    /// -------
    /// Slot
    ///     The representation and index label together.
    ///
    /// Notes
    /// -----
    /// Use ``Representation.euc(3)("i")`` when working with representation objects.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation, Slot
    /// >>> space = Representation.euc(3)
    /// >>> slot = Slot(space.name.name, 3, "i")
    /// >>> slot == space("i")
    /// True
    #[new]
    #[pyo3(signature =(name,dimension,aind,dual=false))]
    pub fn register_new(
        name: String,
        dimension: usize,
        aind: ConvertibleToAbstractIndex,
        dual: bool,
    ) -> PyResult<Self> {
        let rep = if dual {
            LibraryRep::new_dual(&name).unwrap().new_rep(dimension)
        } else {
            LibraryRep::new_self_dual(&name).unwrap().new_rep(dimension)
        };

        if matches!(aind, ConvertibleToAbstractIndex::Separator) {
            return Err(PyValueError::new_err("separator cannot be an index"));
        }
        let mut slot = rep.slot(expression::index_value(aind, None)?);
        if dual {
            slot = slot.dual();
        }
        Ok(SpensoSlot { slot })
    }

    /// Return symbolic syntax for the representation and index.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     The encoded slot, for use in raw Symbolica expressions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community.tensor import Representation
    /// >>> slot = Representation.euc(3)("i")
    /// >>> encoded = slot.to_expression()
    fn to_expression(&self) -> PythonExpression {
        PythonExpression::from(self.slot.to_atom())
    }
}

#[cfg(feature = "python-stubs")]
submit! {
    PyMethodsInfo {
        struct_id: std::any::TypeId::of::<SpensoName>,
        attrs: &[],
        getters: &[],
        setters: &[],
        file: file!(),
        line: line!(),
        column: column!(),
        methods: &[
            MethodInfo {
                name: "__call__",
                parameters: &[
                    ParameterInfo {
                        name: "args",
                        kind:ParameterKind::VarPositional,
                        default:ParameterDefault::None,
                        type_info: || SpensoSlot::type_input()
                            | SpensoRepresentation::type_input()
                            | ConvertibleToExpression::type_input(),
                    },
                ],
                r#type: MethodType::Instance,
                r#return: TensorExpression::type_output,
                doc: python_doc!("TensorName.__call__"),
                is_async: false,
                deprecated: None,
                type_ignored: None,
                is_overload: true,
            }
        ]
    }
}

#[cfg(feature = "python-stubs")]
pyo3_stub_gen::define_stub_info_gatherer!(stub_info);

#[cfg(test)]
mod tests {
    use super::*;
    use spenso::structure::representation::ExtendibleReps;

    #[test]
    fn tensor_name_bound_vectors_are_composites_and_metadata_stays_scalar() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let representation = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
            let tensor = SpensoName {
                name: spenso::tensor_symbol!("python_bound_tensor"),
            };
            let slot = || {
                Py::new(
                    py,
                    SpensoSlot {
                        slot: representation.slot(AbstractIndex::Normal(9)),
                    },
                )
                .map(Py::into_any)
            };
            let p = FunctionBuilder::new(spenso::vector_symbol!("python_bound_p"))
                .add_arg(representation.to_symbolic([]))
                .finish();
            let q = FunctionBuilder::new(spenso::vector_symbol!("python_bound_q"))
                .add_arg(representation.to_symbolic([]))
                .finish();
            let mut expressions = Vec::new();
            for vector in [&p, &q] {
                for bound_first in [true, false] {
                    let bound = PythonExpression::from(vector.clone())
                        .into_pyobject(py)?
                        .unbind()
                        .into_any();
                    let args = if bound_first {
                        vec![bound, slot()?]
                    } else {
                        vec![slot()?, bound]
                    };
                    let value = tensor.__call__(py, &PyTuple::new(py, args)?)?;
                    let value = value.bind(py).borrow();
                    assert_eq!(value.interface().canonical().order(), 1);
                    assert_eq!(
                        value.interface().logical_slots()[0].aind,
                        PartialIndex::Explicit(AbstractIndex::Normal(9))
                    );
                    assert!(value.name.is_none());
                    assert!(value.name_args.is_empty());
                    expressions.push(value.atom().clone());
                }
            }
            assert_ne!(expressions[0], expressions[2]);
            let nested_tensor = FunctionBuilder::new(tensor.name)
                .add_arg(representation.to_symbolic([]))
                .add_arg(representation.to_symbolic([]))
                .finish();
            let invalid = PyTuple::new(
                py,
                [
                    PythonExpression::from(nested_tensor.clone())
                        .into_pyobject(py)?
                        .unbind()
                        .into_any(),
                    slot()?,
                ],
            )?;
            assert!(tensor.__call__(py, &invalid).is_err());
            let malformed =
                FunctionBuilder::new(spenso::vector_symbol!("python_bound_missing_port"))
                    .add_arg(Atom::num(3))
                    .finish();
            let malformed = PyTuple::new(
                py,
                [
                    PythonExpression::from(malformed)
                        .into_pyobject(py)?
                        .unbind()
                        .into_any(),
                    slot()?,
                ],
            )?;
            assert!(tensor.__call__(py, &malformed).is_err());
            let metadata = FunctionBuilder::new(symbol!("python_bound_scalar"; Scalar))
                .add_arg(nested_tensor)
                .finish();
            let unbound = PyTuple::new(
                py,
                [
                    PythonExpression::from(metadata.clone())
                        .into_pyobject(py)?
                        .unbind()
                        .into_any(),
                    slot()?,
                ],
            )?;
            let value = tensor.__call__(py, &unbound)?;
            let value = value.bind(py).borrow();
            assert_eq!(value.name, Some(tensor.name));
            assert_eq!(value.name_args, vec![metadata]);
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn tensor_name_builds_scalar_and_mixed_structured_expressions() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
            let name = SpensoName {
                name: SPENSO_TAG.tensor_symbol("python_tensor_name_construction"),
            };
            let arguments = PyTuple::new(
                py,
                [
                    PythonExpression::from(Atom::num(11))
                        .into_pyobject(py)?
                        .unbind()
                        .into_any(),
                    Py::new(
                        py,
                        SpensoSlot {
                            slot: representation.slot(AbstractIndex::Normal(41)),
                        },
                    )?
                    .into_any(),
                    Py::new(py, SpensoRepresentation { representation })?.into_any(),
                ],
            )?;
            let expression = name.__call__(py, &arguments)?;
            let expression_ref = expression.bind(py).borrow();
            assert_eq!(expression_ref.interface().canonical().order(), 2);
            assert!(matches!(
                expression_ref.interface().logical_slots()[0].aind,
                PartialIndex::Explicit(AbstractIndex::Normal(41))
            ));
            assert!(matches!(
                expression_ref.interface().logical_slots()[1].aind,
                PartialIndex::Open(_)
            ));
            assert_eq!(expression_ref.name_args, vec![Atom::num(11)]);
            drop(expression_ref);

            let scalar_arguments = PyTuple::new(
                py,
                [PythonExpression::from(Atom::num(13))
                    .into_pyobject(py)?
                    .unbind()
                    .into_any()],
            )?;
            let scalar = name.__call__(py, &scalar_arguments)?;
            assert!(scalar.bind(py).borrow().interface().canonical().is_scalar());
            let descriptor = scalar
                .bind(py)
                .as_any()
                .extract::<ConvertibleToSpensoName>()?;
            assert_eq!(descriptor.0.name, name.name);
            assert_eq!(descriptor.1, vec![Atom::num(13)]);

            let invalid_arguments = PyTuple::new(
                py,
                [
                    Py::new(py, SpensoRepresentation { representation })?.into_any(),
                    PythonExpression::from(Atom::num(17))
                        .into_pyobject(py)?
                        .unbind()
                        .into_any(),
                ],
            )?;
            assert!(name.__call__(py, &invalid_arguments).is_err());

            let vector = SpensoName {
                name: spenso::vector_symbol!("python_vector_name_construction"),
            };
            assert!(vector.__call__(py, &PyTuple::empty(py)).is_err());

            for (name, factory) in [
                (ETS.metric, "g"),
                (ETS.flat, "flat"),
                (ETS.proj, "proj"),
                (AGS.gamma, "dirac_gamma"),
                (AGS.gamma5, "gamma5"),
                (AGS.projm, "projm"),
                (AGS.projp, "projp"),
                (AGS.sigma, "sigma"),
                (CS.f, "color_f"),
                (CS.t, "color_t"),
            ] {
                let error = SpensoName { name }
                    .__call__(py, &PyTuple::empty(py))
                    .expect_err("predefined tensors require their typed factory");
                assert!(error.is_instance_of::<PyTypeError>(py));
                assert!(
                    error
                        .to_string()
                        .contains(&format!("TensorExpression.{factory}"))
                );
                assert!(
                    error
                        .to_string()
                        .contains(&format!("TensorPattern.{factory}"))
                );
            }
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn representation_builds_scalar_invariants_from_its_metadata() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let representation_type = py.get_type::<SpensoRepresentation>();
            let fundamental = representation_type.call_method1("cof", (3,))?;
            let adjoint = representation_type.call_method1("coad", (8,))?;
            let euclidean = representation_type.call_method1("euc", (4,))?;

            let fundamental_representation = fundamental
                .extract::<SpensoRepresentation>()?
                .representation;
            let adjoint_representation = adjoint.extract::<SpensoRepresentation>()?.representation;
            let euclidean_representation =
                euclidean.extract::<SpensoRepresentation>()?.representation;

            let inspect_signature = py.import("inspect")?.getattr("signature")?;
            for (method, expected) in [
                ("casimir", "(degree=2)"),
                ("dynkin_index", "(degree=2)"),
                ("gram", "(degree, other=None)"),
            ] {
                let signature = inspect_signature
                    .call1((fundamental.getattr(method)?,))?
                    .str()?
                    .to_str()?
                    .to_owned();
                assert_eq!(signature, expected);
            }

            let dimension = fundamental
                .getattr("dimension")?
                .extract::<PythonExpression>()?;
            assert_eq!(dimension.expr, Atom::num(3));

            let casimir = fundamental.call_method0("casimir")?;
            assert!(!casimir.is_instance_of::<TensorExpression>());
            assert_eq!(
                casimir.extract::<PythonExpression>()?.expr,
                CS.cas(Atom::num(2), fundamental_representation.to_symbolic([]))
            );

            let degree = Atom::var(symbol!("python_color_invariant_degree"));
            let dynkin_index = fundamental
                .call_method1("dynkin_index", (PythonExpression::from(degree.clone()),))?;
            assert!(!dynkin_index.is_instance_of::<TensorExpression>());
            assert_eq!(
                dynkin_index.extract::<PythonExpression>()?.expr,
                CS.idx(degree.clone(), fundamental_representation.to_symbolic([]))
            );

            let self_gram = fundamental.call_method1("gram", (3,))?;
            assert!(!self_gram.is_instance_of::<TensorExpression>());
            assert_eq!(
                self_gram.extract::<PythonExpression>()?.expr,
                CS.gram(
                    Atom::num(3),
                    fundamental_representation.to_symbolic([]),
                    fundamental_representation.to_symbolic([]),
                )
            );

            let mixed_gram = fundamental
                .call_method1("gram", (PythonExpression::from(degree.clone()), &adjoint))?;
            assert_eq!(
                mixed_gram.extract::<PythonExpression>()?.expr,
                CS.gram(
                    degree,
                    fundamental_representation.to_symbolic([]),
                    adjoint_representation.to_symbolic([]),
                )
            );

            assert_eq!(
                euclidean
                    .call_method0("casimir")?
                    .extract::<PythonExpression>()?
                    .expr,
                CS.cas(Atom::num(2), euclidean_representation.to_symbolic([]))
            );
            Ok(())
        })
        .unwrap();
    }
}
