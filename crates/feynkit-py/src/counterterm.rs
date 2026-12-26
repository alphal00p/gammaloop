use std::collections::BTreeMap;

use feynkit_counterterm::{
    CountertermExtractor, CountertermLaurent, CountertermRequest, LaurentKey, OverallFactor,
};
use feynkit_graph::{EdgeId, FeynmanDiagram};
use feynkit_model::Model;
use idenso::dirac::BmhvSpaces;
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::subgraph::SuBitGraph;
use pyo3::exceptions::PyValueError;
use pyo3::types::{PyDict, PyDictMethods, PyModule, PyModuleMethods};
use pyo3::{Bound, Py, PyResult, Python, pyclass, pymethods};
use spenso::structure::partial::PartialStructure;
use spynso3::expression::TensorExpression;
use symbolica::api::python::{ConvertibleToExpression, PythonExpression};
use symbolica::atom::{Atom, AtomView, Symbol};

#[cfg(feature = "python_stubgen")]
use pyo3_stub_gen_derive::{gen_stub_pyclass, gen_stub_pymethods};

use crate::error;

/// Local ultraviolet data of a graph: a Laurent series in ``eps`` whose
/// coefficients are polynomials in the evanescent tag ``eta``.
///
/// ``T G = (i/(16 pi^2))^L sum_(r, k) c[r, k] eta^r eps^k + O(eps^(K+1))``,
/// with ``T`` the Taylor operator to the superficial degree of divergence,
/// ``L`` the loop count and ``K`` the highest power kept. Every coefficient
/// is a tensor expression with the open ports of the graph (external indices,
/// spinor ends, colour indices and external momenta) in Idenso's BMHV
/// canonical form. ``r`` is the total power of ``eta`` in a term: ``dh = -2 eta``
/// from closed hatted cycles plus the power of ``eta`` of a coupling that holds
/// it; every other ``d`` is ``4 - 2 eps``. Returned by
/// :meth:`FeynmanDiagram.extract_counterterm`.
///
/// Examples
/// --------
/// The evanescent toy subgraph ``int qhat^2 / ((k^2 - m^2)(q^2 - m^2))``:
///
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> diagram = model.process(["phi", "phi"], ["phi", "phi"]).generate_diagrams(loops=1).diagrams[0]
/// >>> numerator = E("gammalooprs::Q(5,spenso::mink(toy::dh,toy::c))^2")
/// >>> laurent = diagram.extract_counterterm(numerator=numerator, overall_factor=False,
/// ...     dimension=S("toy::d"), hat_dimension=S("toy::dh"), epsilon=S("toy::eps"), tag=S("toy::eta"))
/// >>> n0, n1 = laurent.n0(), laurent.n1()  # qhat^2/3 and q^2/6 - m^2
/// >>> assert laurent.poles_independent_of(E("feynkit_counterterm::mUV"))
#[cfg_attr(feature = "python_stubgen", gen_stub_pyclass)]
#[pyclass(
    name = "CountertermLaurent",
    module = "symbolica.community.hepkit",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyCountertermLaurent {
    pub(crate) inner: CountertermLaurent,
    pub(crate) spaces: BmhvSpaces,
}

/// The arguments of :meth:`FeynmanDiagram.extract_counterterm`.
pub(crate) struct CountertermArguments {
    pub(crate) forest_element: Option<SuBitGraph>,
    pub(crate) uv_mass: Option<Atom>,
    pub(crate) loop_order: usize,
    pub(crate) numerator: Option<Atom>,
    pub(crate) edge_powers: BTreeMap<usize, isize>,
    pub(crate) couplings: Vec<(Atom, Atom)>,
    pub(crate) max_eps_power: Option<i32>,
    pub(crate) overall_factor: bool,
    pub(crate) dimension: Option<Atom>,
    pub(crate) hat_dimension: Option<Atom>,
    pub(crate) epsilon: Option<Atom>,
    pub(crate) tag: Option<Atom>,
    pub(crate) scale: Option<Atom>,
    pub(crate) max_split_gammas: usize,
}

fn symbol_of(value: Option<&Atom>, name: &str) -> PyResult<Option<Symbol>> {
    value
        .map(|value| match value.as_view() {
            AtomView::Var(var) => Ok(var.get_symbol()),
            _ => Err(PyValueError::new_err(format!("{name} must be a symbol"))),
        })
        .transpose()
}

impl PyCountertermLaurent {
    /// The extractor of the model's regularisation block, with the symbols of
    /// `arguments` overriding it.
    fn extractor(
        model: &Model,
        arguments: &CountertermArguments,
    ) -> PyResult<CountertermExtractor> {
        let d = symbol_of(arguments.dimension.as_ref(), "dimension")?;
        let dh = symbol_of(arguments.hat_dimension.as_ref(), "hat_dimension")?;
        let eps = symbol_of(arguments.epsilon.as_ref(), "epsilon")?;
        let eta = symbol_of(arguments.tag.as_ref(), "tag")?;
        let declared = CountertermExtractor::from_model(model);
        let mut extractor = match (declared, d, dh, eps, eta) {
            (_, Some(d), Some(dh), Some(eps), Some(eta)) => CountertermExtractor::new(
                BmhvSpaces::new(d, dh).map_err(|e| error::counterterm(e.into()))?,
                eps,
                eta,
            ),
            (Ok(declared), d, dh, eps, eta) => {
                let spaces = BmhvSpaces::new(
                    d.unwrap_or(declared.spaces().full()),
                    dh.unwrap_or(declared.spaces().hat()),
                )
                .map_err(|e| error::counterterm(e.into()))?;
                let scale = declared.renormalization_scale().clone();
                CountertermExtractor::new(
                    spaces,
                    eps.unwrap_or(declared.epsilon()),
                    eta.unwrap_or(declared.tag()),
                )
                .with_renormalization_scale(scale)
            }
            (Err(missing), ..) => {
                return Err(error::counterterm(missing));
            }
        };
        if let Some(mass) = &arguments.uv_mass {
            extractor = extractor.with_uv_mass(mass.clone());
        }
        if let Some(scale) = &arguments.scale {
            extractor = extractor.with_renormalization_scale(scale.clone());
        }
        Ok(extractor)
    }

    /// Run the extraction for :meth:`FeynmanDiagram.extract_counterterm`.
    pub(crate) fn extract(
        diagram: &FeynmanDiagram,
        arguments: CountertermArguments,
    ) -> PyResult<Self> {
        let extractor = Self::extractor(diagram.model(), &arguments)?;
        let mut request = CountertermRequest::new(arguments.loop_order)
            .with_max_split_gammas(arguments.max_split_gammas)
            .with_overall_factor(if arguments.overall_factor {
                OverallFactor::Included
            } else {
                OverallFactor::Omitted
            })
            .with_edge_powers(
                arguments
                    .edge_powers
                    .into_iter()
                    .map(|(edge, power)| (EdgeId(edge), power))
                    .collect(),
            );
        if let Some(forest_element) = arguments.forest_element {
            request = request.with_forest_element(forest_element);
        }
        if let Some(numerator) = arguments.numerator {
            request = request.with_numerator(numerator);
        }
        for (coupling, value) in arguments.couplings {
            request = request.with_coupling_value(coupling, value);
        }
        if let Some(power) = arguments.max_eps_power {
            request = request.with_max_eps_power(power);
        }
        // A panic of a dependency on an unforeseen input becomes the binding's
        // error type instead of a `PanicException` that is no `Exception`.
        let laurent = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            extractor
                .extract(diagram, &request)
                .map_err(error::counterterm)
        }))
        .map_err(|panic| {
            let message = panic
                .downcast_ref::<String>()
                .map(String::as_str)
                .or_else(|| panic.downcast_ref::<&str>().copied())
                .unwrap_or("unknown panic");
            error::CountertermError::new_err(format!(
                "internal failure of the extraction: {message}"
            ))
        })??;
        Ok(Self {
            inner: laurent,
            spaces: *extractor.spaces(),
        })
    }

    fn wrap(&self, inner: CountertermLaurent) -> Self {
        Self {
            inner,
            spaces: self.spaces,
        }
    }

    fn tensor(
        py: Python<'_>,
        tensor: SymbolicTensor<PartialStructure>,
    ) -> PyResult<Py<TensorExpression>> {
        TensorExpression::from_structured(py, tensor)
    }

    fn zero(py: Python<'_>) -> PyResult<Py<TensorExpression>> {
        Self::tensor(
            py,
            SymbolicTensor::infer(Atom::Zero).map_err(|e| error::counterterm(e.into()))?,
        )
    }
}

#[cfg_attr(feature = "python_stubgen", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python_stubgen"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyCountertermLaurent {
    /// The loop count ``L`` (the power of ``i/(16 pi^2)``).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> assert laurent.loops == 1
    #[getter]
    fn loops(&self) -> usize {
        self.inner.loops()
    }

    /// The highest power of ``eps`` kept.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> assert laurent.max_eps_power == 0
    #[getter]
    fn max_eps_power(&self) -> i32 {
        self.inner.max_eps_power()
    }

    /// The coefficient ``c[tag, eps]`` of ``eta^tag eps^eps`` (zero if absent).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> pole = laurent.coefficient(0, -1)
    ///
    /// Parameters
    /// ----------
    /// tag : int
    ///     Power of the evanescent tag ``eta``.
    /// eps : int
    ///     Power of ``eps``.
    fn coefficient(&self, py: Python<'_>, tag: u32, eps: i32) -> PyResult<Py<TensorExpression>> {
        match self.inner.coefficient(LaurentKey { tag, eps }) {
            Some(value) => Self::tensor(py, value.clone()),
            None => Self::zero(py),
        }
    }

    /// The non-zero coefficients as a dictionary ``{(tag, eps): TensorExpression}``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> keys = sorted(laurent.coefficients())
    fn coefficients<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        for (key, value) in self.inner.coefficients() {
            dict.set_item((key.tag, key.eps), Self::tensor(py, value.clone())?)?;
        }
        Ok(dict)
    }

    /// ``N_0``: the residue of the pole at ``eta = 0`` with its complete
    /// ``d``-dimensional structure (one-loop results only).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> n0 = laurent.n0()
    fn n0(&self, py: Python<'_>) -> PyResult<Py<TensorExpression>> {
        Self::tensor(py, self.inner.n0().map_err(error::counterterm)?)
    }

    /// ``N_1``: the coefficient of ``eta/eps`` (one-loop results only),
    /// optionally physically projected (hatted external quantities set to
    /// zero, full ports four-dimensional), as the recipe uses it for graphs
    /// with a ghost-number-one vertex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> n1 = laurent.n1(projected=True)
    ///
    /// Parameters
    /// ----------
    /// projected : bool, default False
    ///     Apply the physical projection.
    #[pyo3(signature = (*, projected=false))]
    fn n1(&self, py: Python<'_>, projected: bool) -> PyResult<Py<TensorExpression>> {
        let n1 = self.inner.n1().map_err(error::counterterm)?;
        let n1 = if projected {
            self.spaces
                .physical_projection(&n1)
                .map_err(|e| error::counterterm(e.into()))?
        } else {
            n1
        };
        Self::tensor(py, n1)
    }

    /// ``K``: ``eta -> eps`` first, then the pole part (a series in ``eps``).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> poles = laurent.k()
    fn k(&self) -> PyResult<Self> {
        Ok(self.wrap(self.inner.k().map_err(error::counterterm)?))
    }

    /// ``K_f``: the pole part at fixed ``eta``, ``eta`` kept.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> poles = laurent.k_f()
    fn k_f(&self) -> PyResult<Self> {
        Ok(self.wrap(self.inner.k_f().map_err(error::counterterm)?))
    }

    /// ``K_eta``: ``K_f`` followed by ``eta -> eps`` (local finite terms kept).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> local = laurent.k_eta()
    fn k_eta(&self) -> PyResult<Self> {
        Ok(self.wrap(self.inner.k_eta().map_err(error::counterterm)?))
    }

    /// The physical projection of every coefficient (the tag is kept).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> projected = laurent.physical_projection()
    fn physical_projection(&self) -> PyResult<Self> {
        Ok(self.wrap(
            self.inner
                .physical_projection(&self.spaces)
                .map_err(error::counterterm)?,
        ))
    }

    /// Whether no pole coefficient contains ``expression`` (for the auxiliary
    /// mass: the locality check, ``M_UV`` cancels in ``K T G``).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> assert laurent.poles_independent_of(E("feynkit_counterterm::mUV"))
    ///
    /// Parameters
    /// ----------
    /// expression : Expression
    ///     A symbol or subexpression.
    fn poles_independent_of(&self, expression: ConvertibleToExpression) -> bool {
        self.inner
            .poles_independent_of(expression.to_expression().expr.as_view())
    }

    /// ``sum c[r, k] eta^r eps^k`` without the loop factor.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> series = laurent.to_expression()
    fn to_expression(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner.to_expression(),
        }
    }

    /// The sum of two results (for example the graphs of one class).
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> doubled = laurent + laurent
    ///
    /// Parameters
    /// ----------
    /// other : CountertermLaurent
    ///     A result with the same loop count and symbols.
    fn __add__(&self, other: &Self) -> PyResult<Self> {
        Ok(self.wrap(
            self.inner
                .try_add(&other.inner)
                .map_err(error::counterterm)?,
        ))
    }

    /// Readable form ``(i/(16 pi^2))^L [...] + O(eps^(K+1))``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> text = str(laurent)
    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    /// Summary with the loop count and the keys of the coefficients.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``CountertermLaurent`` class example:
    ///
    /// >>> text = repr(laurent)
    fn __repr__(&self) -> String {
        let keys = self
            .inner
            .coefficients()
            .map(|(key, _)| (key.tag, key.eps))
            .collect::<Vec<_>>();
        format!(
            "CountertermLaurent(loops={}, max_eps_power={}, coefficients(eta, eps)={:?})",
            self.inner.loops(),
            self.inner.max_eps_power(),
            keys
        )
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyCountertermLaurent>()
}
