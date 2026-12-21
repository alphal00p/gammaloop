use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyModule};
use spenso::structure::representation::{LibraryRep, Representation};
use spenso::structure::slot::IsAbstractSlot;
use spynso3::SpensoModule;
use spynso3::structure::{SpensoRepresentation, SpensoSlot};
use std::ffi::CString;
use std::process::Command;
use std::{env, thread};
use symbolica::api::python::{PythonExpression, PythonPrint, SymbolicaCommunityModule};
use symbolica::atom::{Atom, AtomView};
use symbolica::symbol;

fn spenso_module<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyModule>> {
    SpensoModule::initialize(py)?;
    let module = PyModule::new(py, "spenso")?;
    SpensoModule::register_module(&module)?;
    Ok(module)
}

fn logical_representations(
    expression: &Bound<'_, PyAny>,
) -> PyResult<Vec<Representation<LibraryRep>>> {
    expression
        .getattr("axes")?
        .extract::<Vec<SpensoRepresentation>>()
        .map(|representations| {
            representations
                .into_iter()
                .map(|representation| representation.representation)
                .collect()
        })
}

fn logical_slot_representations(
    expression: &Bound<'_, PyAny>,
) -> PyResult<Vec<Representation<LibraryRep>>> {
    expression
        .getattr("axes")?
        .extract::<Vec<SpensoSlot>>()
        .map(|slots| slots.into_iter().map(|slot| slot.slot.rep()).collect())
}

fn symbolic_argument_count(expression: &Bound<'_, PyAny>) -> PyResult<usize> {
    let expression = expression
        .call_method0("to_expression")?
        .extract::<PythonExpression>()?;
    let AtomView::Fun(function) = expression.expr.as_view() else {
        panic!("a predefined tensor factory did not produce a function")
    };
    Ok(function.iter().count())
}

#[test]
fn typed_factories_expose_logical_interfaces_without_key_arguments() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let module = spenso_module(py)?;
        let tensor_expression = module.getattr("TensorExpression")?;
        let representation = module.getattr("Representation")?;

        let coad8 = representation
            .call_method1("coad", (8,))?
            .extract::<SpensoRepresentation>()?
            .representation;
        let cof_object = representation.call_method1("cof", (3,))?;
        let cof3 = cof_object.extract::<SpensoRepresentation>()?.representation;
        let coaf3 = cof_object
            .call_method0("dual")?
            .extract::<SpensoRepresentation>()?
            .representation;

        let f = tensor_expression.call_method1("color_f", (8,))?;
        assert_eq!(logical_representations(&f)?, vec![coad8, coad8, coad8]);
        assert_eq!(symbolic_argument_count(&f)?, 3);

        let t = tensor_expression.call_method1("color_t", (8, 3))?;
        let expected_t = vec![coad8, cof3, coaf3];
        assert_eq!(logical_representations(&t)?, expected_t);
        assert_eq!(symbolic_argument_count(&t)?, 3);

        let indexed = t.call1(("a", "i", "j"))?;
        assert_eq!(logical_slot_representations(&indexed)?, expected_t);
        let error = t
            .call1(("a", "i"))
            .expect_err("the typed tensor must retain its fixed arity");
        assert!(error.is_instance_of::<PyValueError>(py));
        Ok(())
    })
    .unwrap();
}

#[test]
fn predefined_names_are_heads_and_user_names_remain_constructible() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let module = spenso_module(py)?;
        let tensor_name = module.getattr("TensorName")?;
        let representation = module
            .getattr("Representation")?
            .call_method1("euc", (2,))?;

        let predefined = tensor_name.call_method0("color_t")?;
        let error = predefined
            .call1(())
            .expect_err("predefined heads must use their typed factory");
        assert!(error.is_instance_of::<PyTypeError>(py));
        assert!(error.to_string().contains("TensorExpression.color_t"));

        let globals = PyDict::new(py);
        globals.set_item("spenso", &module)?;
        let source = CString::new("user_name = spenso.TensorName('A')").unwrap();
        py.run(source.as_c_str(), Some(&globals), None)?;
        let user_name = globals
            .get_item("user_name")?
            .expect("the Python snippet must define user_name");
        let expression = user_name.call1((&representation,))?;
        assert_eq!(expression.getattr("rank")?.extract::<usize>()?, 1);
        Ok(())
    })
    .unwrap();
}

#[test]
fn public_patterns_match_canonicalized_builtin_tensors() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let module = spenso_module(py)?;
        let tensor_expression = module.getattr("TensorExpression")?;
        let tensor_pattern = module.getattr("TensorPattern")?;

        let pattern = tensor_pattern.call_method1(
            "color_t",
            (
                PythonExpression::from(Atom::var(symbol!("factory_adjoint_dimension_"))),
                PythonExpression::from(Atom::var(symbol!("factory_fundamental_dimension_"))),
                PythonExpression::from(Atom::var(symbol!("factory_adjoint_index_"))),
                PythonExpression::from(Atom::var(symbol!("factory_fundamental_index_"))),
                PythonExpression::from(Atom::var(symbol!("factory_antifundamental_index_"))),
            ),
        )?;
        let target = tensor_expression
            .call_method1("color_t", (8, 3))?
            .call1(("a", "i", "j"))?
            .call_method0("to_expression")?;
        let replaced = target
            .call_method1("replace", (pattern, 37))?
            .extract::<PythonExpression>()?;
        assert_eq!(replaced.expr, Atom::num(37));

        let ports = PyList::new(
            py,
            [PythonExpression::from(Atom::var(symbol!(
                "factory_pattern_ports___"
            )))],
        )?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("ports", ports)?;
        let any_tensor =
            tensor_pattern.call_method("any", ("factory_pattern_head_",), Some(&kwargs))?;
        let replaced = target
            .call_method1("replace", (any_tensor, 41))?
            .extract::<PythonExpression>()?;
        assert_eq!(replaced.expr, Atom::num(41));
        Ok(())
    })
    .unwrap();
}

#[test]
fn unresolved_factory_ports_survive_composition() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let module = spenso_module(py)?;
        let tensor_expression = module.getattr("TensorExpression")?;

        let generator = tensor_expression.call_method1("color_t", (8, 3))?;
        let gamma = tensor_expression.call_method1("dirac_gamma", (4,))?;
        let outer = generator.call_method1("outer", (&gamma,))?;
        let indexed = outer.call1(("a", "i", "j", "r", "s", "mu"))?;
        assert_eq!(indexed.getattr("rank")?.extract::<usize>()?, 6);

        let minkowski = module
            .getattr("Representation")?
            .call_method1("mink", (4,))?;
        let globals = PyDict::new(py);
        globals.set_item("spenso", &module)?;
        let source =
            CString::new("factory_vector = spenso.TensorName('factory_contraction_vector')")
                .unwrap();
        py.run(source.as_c_str(), Some(&globals), None)?;
        let vector = globals
            .get_item("factory_vector")?
            .expect("the Python snippet must define factory_vector")
            .call1((&minkowski,))?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("left", 2)?;
        kwargs.set_item("right", 0)?;
        let contracted = gamma.call_method("contract_ports", (vector,), Some(&kwargs))?;
        let indexed = contracted.call1(("r", "s"))?;
        assert_eq!(indexed.getattr("rank")?.extract::<usize>()?, 2);

        let euclidean = module
            .getattr("Representation")?
            .call_method1("euc", (4,))?;
        let flat = tensor_expression.call_method1("flat", (&euclidean,))?;
        let scaled = flat.call_method1("__rmul__", (2,))?;
        assert_eq!(
            scaled
                .call1(("i", "j"))?
                .getattr("rank")?
                .extract::<usize>()?,
            2
        );
        assert!(
            flat.call_method0("trace")?
                .getattr("is_scalar")?
                .is_truthy()?
        );
        let outer = gamma.call_method1("outer", (&flat,))?;
        assert_eq!(
            outer
                .call1(("mu", "r", "s", "i", "j"))?
                .getattr("rank")?
                .extract::<usize>()?,
            5
        );
        Ok(())
    })
    .unwrap();
}

#[test]
fn metric_factory_accepts_dual_ports_and_preserves_logical_order() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let module = spenso_module(py)?;
        let factory = module.getattr("TensorExpression")?;
        let fundamental = module
            .getattr("Representation")?
            .call_method1("cof", (3,))?;
        let dual = fundamental.call_method0("dual")?;
        for (left, right) in [(&fundamental, &dual), (&dual, &fundamental)] {
            let metric = factory.call_method1("g", (left, right))?;
            let expected = vec![
                left.extract::<SpensoRepresentation>()?.representation,
                right.extract::<SpensoRepresentation>()?.representation,
            ];
            assert_eq!(logical_representations(&metric)?, expected);
            assert_eq!(
                logical_slot_representations(&metric.call1(("i", "j"))?)?,
                expected
            );
            let kwargs = PyDict::new(py);
            kwargs.set_item("rank_one", false)?;
            let trace = metric
                .call1(("i", "i"))?
                .call_method("contract", (), Some(&kwargs))?
                .call_method0("to_expression")?
                .extract::<PythonExpression>()?;
            assert_eq!(trace.expr, Atom::num(3));
        }
        Ok(())
    })
    .unwrap();
}

#[test]
fn metric_factory_rejects_different_concrete_and_symbolic_spaces() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let module = spenso_module(py)?;
        let factory = module.getattr("TensorExpression")?;
        let representation = module.getattr("Representation")?;
        let concrete = representation.call_method1("cof", (3,))?;
        let n = representation.call_method1(
            "cof",
            (PythonExpression::from(Atom::var(symbol!(
                "metric_dimension_n"
            ))),),
        )?;
        let m = representation.call_method1(
            "cof",
            (PythonExpression::from(Atom::var(symbol!(
                "metric_dimension_m"
            ))),),
        )?;
        for (left, right) in [
            (concrete.clone(), representation.call_method1("cof", (4,))?),
            (concrete.clone(), representation.call_method1("coad", (3,))?),
            (n.clone(), m.call_method0("dual")?),
            (n.clone(), concrete.call_method0("dual")?),
        ] {
            let error = factory
                .call_method1("g", (&left, &right))
                .expect_err("metric dimensions and representation spaces must match exactly");
            assert!(error.is_instance_of::<PyValueError>(py));
        }
        assert!(
            factory
                .call_method1("g", (&n, n.call_method0("dual")?))
                .is_ok()
        );
        Ok(())
    })
    .unwrap();
}

#[test]
fn components_preserve_generated_identities_and_logical_order() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let globals = PyDict::new(py);
        globals.set_item("spenso", spenso_module(py)?)?;
        py.run(
            c"
euc = spenso.Representation.euc(2)
bis = spenso.Representation.bis(4)
name = spenso.TensorName('component_identity_matrix')
expr = name(bis, euc)
before = expr.to_expression()
interface = expr.structure.axes
components = expr.components()
assert len(components) == 8
assert len(set(str(x) for x in components)) == 8
assert components == expr.components()
assert components == name(bis('j'), euc('i')).components()
assert components == name(bis('l'), euc('k')).components()
assert expr.to_expression() == before
assert expr.structure.axes == interface

# Contracting one axis must select the same component identities and order.
selector = spenso.Tensor.dense(
    spenso.TensorName('component_selector')(bis), [0.0, 0.0, 1.0, 0.0]
)
network = name(bis('j'), euc('i')) * selector('j')
network.execute()
selected = network.result_tensor()[:]
assert all((x - y).expand() == 0 for x, y in zip(selected, components[4:6]))

# Scalar contractions return a one-element list, using the same generated atoms.
v = spenso.TensorName('component_identity_vector')
vector = v(euc).components()
scalar = (v(euc('i')) * v(euc('i'))).components()
assert len(scalar) == 1
assert (scalar[0] - sum(x*x for x in vector)).expand() == 0
",
            Some(&globals),
            None,
        )?;
        Ok(())
    })
    .unwrap();
}

#[test]
fn components_resolve_library_values_and_compound_expressions() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let globals = PyDict::new(py);
        globals.set_item("spenso", spenso_module(py)?)?;
        py.run(
            c"
euc = spenso.Representation.euc(2)
bis = spenso.Representation.bis(4)
name = spenso.TensorName('component_library_matrix')
expr = name(bis, euc)
lib = spenso.TensorLibrary()
values = [float(i) for i in range(8)]
tensor = spenso.Tensor.dense(expr, values)
tensor = tensor.to_sparse()
lib.register(tensor)
assert expr.components(library=lib) == values
assert name(bis('j'), euc('i')).components(library=lib) == values
assert (2 * expr).components(library=lib) == [2*x for x in values]

# Built-in values and sparse zeros retain the ordinary network result types.
mink = spenso.Representation.mink(4)
metric = mink.g('mu', 'nu').components(library=spenso.TensorLibrary.hep_lib())
assert metric == [1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1]
assert all(isinstance(x, float) for x in metric)
exact_metric = mink.g('mu', 'nu').components(library=spenso.TensorLibrary.hep_lib_atom())
assert exact_metric == [1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1]
assert all(isinstance(x, type(spenso.TensorExpression(1).to_expression())) for x in exact_metric)

# A symbolic library entry keeps exact coefficients and input identities.
symbols = spenso.TensorName('component_exact_input')(euc).components()
exact = [symbols[0] / 3, symbols[1] / 7]
exact_name = spenso.TensorName('component_exact_library')
lib.register(spenso.Tensor.dense(exact_name(euc), exact))
assert exact_name(euc).components(library=lib) == exact

# Components of an unknown, unbounded tensor cannot be enumerated.
try:
    name(spenso.Representation.euc('component_dimension')).components()
except (ValueError, RuntimeError):
    pass
else:
    raise AssertionError('symbolic dimensions must reject component enumeration')
",
            Some(&globals),
            None,
        )?;
        Ok(())
    })
    .unwrap();
}

#[test]
fn inverse_squares_are_scalars_whose_label_outer_tensors_may_reuse() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let globals = PyDict::new(py);
        globals.set_item("spenso", spenso_module(py)?)?;
        py.run(
            c"
euc = spenso.Representation.euc(2)
q = spenso.TensorName('inverse_square_q')
r = spenso.TensorName('inverse_square_r')
lib = spenso.TensorLibrary()
lib.register(spenso.Tensor.dense(q(euc), [3.0, 4.0]))
lib.register(spenso.Tensor.dense(r(euc), [1.0, 2.0]))

def close(actual, expected):
    assert len(actual) == len(expected), (actual, expected)
    assert all(abs(float(x) - y) <= 1e-15 for x, y in zip(actual, expected)), (actual, expected)

# 1/(q.q) with q.q = 3*3 + 4*4 = 25.
inverse = q(euc('i')) ** -2
assert inverse.is_scalar
close(inverse.components(library=lib), [1 / 25])

# The inverse closes its pair, so a tensor beside it may reuse the label.
beside = inverse * r(euc('i'))
assert beside.rank == 1
close(beside.components(library=lib), [1 / 25, 2 / 25])
contracted = beside * r(euc('i'))
assert contracted.is_scalar
close(contracted.components(library=lib), [5 / 25])

# An odd negative power keeps an open index and has no inverse.
try:
    q(euc('i')) ** -1
except Exception as error:
    assert 'even integer exponent' in str(error), error
else:
    raise AssertionError('an odd negative tensor power must be refused')
",
            Some(&globals),
            None,
        )?;
        Ok(())
    })
    .unwrap();
}

#[test]
fn plain_expression_networks_admit_compact_ports_like_tensor_expressions() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let globals = PyDict::new(py);
        globals.set_item("spenso", spenso_module(py)?)?;
        py.run(
            c"
euc = spenso.Representation.euc(2)
a = spenso.TensorName('compact_network_a')
q = spenso.TensorName('compact_network_q')
lib = spenso.TensorLibrary()
lib.register(spenso.Tensor.dense(a(euc, euc), [1.0, 2.0, 3.0, 4.0]))
lib.register(spenso.Tensor.dense(q(euc), [3.0, 4.0]))

def values(network):
    return [float(x) for x in network.to_tensor(lib)[:]]

# Compact ports chain as matrix products: A^3 = [[37, 54], [81, 118]] for A = [[1, 2], [3, 4]].
# q^3 = (q.q) q = (75, 100), and q^2 = q.q = 25.
vector = q(euc).to_expression()
parse = type(vector).parse
dot, metric = parse('spenso::dot'), parse('spenso::g')
for expression, rank, expected in [
    (a(euc, euc).to_expression(), 2, [1, 2, 3, 4]),
    (a(euc, euc).to_expression() ** 3, 2, [37, 54, 81, 118]),
    (vector ** 3, 1, [75, 100]),
    (vector ** 2, 0, [25]),
    # A powered operand of a compact dot or metric is lowered first: (q.q) q.q = 625.
    (dot(vector, vector), 0, [25]),
    (dot(vector ** 3, vector), 0, [625]),
    (metric(vector ** 3, euc('j').to_expression()), 1, [75, 100]),
]:
    raw = spenso.TensorNetwork(expression, lib)
    typed = spenso.TensorNetwork(spenso.TensorExpression(expression), lib)
    assert raw.rank == typed.rank == rank, (expression, raw.rank, typed.rank)
    assert values(raw) == values(typed) == expected, (expression, values(raw), values(typed))

# Both routes refuse what the typed route refuses, with the same ValueError.
for expression in [a(euc, euc).to_expression() ** -1, a(euc, euc('j')).to_expression() ** 3]:
    messages = []
    for build in [lambda: spenso.TensorNetwork(expression, lib),
                  lambda: spenso.TensorNetwork(spenso.TensorExpression(expression), lib)]:
        try:
            build()
        except ValueError as error:
            messages.append(str(error))
        else:
            raise AssertionError(f'{expression} must be refused')
    assert messages[0] == messages[1], messages
",
            Some(&globals),
            None,
        )?;
        Ok(())
    })
    .unwrap();
}

#[test]
fn print_templates_replace_complete_tensor_displays() -> PyResult<()> {
    Python::initialize();
    Python::attach(|py| {
        let spenso = spenso_module(py)?;
        let globals = PyDict::new(py);
        globals.set_item("spenso", &spenso)?;
        globals.set_item("Print", py.get_type::<PythonPrint>())?;
        let source = CString::new(
            r#"
R = spenso.Representation.euc(3)

J = spenso.TensorName("print_template::J", print=Print.text("J").bar().subscript(Print.arg(0)))
current = J(2, R("i"))
assert current.to_latex() == r"$$\bar{J}_{2}$$", current.to_latex()

p = spenso.TensorName.vector("print_template::p", print=Print.text("p").vec())
momentum = p(R("i"))
assert momentum.to_latex() == r"$$\vec{p}$$", momentum.to_latex()
assert "→" in momentum._repr_html_(), momentum._repr_html_()

def display(expression, **settings):
    if len(expression) == 1:
        return Print.text("K").hat()
    return None

K = spenso.TensorName("print_template::K", print=display)
assert K(R("i")).to_latex() == r"$$\hat{K}$$", K(R("i")).to_latex()
assert r"\hat" not in K(R("i"), R("j")).to_latex()

try:
    spenso.TensorName("print_template::invalid", print=3)
except TypeError as error:
    assert "Print template" in str(error)
else:
    raise AssertionError("an integer is not a display")
"#,
        )
        .unwrap();
        py.run(source.as_c_str(), Some(&globals), None)
    })
}

#[test]
fn tensor_names_keep_their_notation_in_plain_expressions() -> PyResult<()> {
    Python::initialize();
    Python::attach(|py| {
        let spenso = spenso_module(py)?;
        let globals = PyDict::new(py);
        globals.set_item("spenso", &spenso)?;
        globals.set_item("Print", py.get_type::<PythonPrint>())?;
        globals.set_item("Expression", py.get_type::<PythonExpression>())?;
        let source = CString::new(
            r#"
mink = spenso.Representation.mink(4)
p = spenso.TensorName("plain_notation::p")
Q = spenso.TensorName.vector("plain_notation::Q")
bar = {"typst": "macron(J)", "latex": r"\bar{J}"}
J = spenso.TensorName.vector("plain_notation::Jbar", print=bar)
v = spenso.TensorName.vector(
    "plain_notation::v_arrow", print={"typst": "arrow(v)", "latex": r"\vec{v}"}
)
b = spenso.TensorName.vector(
    "plain_notation::v_bold", print={"typst": "bold(v)", "latex": r"\mathbf{v}"}
)

# A plain Expression shows tensor notation in MathML and Typst.
rank_two = p(mink("mu"), mink("nu")).to_expression()
assert "mink" not in rank_two._repr_html_(), rank_two._repr_html_()
assert "mink" not in rank_two.to_typst(), rank_two.to_typst()
# Text that is read back keeps the call.
assert "mink" in str(rank_two), str(rank_two)
assert Expression.parse(rank_two.format_plain()) == rank_two

component = Expression.parse("plain_notation::Q(2, spenso::cind(0))")
html = component._repr_html_()
assert "cind" not in html and ">Q<" in html and "<mn>0</mn>" in html, html
assert component.to_typst().count("Q") == 1 and "cind" not in component.to_typst()
assert Expression.parse(component.format_plain()) == component

# Heads named in LaTeX and Typst keep their shape in MathML, also as components.
for name, typst, latex, mathml, stripped in [
    (J, "macron(J)", r"\bar{J}", "‾", "Jbar"),
    (v, "arrow(v)", r"\vec{v}", '<mo stretchy="true">→</mo>', "v_arrow"),
    (b, "bold(v)", r"\mathbf{v}", 'mathvariant="bold"', "v_bold"),
]:
    indexed = name(mink("mu"))
    assert typst in indexed.to_typst(), indexed.to_typst()
    assert latex in indexed.to_latex(), indexed.to_latex()
    assert typst in indexed.to_expression().to_typst(), indexed.to_expression().to_typst()
    for html in [indexed._repr_html_(), indexed.to_expression()._repr_html_()]:
        assert mathml in html and stripped not in html, html
    symbol = Expression.parse(f"plain_notation::{stripped}(spenso::cind(0))")
    html = symbol._repr_html_()
    assert mathml in html and "cind" not in html and stripped not in html, html

# Repeated declarations return the same name, with or without their notation.
assert spenso.TensorName.vector("plain_notation::Jbar", print=bar)(mink("mu")).to_expression() == J(mink("mu")).to_expression()
assert spenso.TensorName("plain_notation::p")(mink("mu")).to_expression() == p(mink("mu")).to_expression()
assert spenso.TensorName.vector("plain_notation::Q")(mink("mu")).to_expression() == Q(mink("mu")).to_expression()
try:
    spenso.TensorName.vector("plain_notation::Jbar", print={"typst": "overline(J)"})
except ValueError:
    pass
else:
    raise AssertionError("conflicting notation must be reported")

# A display of its own keeps owning the name, and needs no tensor notation.
K = spenso.TensorName("plain_notation::K", print=Print.text("K").hat())
assert r"\hat{K}" in K(mink("mu")).to_expression().to_latex()
spenso.TensorName("plain_notation::N", normalization=lambda expression: expression)
try:
    spenso.TensorName("plain_notation::S", is_symmetric=True, is_antisymmetric=True)
except ValueError as error:
    assert "symmetric" in str(error)
else:
    raise AssertionError("conflicting symmetries must be reported")
"#,
        )
        .unwrap();
        py.run(source.as_c_str(), Some(&globals), None)
    })
}

#[test]
fn tensor_declarations_keep_attributes_and_reject_hidden_notation() -> PyResult<()> {
    Python::initialize();
    Python::attach(|py| {
        let spenso = spenso_module(py)?;
        let globals = PyDict::new(py);
        globals.set_item("spenso", &spenso)?;
        globals.set_item("Print", py.get_type::<PythonPrint>())?;
        globals.set_item("Expression", py.get_type::<PythonExpression>())?;
        let source = CString::new(
            r#"
mink = spenso.Representation.mink(4)
hat = {"typst": "hat(A)", "latex": r"\hat{A}"}

# Aliases and tags reach the declaration with Spenso's print callback exactly as
# Symbolica receives them, so repeating the declaration is accepted.
for _ in range(2):
    A = spenso.TensorName("declared::A", aliases=["a"], tags=["kind"], print=hat)
plain = A(mink("mu")).to_expression()
assert "hat(A)" in plain.to_typst(), plain.to_typst()
assert Expression.parse("declared::a(1)") == Expression.parse("declared::A(1)")

# User data needs Symbolica's own declaration, which has no tensor print callback:
# a TensorExpression still shows the head notation, a plain Expression its name.
D = spenso.TensorName("declared::D", print={"typst": "hat(D)"}, data={"k": 1})
indexed = D(mink("mu"))
assert "hat(D)" in indexed.to_typst(), indexed.to_typst()
assert "hat(D)" not in indexed.to_expression().to_typst(), indexed.to_expression().to_typst()

def rejected(declare, message):
    try:
        declare()
    except ValueError as error:
        assert message in str(error), str(error)
    else:
        raise AssertionError(message)

# A template owns the complete display, so head notation beside it is rejected.
spenso.TensorName("declared::X", print=Print.text("X"))
rejected(lambda: spenso.TensorName("declared::X", print={"typst": "hat(X)"}), "Print template")
Expression.symbol("declared::Y", print=Print.text("Y"))
rejected(lambda: spenso.TensorName("declared::Y", print={"typst": "hat(Y)"}), "Print template")
# The reverse order would hide the head notation behind the template.
spenso.TensorName("declared::Z", print={"typst": "hat(Z)"})
rejected(lambda: spenso.TensorName("declared::Z", print=Print.text("Z")), "head notation")
# Equal declarations still succeed.
spenso.TensorName("declared::X", print=Print.text("X"))
spenso.TensorName("declared::Z", print={"typst": "hat(Z)"})
"#,
        )
        .unwrap();
        py.run(source.as_c_str(), Some(&globals), None)
    })
}

#[test]
fn print_templates_stay_complete_inside_tensor_notation() -> PyResult<()> {
    Python::initialize();
    Python::attach(|py| {
        let spenso = spenso_module(py)?;
        let globals = PyDict::new(py);
        globals.set_item("spenso", &spenso)?;
        globals.set_item("Print", py.get_type::<PythonPrint>())?;
        globals.set_item("Expression", py.get_type::<PythonExpression>())?;
        let source = CString::new(
            r#"
spin, mink = spenso.Representation.bis(4), spenso.Representation.mink(4)
p = spenso.TensorName.vector("print_inside::p", print=Print.text("p").vec())
q = spenso.TensorName.vector("print_inside::q")
T = spenso.TensorName("print_inside::T")
gamma = spenso.TensorExpression.dirac_gamma(4)


def supplied(tensor, slot, vector):
    """Put a compact vector into a port of a tensor."""
    argument = vector(mink).to_expression()
    expression = tensor.to_expression().replace(slot.to_expression(), argument)
    assert expression != tensor.to_expression()
    return spenso.TensorExpression(expression)

slot = mink("supplied_index")
# The arrow survives every shorthand for a supplied vector.
constructs = {
    "dot": spenso.dot(p(mink), q(mink)),
    "reversed dot": spenso.dot(q(mink), p(mink)),
    "gamma": supplied(gamma(spin("i"), spin("j"), slot), slot, p),
    "tensor": supplied(T(slot, mink("mu")), slot, p),
    "chain": supplied(
        spenso.chain(spin("i"), spin("j"), gamma(spenso.AUTO, spenso.AUTO, slot)), slot, p
    ),
}
for name, value in constructs.items():
    for output, arrow in [
        (str(value), "vec(p)"),
        (value.to_latex(), r"\vec{p}"),
        (value.to_typst(), "arrow(p)"),
        (value.to_html(), "→"),
    ]:
        assert output.count(arrow) == 1, (name, output)

# A complete export keeps the template and every term that it selects.
label = Expression.symbol("print_inside::label")
terms = sum((label(position) for position in range(600)), Expression.num(0))
K = spenso.TensorName.vector("print_inside::K", print=Print.text("K").vec().subscript(Print.arg(0)))
for value in [K(terms, mink("mu")), 2 * K(terms, mink("mu"))]:
    html = value.to_html()
    assert html.count(">label<") == 600, html.count(">label<")
    assert all(f"<mn>{position}</mn>" in html for position in range(600))
    assert "→" in html and "⋯" not in html and "data-symbolica-marker" not in html
    # The notebook preview is bounded instead, and marks what it omits.
    preview = value._repr_html_()
    assert "→" in preview and "data-symbolica-marker" in preview, preview
"#,
        )
        .unwrap();
        py.run(source.as_c_str(), Some(&globals), None)
    })
}

#[test]
fn print_callables_stay_complete_and_run_once_per_export() -> PyResult<()> {
    Python::initialize();
    Python::attach(|py| {
        let spenso = spenso_module(py)?;
        let globals = PyDict::new(py);
        globals.set_item("spenso", &spenso)?;
        globals.set_item("Print", py.get_type::<PythonPrint>())?;
        globals.set_item("Expression", py.get_type::<PythonExpression>())?;
        let source = CString::new(
            r#"
mink = spenso.Representation.mink(4)
calls = []

# Fixed markup beyond the interactive budget is still shown in full.
long = "x" * 5000
L = spenso.TensorName("print_callable::L", print=lambda *_, **__: Print.text(long))
html = L(mink("mu")).to_html()
assert f">{long}<" in html and ">L<" not in html

def selects(expression, **settings):
    calls.append(len(expression))
    return Print.text("S").vec().subscript(Print.arg(0))

label = Expression.symbol("print_callable::label")
terms = sum((label(position) for position in range(600)), Expression.num(0))
S = spenso.TensorName("print_callable::S", print=selects)
value = S(terms, mink("mu"))
calls.clear()
html = value.to_html()
assert calls == [2], calls
assert html.count(">label<") == 600, html.count(">label<")
assert "→" in html and "⋯" not in html and "data-symbolica-marker" not in html

# None declines to the ordinary tensor notation, also beside a large argument.
def declines(expression, **settings):
    calls.append(len(expression))
    return None

D = spenso.TensorName("print_callable::D", print=declines)
E = spenso.TensorName("print_callable::E")
for arguments in [(mink("mu"),), (2, mink("mu")), (terms, mink("mu"))]:
    value, ordinary = D(*arguments), E(*arguments)
    calls.clear()
    html = value.to_html()
    assert calls == [len(arguments)], calls
    assert html == ordinary.to_html().replace("<mi>E</mi>", "<mi>D</mi>"), html

# A declined display must not call the printers of its arguments a second time.
def inner(expression, **settings):
    calls.append("inner")
    return Print.text("c")

scalar = Expression.symbol("print_callable::C", is_scalar=True, print=inner)
tensor = spenso.TensorName("print_callable::CT", print=inner)
for argument in (scalar(label), tensor(label).to_expression()):
    value = D(argument, mink("mu"))
    for render in (value.to_html, value.to_latex, value.to_typst, value.format_tensor):
        calls.clear()
        assert "c" in render()
        assert sorted(calls, key=str) == [2, "inner"], (render, calls)

# Both ways to register a printer pass the same keyword arguments.
received = []
def record(expression, **settings):
    received.append(settings)
    return None

scalar = Expression.symbol("print_callable::RS", is_scalar=True, print=record)(label)
tensor = spenso.TensorName("print_callable::RT", print=record)(label).to_expression()
for render in ("to_html", "to_latex", "to_typst", "format_tensor"):
    received.clear()
    for argument in (scalar, tensor):
        getattr(spenso.TensorExpression((label + argument)**2), render)()
    by_symbolica, by_spenso = received
    # A tensor name receives the settings of an ordinary display, so that it can pass them
    # to `format`. Symbolica gives the callable of any other symbol its own settings.
    assert by_symbolica["custom_print_mode"].pop("spenso.scoped") == 1
    assert by_symbolica.pop("printer_order") == "registered_first"
    assert by_spenso.pop("printer_order") == "scoped_first"
    assert by_symbolica == by_spenso, (render, by_symbolica, by_spenso)
"#,
        )
        .unwrap();
        py.run(source.as_c_str(), Some(&globals), None)
    })
}

#[test]
fn text_and_markup_for_python_do_not_depend_on_the_terminal() -> PyResult<()> {
    // Symbolica reads this variable once per process.
    if env::var("SYMBOLICA_COLOR").as_deref() != Ok("1") {
        let test = thread::current().name().unwrap().to_owned();
        let status = Command::new(env::current_exe()?)
            .args([test.as_str(), "--exact"])
            .env("SYMBOLICA_COLOR", "1")
            .status()?;
        assert!(status.success());
        return Ok(());
    }
    Python::initialize();
    Python::attach(|py| {
        let spenso = spenso_module(py)?;
        let globals = PyDict::new(py);
        globals.set_item("spenso", &spenso)?;
        globals.set_item("Expression", py.get_type::<PythonExpression>())?;
        let source = CString::new(
            r#"
space = spenso.Representation.euc(Expression.symbol("terminal_text::n"))
slot = space("i")
T = spenso.TensorName("terminal_text::T")
escape = "\x1b"
for value in (space, slot, T):
    for text in (str(value), repr(value)):
        assert escape not in text, ascii(text)
assert str(space) in repr(space), (str(space), repr(space))
assert str(slot) in repr(slot)
html = T(space).to_html()
assert "Unresolved axis 0" in html, html
assert escape not in html and "[0m" not in html, ascii(html)
"#,
        )
        .unwrap();
        // The terminal colors of this process would otherwise reach the text.
        let colored = symbolica::parse!("terminal_text::f(terminal_text::n)");
        assert!(colored.to_string().contains('\u{1b}'), "{colored}");
        py.run(source.as_c_str(), Some(&globals), None)
    })
}

#[test]
fn collect_dummies_merges_renamed_summands_and_keeps_written_labels() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let globals = PyDict::new(py);
        globals.set_item("spenso", spenso_module(py)?)?;
        py.run(
            c"
euc = spenso.Representation.euc(2)
M = spenso.TensorName('collect_dummies_m')(euc, euc)
v = spenso.TensorName('collect_dummies_v')(euc)
total = M('i', 'j') * v('j') + M('i', 'k') * v('k')
collected = total.collect_dummies()
assert collected.rank == 1
assert collected.canonize() == total.canonize()
# The merged summand keeps one of its written dummy labels.
written = (2 * M('i', 'j') * v('j'), 2 * M('i', 'k') * v('k'))
assert any(collected == term for term in written), collected
# A cancelled sum keeps its free port.
zero = (M('i', 'j') * v('j') - M('i', 'k') * v('k')).collect_dummies()
assert zero.rank == 1
assert zero.to_expression() == 0
",
            Some(&globals),
            None,
        )?;
        Ok(())
    })
    .unwrap();
}
