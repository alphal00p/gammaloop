//! Python entry points credit the subsystem whose work they perform when they
//! return, not only once a caller uses the returned object.

use std::ffi::CString;

use pyo3::prelude::{Bound, PyDictMethods, Python};
use pyo3::types::{PyDict, PyModule};
use symbolica::api::python::PythonExpression;
use symbolica::atom::Atom;
use symbolica::symbol;

use super::{Usage, recorded_by};

const MODEL_JSON: &str = include_str!("../../tests/fixtures/scalars_2p_3p.json");

/// Prepare a model, a scalar triangle diagram and a generated tree-level
/// diagram set without measuring their usage.
const SETUP: &str = r#"
model = fk.Model.from_json(MODEL_JSON)
diagram = fk.FeynmanDiagram.from_dot(
    model,
    "digraph triangle { edge [particle=scalar_1]; ext [style=invis]; ext -> a; "
    "b -> ext; c -> ext; a -> b; b -> c; c -> a [lmb_id=0]; }",
)
request = model.process([1000, 1000], [1000, 1000]).amplitude_request(
    loops=0,
    restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
)
built = request.generate_diagrams(run=fk.diagram.Run(threads=1))
"#;

/// Run `code` with the shared names and return the usage it recorded.
fn usage_of(py: Python<'_>, names: &Bound<'_, PyDict>, code: &str) -> Vec<Usage> {
    let code = CString::new(code).unwrap();
    let (result, usages) = recorded_by(|| py.run(&code, Some(names), Some(names)));
    result.unwrap_or_else(|error| panic!("{code:?} failed: {error}"));
    usages
}

#[test]
fn direct_entry_points_record_their_subsystem() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let names = PyDict::new(py);
        names.set_item("fk", &module).unwrap();
        names.set_item("MODEL_JSON", MODEL_JSON).unwrap();
        let dimension = Atom::var(symbol!("feynkit_py_test::D"));
        names
            .set_item("D", PythonExpression { expr: dimension })
            .unwrap();
        usage_of(py, &names, SETUP);

        // Configuring a reducer reduces nothing, so it cites no tensor reduction.
        let configured = usage_of(
            py,
            &names,
            "reducer = fk.TensorReducer(D)\n\
             reducer = fk.TensorReducer.feynkit(D).with_pairing_limit(1000)\n\
             reducer = reducer.with_pairing_product_limit(1000).with_output_term_limit(1000)\n\
             repr(reducer)\n\
             assert reducer.dimension == D",
        );
        assert!(!configured.contains(&Usage::Tensor), "{configured:?}");
        // A failed reduction credits nothing either.
        let failed = usage_of(
            py,
            &names,
            "try:\n    diagram.tensor_reduce(4, expression=D, projector=D)\n\
             except Exception:\n    pass\n\
             else:\n    raise AssertionError('both an expression and a projector were accepted')",
        );
        assert!(!failed.contains(&Usage::Tensor), "{failed:?}");
        // Neither does a failed loop-integral entry point: a tree diagram has no
        // integral family, and no sector-decomposition backend is registered here.
        for code in [
            "built[0].integral_family()",
            "fk.IntegralFamily.from_diagram(built[0])",
            "diagram.sector_decompose(regulator=D)",
        ] {
            let failed = usage_of(
                py,
                &names,
                &format!(
                    "try:\n    {code}\nexcept Exception:\n    pass\n\
                     else:\n    raise AssertionError('{code} succeeded')"
                ),
            );
            assert!(
                !failed.contains(&Usage::Integrals),
                "{code} recorded {failed:?}"
            );
        }

        for (code, usage) in [
            ("reducer.reduce(D)", Usage::Tensor),
            ("diagram.tensor_reduce(4)", Usage::Tensor),
            ("diagram.reduce_tensor_numerator(reducer)", Usage::Tensor),
            ("diagram.reduce_tensor_graphs(reducer)", Usage::Tensor),
            ("diagram.integrate_energy(method='cff')", Usage::Cff),
            ("diagram.integrate_energy(method='ltd')", Usage::Cff),
            ("diagram.propagator_family()", Usage::Integrals),
            ("diagram.integral_family()", Usage::Integrals),
            ("built.to_amplitude()", Usage::Amplitude),
            (
                "request.amplitude(run=fk.diagram.Run(threads=1))",
                Usage::Amplitude,
            ),
        ] {
            let usages = usage_of(py, &names, code);
            assert!(usages.contains(&usage), "{code} recorded {usages:?}");
        }
    });
}
