use std::{ffi::CString, sync::Arc};

use feynkit_graph::{
    DiagramEdge, DiagramVertex, DotKeys, ExternalLeg, ExternalState, FeynmanDiagram,
};
use feynkit_model::Model;
use feynkit_py::PyFeynmanDiagram;
use linnet::parser::DotGraph;

use pyo3::{
    prelude::*,
    types::{PyDict, PyModule},
};
use symbolica::api::python::create_symbolica_module;

#[test]
fn generalized_cuts_keep_derivative_actions_and_validate_coordinates() {
    Python::initialize();
    Python::attach(|py| -> PyResult<()> {
        let core = PyModule::new(py, "core")?;
        create_symbolica_module(&core)?;
        let feynkit = PyModule::new(py, "feynkit")?;
        feynkit_py::initialize_feynkit(&feynkit)?;
        let model =
            Arc::new(Model::from_json(include_str!("fixtures/scalars_2p_3p.json")).unwrap());
        let rule = model.vertex_rule_id("V_3_SCALAR_000").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "cut-algebra-bubble");
        let left = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("right", rule));
        let scalar = || DiagramEdge::new(model.particle_id("scalar_0").unwrap(), false);
        let mut incoming = scalar();
        incoming.external = Some(ExternalLeg {
            name: "p0".into(),
            index: 0,
            state: ExternalState::Incoming,
            connection: 0,
        });
        let mut outgoing = scalar();
        outgoing.external = Some(ExternalLeg {
            name: "p1".into(),
            index: 1,
            state: ExternalState::Outgoing,
            connection: 1,
        });
        builder.add_edge(None, left, incoming).unwrap();
        builder.add_edge(right, None, outgoing).unwrap();
        builder.add_edge(left, right, scalar()).unwrap();
        builder.add_edge(left, right, scalar()).unwrap();
        let diagram = Py::new(py, PyFeynmanDiagram::from(builder.build().unwrap()))?;
        let locals = PyDict::new(py);
        locals.set_item("core", core)?;
        locals.set_item("fk", feynkit)?;
        locals.set_item("diagram", diagram)?;
        let source = CString::new(
            r#"
q = core.Expression.symbol('cut_python::q')
cut = fk.energy.CutPropagator(q, 2, power=3, normalization=1)
assert cut.apply(q**2, q) == -core.Expression.num(1)/128
assert cut.to_expression() != cut.to_expression(covariant=False)
reverse = fk.energy.CutPropagator(q, 2, power=3, orientation=-1, normalization=1)
assert reverse.apply(q**2, q) == cut.apply(q**2, q)
for kwargs in ({'power': 0}, {'orientation': 0}, {'prescription': 2}):
    try:
        fk.energy.CutPropagator(q, 2, **kwargs)
    except fk.energy.CffError:
        pass
    else:
        raise AssertionError('invalid cut accepted')
try:
    fk.energy.CutPropagator(q, q+1).apply(1, q)
except fk.energy.CffError:
    pass
else:
    raise AssertionError('dependent on-shell energy accepted')
result = diagram.integrate_energy(method="cff")
other = diagram.integrate_energy(method="cff")
surface = result.surfaces[0]
assert result.to_expression(expand_surfaces=False) != result.to_expression()
assert 'feynkit::E' not in str(result.to_expression())
assert surface.to_expression() != core.Expression.num(0)
group = result.raised_surface_groups()[0]
assert group.max_order == 1
assert len(result.pole_coefficients(group)) == 1
try:
    other.pole_coefficients(group)
except fk.energy.CffError:
    pass
else:
    raise AssertionError('foreign surface group accepted')
energy_factor = core.Expression.num(1)
for energy in result.on_shell_energies.values():
    energy_factor /= -2*energy.symbol
residue = result.residue(group, variable=q, root=1, surface=q-1, coefficient=q**2)
assert residue.rank == 0
assert residue.to_expression() == energy_factor
"#,
        )
        .unwrap();
        py.run(&source, Some(&locals), Some(&locals))
    })
    .unwrap();
}

#[test]
fn installed_ltd_fixture_binds_to_the_builtin_phi3_model() {
    // The installed Python displays import this canonical DOT into `Model.phi3()`.
    let model = Arc::new(Model::phi3());
    let dot = include_str!("fixtures/ltd_three_loop.dot");
    let parsed: DotGraph = DotGraph::from_string(dot).unwrap();
    assert_eq!(
        parsed.global_data.statements[DotKeys::MODEL_FINGERPRINT],
        model.structure_fingerprint().to_string(),
        "the fixture must carry the structure fingerprint of the builtin model"
    );
    let diagram = FeynmanDiagram::from_dot(model, dot).unwrap();
    assert_eq!(diagram.name(), Some("triple_box"));
}
