use std::ffi::CString;
use symbolica::atom::AtomCore;

use pyo3::types::PyDict;

use super::*;
use linnet_py::PyGraph;

#[test]
fn rust_token_observes_python_cancellation() {
    let wrapper = PyCancellationToken::default();
    let token = wrapper.token().clone();
    assert!(!token.is_cancelled());
    wrapper.cancel();
    assert!(token.is_cancelled());
}

#[test]
fn count_inputs_reject_bools_in_scalar_and_container_forms() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let code = CString::new(
            r#"
class Count(int):
    pass


for make in (fk.diagram.Loops.total, fk.diagram.Loops.forward):
    for value in (
        False,
        True,
        (False, 1),
        (True, 1),
        (0, False),
        (0, True),
        (False, True),
    ):
        try:
            make(value)
        except TypeError:
            pass
        else:
            raise AssertionError(f"boolean loop count accepted: {value!r}")
    for value, bounds in (
        (0, (0, 0)),
        ((0, 2), (0, 2)),
        (Count(1), (1, 1)),
        ((Count(0), Count(2)), (0, 2)),
    ):
        loops = make(value)
        assert (loops.minimum, loops.maximum) == bounds
    for value in ((1, 0), (0, None)):
        try:
            make(value)
        except ValueError:
            pass
        else:
            raise AssertionError(f"invalid loop bounds accepted: {value!r}")

for value in (False, True):
    for make in (
        lambda: fk.diagram.Orders(perturbative={"QCD": value}),
        lambda: fk.diagram.Orders().perturbative("QCD", value),
    ):
        try:
            make()
        except TypeError:
            pass
        else:
            raise AssertionError(f"boolean perturbative power accepted: {value!r}")
for value in (0, 2, Count(1)):
    assert repr(fk.diagram.Orders(perturbative={"QCD": value})) == repr(
        fk.diagram.Orders().perturbative("QCD", value)
    )
assert repr(fk.diagram.Orders(perturbative=None)) == repr(fk.diagram.Orders())
assert repr(fk.diagram.Orders(perturbative={})) == repr(fk.diagram.Orders())
"#,
        )
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn group_member_wrapper_fits_wasm_allocator_alignment() {
    assert!(std::mem::align_of::<PyGroupMember>() <= 8);
    assert!(
        std::mem::align_of::<<PyGroupMember as pyo3::impl_::pyclass::PyClassImpl>::Layout>() <= 8
    );
}

#[test]
fn automatic_progress_tracks_marimo_lifecycle() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let graph_module = PyModule::new(py, "symbolica.community.graph").unwrap();
        linnet_py::register(&graph_module).unwrap();
        locals.set_item("graph", &graph_module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code = CString::new(
                r#"
import inspect
import sys
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

model = fk.Model.from_json(MODEL_JSON)
process = model.process([1000], [1000, 1000])
restriction = fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"])
topology = fk.diagram.TopologyRules(max_vertices=3, bridges=graph.Bridges.one_pi_in_loops(), self_loops=True,
    self_energies=fk.diagram.Veto.all(), tadpoles=fk.diagram.Veto.all(), snails=fk.diagram.Veto.massless())
context = MagicMock()
indicator = context.__enter__.return_value
marimo = SimpleNamespace(
    running_in_notebook=MagicMock(return_value=True),
    status=SimpleNamespace(
        spinner=MagicMock(return_value=context),
        progress_bar=MagicMock(return_value=context),
    ),
    output=SimpleNamespace(_output=SimpleNamespace(flush=MagicMock())),
)

for via_model in (True, False):
    def generate(progress='auto', cancellation_token=None, **hooks):
        current = model.process([1000], [1000, 1000]) if via_model else process
        request = current.amplitude_request(loops=1, restrict=restriction, topology=topology, **hooks)
        run = fk.diagram.Run(threads=2, progress=progress, cancellation=cancellation_token)
        return request.generate(run=run).apply_feynman_rules(run=run).group(fk.diagram.Grouping("up_to_scalar"), run=run)

    assert inspect.signature(fk.diagram.Run).parameters["progress"].default == "auto"
    with patch.dict(sys.modules, {"marimo": None}):
        baseline = generate()
    with patch.dict(sys.modules, {"marimo": marimo}):
        context.reset_mock()
        marimo.status.spinner.reset_mock()
        marimo.status.progress_bar.reset_mock()
        marimo.running_in_notebook.return_value = False
        assert len(generate()) == len(baseline)
        marimo.status.spinner.assert_not_called()
        marimo.status.progress_bar.assert_not_called()
        marimo.running_in_notebook.return_value = True
        assert len(generate(progress=None)) == len(baseline)
        updates = []
        generate(progress=updates.append)
        assert updates[-1].stage == fk.diagram.Stage.Done
        marimo.status.spinner.assert_not_called()
        marimo.status.progress_bar.assert_not_called()

        # Omitting run= defaults to automatic notebook progress, while explain() stays silent.
        default_req = process.amplitude_request(loops=1, restrict=restriction, topology=topology)
        default_req.explain()
        marimo.status.spinner.assert_not_called()
        marimo.status.progress_bar.assert_not_called()
        assert len(default_req.generate()) == len(baseline)
        assert marimo.status.spinner.call_count == 1
        marimo.status.progress_bar.assert_not_called()
        assert context.__exit__.call_count == context.__enter__.call_count
        context.reset_mock()
        marimo.status.spinner.reset_mock()
        marimo.status.progress_bar.reset_mock()

        visible = []
        marimo.output._output.flush.side_effect = lambda: visible.append(indicator.update.call_args.args[-2])
        result = generate()
        # Unknown-total stages use a spinner (without flashing a one-frame bar on Done);
        # known-total stages upgrade to progress_bar.
        assert marimo.status.spinner.call_count >= 3
        assert marimo.status.progress_bar.call_count >= 2
        assert all(
            call.kwargs.get("show_rate") is False
            and call.kwargs.get("show_eta") is False
            and call.kwargs.get("remove_on_exit") is True
            and call.kwargs.get("total", 0) > 0
            for call in marimo.status.progress_bar.call_args_list
        )
        context.__exit__.assert_called_with(None, None, None)
        assert context.__exit__.call_count == context.__enter__.call_count
        titles = list(dict.fromkeys(call.args[-2] for call in indicator.update.call_args_list))
        assert titles == [
            "Generating diagrams",
            "Diagram generation complete",
            "Routing signed geometry",
            "Constructing numerators",
            "Preparing numerators for grouping",
            "Sampling numerators for grouping",
            "Comparing numerators",
            "Finalizing diagram groups",
        ]
        discovery_subtitles = [
            call.args[-1]
            for call in indicator.update.call_args_list
            if call.args[-2] == "Generating diagrams"
        ]
        assert any("skeletons" in sub and "dressings" in sub for sub in discovery_subtitles)
        # Every update must be flushed, even rapid transitions that Marimo's
        # own 150 ms throttle would suppress until another update arrives.
        assert visible == [call.args[-2] for call in indicator.update.call_args_list]
        assert indicator.update.call_args.args[-1].startswith(f"{len(result)} diagrams retained")
        assert all("elapsed" in call.args[-1] for call in indicator.update.call_args_list)
        assert any(" / " in call.args[-1] for call in indicator.update.call_args_list)

        context.reset_mock()
        empty = generate(progress="auto", prune_skeletons=lambda view: False)
        assert len(empty) == 0
        assert indicator.update.call_args.args[-1].startswith("0 diagrams retained")
        context.__exit__.assert_called_with(None, None, None)
        assert context.__exit__.call_count == context.__enter__.call_count

        context.reset_mock()
        token = fk.diagram.CancellationToken()
        token.cancel()
        result = generate(cancellation_token=token)
        assert not result.report.completed
        assert indicator.update.call_args.args[-2] == "Diagram generation cancelled"
        context.__exit__.assert_called_with(None, None, None)
        assert context.__exit__.call_count == context.__enter__.call_count

        for exception in (RuntimeError("filter failed"), KeyboardInterrupt()):
            context.reset_mock()
            def fail(*args):
                raise exception
            try:
                generate(prune_dressings=fail)
            except BaseException as caught:
                assert caught is exception
            else:
                raise AssertionError("generation exception was lost")
            assert context.__exit__.call_count == context.__enter__.call_count
            assert context.__exit__.call_args.args[:2] == (type(exception), exception)
            assert indicator.update.call_args.args[-2] == "Diagram generation stopped"

        context.reset_mock()
        exception = RuntimeError("spinner failed")
        indicator.update.side_effect = exception
        try:
            generate()
        except RuntimeError as caught:
            assert caught is exception
        else:
            raise AssertionError("spinner exception was lost")
        assert context.__exit__.call_count == context.__enter__.call_count
        indicator.update.side_effect = None

        for invalid in ("invalid", True, 1):
            context.reset_mock()
            try:
                generate(progress=invalid)
            except TypeError:
                pass
            else:
                raise AssertionError("invalid progress was accepted")
            context.__enter__.assert_not_called()
"#,
            )
            .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn minimal_output_preserves_physics_and_explicit_id_demands() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let graph_module = PyModule::new(py, "symbolica.community.graph").unwrap();
        linnet_py::register(&graph_module).unwrap();
        locals.set_item("graph", &graph_module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code = CString::new(r#"
import inspect
import json
model = fk.Model.from_json(MODEL_JSON)
process = model.process([1000, 1000], [1000, 1000])
request = process.amplitude_request(loops=0, restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]))
run = fk.diagram.Run(threads=1)
compact = request.generate(run=run)
assert len(compact) == request.count(run=run).diagrams
assert all(isinstance(d, fk.diagram.PreparedDiagram) for d in compact)
naming = fk.diagram.NumeratorOptions(name_prefix=fk.diagram.Naming.named("D"))
named = compact.apply_feynman_rules(naming, run=run)
updates = []
def track(update):
    updates.append(update.stage)
route_run = fk.diagram.Run(threads=1, progress=track)
routed_stage = compact.route(naming, run=route_run)
assert fk.diagram.Stage.Routing in updates
assert fk.diagram.Stage.Numerators not in updates
assert routed_stage.report.completed
assert [d.id for d in routed_stage] == [d.id for d in named]
for d in routed_stage:
    d.validate()
    assert d.sign in (-1, 1)
    assert not hasattr(d, "numerator")
    assert len(d.loop_momentum_basis.loop_edges) == 0
first_routed = routed_stage[0]
for key in (first_routed.id, first_routed.name, first_routed.name + "@" + first_routed.id):
    selected_route = routed_stage.select(fk.diagram.Selection(select=[key]), run=route_run)
    assert len(selected_route) == 1
    assert fk.diagram.Stage.Numerators not in updates
    explicit = selected_route.apply_feynman_rules(run=run)
    direct = named.select(fk.diagram.Selection(select=[key]), run=run)
    assert [d.to_json() for d in explicit] == [d.to_json() for d in direct]
assert len(routed_stage.select(fk.diagram.Selection(select=[])).apply_feynman_rules()) == 0

minimal = compact.apply_feynman_rules(run=run)
assert len(named) == len(minimal) > 0
for built in (named, minimal):
    assert len(built.select(fk.diagram.Selection(select=[]))) == 0
    assert len(built.select(fk.diagram.Selection(veto=[]))) == len(named)
assert all(d.name is not None for d in named)
assert all(d.name is None for d in minimal)
for left, right in zip(named, minimal):
    left_json, right_json = json.loads(left.to_json()), json.loads(right.to_json())
    left_json.pop("name")
    right_json.pop("name")
    assert left_json == right_json
for left, right in zip(named.groups, minimal.groups):
    assert left.master == right.master
    assert len(left.members) == len(right.members)
    for a, b in zip(left.members, right.members):
        assert a.source_id is not None and a.source_name is not None
        assert b.source_id is None and b.source_name is None
        assert (a.source_diagram, a.diagram, a.ratio) == (b.source_diagram, b.diagram, b.ratio)
        assert str(a.overall_factor_expression()) == str(b.overall_factor_expression())
# A short hexadecimal name must remain a name, including keyed momentum bases.
named_choice = named[0]
assert [d.id for d in named.select(fk.diagram.Selection(select=[named_choice.name]))] == [named_choice.id]
assert {d.id for d in named.select(fk.diagram.Selection(veto=[named_choice.name]))} == {d.id for d in named} - {named_choice.id}
routed = compact.apply_feynman_rules(fk.diagram.NumeratorOptions(name_prefix=fk.diagram.Naming.named("D"), loop_momentum_bases=[(named_choice.name, [])]), run=run)
assert [d.id for d in routed] == [d.id for d in named]
try:
    compact.apply_feynman_rules(fk.diagram.NumeratorOptions(name_prefix=fk.diagram.Naming.named("D"), loop_momentum_bases=[(named_choice.name, [0])]), run=run)
except fk.diagram.GenerationError as error:
    assert "loop-momentum" in str(error)
else:
    raise AssertionError("named momentum-basis override was ignored")
chosen = minimal[0]
assert len(chosen.id) == 32
for selector in (chosen, chosen.id):
    selected = minimal.select(fk.diagram.Selection(select=[selector]))
    assert [d.id for d in selected] == [chosen.id] and selected[0].name is None
    assert chosen.id not in [d.id for d in minimal.select(fk.diagram.Selection(veto=[selector]))]
    routed = compact.apply_feynman_rules(fk.diagram.NumeratorOptions(loop_momentum_bases=[(selector, [])]), run=run)
    assert len(routed) == len(minimal)
for operation in (
    lambda: minimal.select(fk.diagram.Selection(select=[named_choice.name])),
    lambda: minimal.select(fk.diagram.Selection(veto=[named_choice.name])),
    lambda: compact.apply_feynman_rules(fk.diagram.NumeratorOptions(loop_momentum_bases=[(named_choice.name, [])])),
):
    try:
        operation()
    except fk.diagram.GenerationError as error:
        assert "named" in str(error)
    else:
        raise AssertionError("unnamed build accepted a name requirement")
assert callable(fk.Process.generate_diagrams) and callable(fk.Process.amplitude_request)
assert not hasattr(fk.Process, "generate_amplitude")
assert not hasattr(fk.Process, "generate_cross_section")
assert inspect.signature(fk.Process.amplitude).parameters["loops"].default is inspect.Parameter.empty
assert inspect.signature(fk.Process.cross_section).parameters["loops"].default is inspect.Parameter.empty
# Iterators and prepared outputs own their native storage independently of the set wrapper.
iterator = iter(compact)
first = next(iterator)
skeleton = first.skeleton
before = [d.to_json() for d in compact.apply_feynman_rules()]
first.graph.add_node(graph.node(data="independent copy"))
assert [d.to_json() for d in compact.apply_feynman_rules()] == before
assert skeleton.automorphisms > 0
assert len(first.rules) > 0 and all(isinstance(rule, fk.model.VertexRule) for rule in first.rules)
del compact
assert list(iterator) and first.aut > 0 and skeleton.loops == 0

"#).unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn compact_html_reports_discovery_without_demanding_numerators() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code = CString::new(
            r#"
import json
definition = json.loads(MODEL_JSON)
# Discovery needs rules and orders, but this invalid vertex momentum must fail at build.
for lorentz in definition["lorentz_structures"]:
    if lorentz["name"] == "SCALAR_3_LORENTZ_STRUCTURE":
        lorentz["structure"] = "P(1,99)"
model = fk.Model.from_json(json.dumps(definition))
request = model.process([1000, 1000], [1000, 1000]).amplitude_request(
    loops=fk.diagram.Loops.total(0),
    restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
)
compact = request.generate(run=fk.diagram.Run(threads=1))
assert len(compact) == 3 and compact.report.completed
html = compact._repr_html_()
assert "retained diagrams" in html and str(len(compact)) in html and "completed" in html
try:
    compact.apply_feynman_rules(run=fk.diagram.Run(threads=1))
except fk.diagram.GenerationError as error:
    assert "references UFO leg 99" in str(error)
else:
    raise AssertionError("the cold-summary control did not require numerator construction")
assert compact._repr_html_() == html and compact.report.completed
# A cancelled empty result must not be presented as a completed zero-diagram search.
token = fk.diagram.CancellationToken()
token.cancel()
partial = request.generate(run=fk.diagram.Run(threads=1, cancellation=token))
assert len(partial) == 0 and not partial.report.completed
assert "cancelled" in partial._repr_html_()
"#,
        )
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn generation_defaults_leave_numerator_grouping_opt_in() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let graph_module = PyModule::new(py, "symbolica.community.graph").unwrap();
        linnet_py::register(&graph_module).unwrap();
        locals.set_item("graph", &graph_module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code = CString::new(r#"
import inspect
model = fk.Model.from_json(MODEL_JSON)
restriction = fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"])
run = fk.diagram.Run(threads=1)
process = model.process([1000], [1000, 1000])
request = process.amplitude_request(loops=1, restrict=restriction, max_vertices=3)
stages = []
implicit = request.generate_diagrams(run=fk.diagram.Run(progress=lambda p: stages.append(p.stage)))
explicit = process.generate_diagrams(loops=1, restrict=restriction, topology=fk.diagram.TopologyRules(max_vertices=3, bridges=graph.Bridges.any(), self_loops=True, zero_flow_edges=False, self_energies=fk.diagram.Veto(), tadpoles=fk.diagram.Veto(), snails=fk.diagram.Veto(), fermion_loops=fk.diagram.Range.unrestricted(), factorized_loops=fk.diagram.Range.unrestricted()))
assert implicit.report.completed and len(implicit) > 0
assert [d.to_json() for d in implicit] == [d.to_json() for d in explicit]
assert all(d.name is None for d in implicit)
assert all(len(group.members) == 1 for group in implicit.groups)
assert fk.diagram.Stage.GroupingPreparation not in stages
stages.clear()
grouped = implicit.group(fk.diagram.Grouping("up_to_scalar"), run=fk.diagram.Run(progress=lambda p: stages.append(p.stage)))
assert grouped.report.completed and len(grouped) > 0
assert fk.diagram.Stage.GroupingPreparation in stages
# Bridge restrictions are explicit for both trees and loops.
process = model.process([1000, 1000], [1000, 1000])
base = dict(loops=fk.diagram.Loops.total(0), restrict=restriction)
tree = process.amplitude_request(**base).generate()
assert len(tree) > 0
assert len(process.amplitude_request(**base, topology=fk.diagram.TopologyRules(bridges=graph.Bridges.at_most(0))).generate()) == 0
assert len(process.amplitude_request(**base, topology=fk.diagram.TopologyRules(bridges=graph.Bridges.one_pi_in_loops())).generate()) == len(tree)
# Vacuum requests also require loops and receive the same minimal topology defaults.
vacuum = model.process([], [])
try:
    vacuum.amplitude()
except TypeError:
    pass
else:
    raise AssertionError("vacuum request omitted loops")
a = vacuum.generate_diagrams(loops=2, restrict=restriction)
b = vacuum.generate_diagrams(loops=2, restrict=restriction, topology=fk.diagram.TopologyRules())
assert [d.to_json() for d in a] == [d.to_json() for d in b]
# Cross-section blob and spectator bounds are explicit; None never installs finite defaults.
forward = process.cross_section(loops=1, restrict=restriction, max_vertices=4)
unrestricted = process.cross_section(loops=1, restrict=restriction, max_vertices=4, cuts=fk.diagram.Cuts(blobs=fk.diagram.Range.unrestricted(), spectators=fk.diagram.Range.unrestricted()))
assert [d.to_json() for d in forward] == [d.to_json() for d in unrestricted]
assert fk.diagram.Cuts().blobs.maximum is None and fk.diagram.Cuts().spectators.maximum is None
for method in (fk.Process.amplitude, fk.Process.cross_section):
    assert inspect.signature(method).parameters["loops"].default is inspect.Parameter.empty
for make in (lambda: process.amplitude_request(loops=fk.diagram.Loops.forward(0)), lambda: process.cross_section_request(loops=fk.diagram.Loops.total(1))):
    try:
        make()
    except fk.diagram.GenerationError:
        pass
    else:
        raise AssertionError("wrong loop domain was accepted")

"#).unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[cfg(not(feature = "linnet-python"))]
#[test]
fn display_only_generation_keeps_progress_and_native_regions() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code = CString::new(
            r#"
import threading

model = fk.Model.from_json(MODEL_JSON)
process = model.process([1000], [1000, 1000])
caller = threading.get_ident()
updates = []

def report(progress):
    assert threading.get_ident() == caller
    updates.append(progress)

def request(**hooks):
    return process.amplitude_request(
        loops=fk.diagram.Loops.total(0),
        restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
        topology=fk.diagram.TopologyRules(max_vertices=1),
        **hooks,
    )

run = fk.diagram.Run(progress=report)
result = request().generate_diagrams(run=run)
assert result.report.completed and len(result) > 0
assert updates and updates[-1].stage == fk.diagram.Stage.Done
diagram = result.diagrams[0]
assert not hasattr(diagram, "to_graph")
assert not hasattr(diagram, "linnet_selection")
region = diagram.subgraph(edges=[diagram.edges[0].id])
assert region.n_half_edges > 0
assert region.original.id == diagram.id
assert diagram.subgraph(region).n_half_edges == region.n_half_edges
filtered = request(select=lambda view: True).generate_diagrams()
assert filtered.report.completed and len(filtered) == len(result)
"#,
        )
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn streaming_progress_reaches_python_once_per_stage_and_interval() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let code = CString::new(
            r#"
import time

request = fk.Model.qcd().process(["u", "u~"], ["g", "g"]).amplitude_request(loops=2)
updates = []
start = time.monotonic()
compact = request.generate(run=fk.diagram.Run(threads=1, progress=updates.append))
elapsed = time.monotonic() - start
# One thread prepares every diagram in its own batch, so native snapshots switch
# between dressing and preparation at least twice per diagram.
assert compact.report.completed and len(compact) > 1000
switches = sum(a.stage != b.stage for a, b in zip(updates, updates[1:]))
# Each delivery carries at most the three streaming stages; Done is the last.
assert switches <= 3 * (elapsed / 0.15 + 2), (switches, elapsed, len(compact))
assert updates[-1].stage == fk.diagram.Stage.Done
"#,
        )
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn progress_cancellation_delivers_terminal_once_on_the_calling_thread() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let code = CString::new(
            r#"
import threading
import time

request = fk.Model.qed().process(['e-', 'e+'], ['a', 'a']).amplitude_request(loops=0)
built = request.generate_diagrams()
caller = threading.get_ident()

for stop_stage in (fk.diagram.Stage.Selection, fk.diagram.Stage.Prepare, fk.diagram.Stage.Routing, fk.diagram.Stage.Numerators):
    for mode in ('callback', 'token'):
        token = fk.diagram.CancellationToken()
        observed = []
        def progress(update):
            assert threading.get_ident() == caller
            observed.append((update.stage, update.completed))
            if stop_stage == fk.diagram.Stage.Prepare and update.stage == fk.diagram.Stage.Skeletons:
                # Let native generation enqueue its final batch before the caller drains it.
                time.sleep(0.1)
            if update.stage == stop_stage:
                if mode == 'callback':
                    return False
                token.cancel()
            return None

        run = fk.diagram.Run(threads=1, progress=progress, cancellation=token)
        if stop_stage == fk.diagram.Stage.Selection:
            result = built.select(fk.diagram.Selection(), run=run)
            assert observed == [(fk.diagram.Stage.Selection, 0), (fk.diagram.Stage.Done, 0)]
        elif stop_stage in (fk.diagram.Stage.Routing, fk.diagram.Stage.Numerators):
            prepared = request.generate()
            if stop_stage == fk.diagram.Stage.Routing:
                result = prepared.route(run=run)
            else:
                result = prepared.route().apply_feynman_rules(run=run)
            assert observed == [(stop_stage, 0), (fk.diagram.Stage.Done, 0)], observed
        else:
            result = request.generate(run=run)
            assert observed == [(fk.diagram.Stage.Skeletons, 2), (fk.diagram.Stage.Dressing, 2),
                                (fk.diagram.Stage.Prepare, 2), (fk.diagram.Stage.Done, 2)]
        assert not result.report.completed
        assert sum(stage == fk.diagram.Stage.Done for stage, _ in observed) == 1, observed
        assert observed[-1][0] == fk.diagram.Stage.Done
        delivered = len(observed)
        time.sleep(0.02)
        assert len(observed) == delivered

# An exception still wins over an already queued Done and retains the same object.
expected = RuntimeError('progress failed')
observed = []
def fail(update):
    observed.append(update.stage)
    if update.stage == fk.diagram.Stage.Skeletons:
        time.sleep(0.1)
    if update.stage == fk.diagram.Stage.Prepare:
        raise expected
try:
    request.generate(run=fk.diagram.Run(threads=1, progress=fail))
except RuntimeError as error:
    assert error is expected
else:
    raise AssertionError('callback exception was lost')
assert fk.diagram.Stage.Done not in observed
delivered = len(observed)
time.sleep(0.02)
assert len(observed) == delivered

# A terminal callback exception after False takes precedence over cancellation.
expected = RuntimeError('terminal progress failed')
observed = []
def cancel_then_fail(update):
    observed.append(update.stage)
    if update.stage == fk.diagram.Stage.Skeletons:
        time.sleep(0.1)
    if update.stage == fk.diagram.Stage.Prepare:
        return False
    if update.stage == fk.diagram.Stage.Done:
        raise expected
    return None
try:
    request.generate(run=fk.diagram.Run(threads=1, progress=cancel_then_fail))
except RuntimeError as error:
    assert error is expected
else:
    raise AssertionError('terminal callback exception was lost')
assert observed.count(fk.diagram.Stage.Done) == 1
"#,
        )
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn progress_callback_cancellation_suppresses_later_native_batches() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let code = CString::new(include_str!(
            "../../tests/fixtures/progress_cross_batch_cancel.py"
        ))
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn progress_and_partial_filters_use_the_calling_python_thread() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let graph_module = PyModule::new(py, "symbolica.community.graph").unwrap();
        linnet_py::register(&graph_module).unwrap();
        locals.set_item("graph", &graph_module).unwrap();
        locals.set_item("Graph", py.get_type::<PyGraph>()).unwrap();
        let graph_module = PyModule::new(py, "symbolica.community.graph").unwrap();
        linnet_py::register(&graph_module).unwrap();
        locals
            .set_item("Orientation", graph_module.getattr("Orientation").unwrap())
            .unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        locals
            .set_item(
                "SM_MODEL_JSON",
                include_str!("../../../feynkit-model/tests/fixtures/sm.json"),
            )
            .unwrap();
        let code = CString::new(r#"
import threading

model = fk.Model.from_json(MODEL_JSON)
process = model.process([1000], [1000, 1000])
restriction = fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"])
topology = fk.diagram.TopologyRules(max_vertices=3, bridges=graph.Bridges.one_pi_in_loops(), self_loops=True,
    self_energies=fk.diagram.Veto.all(), tadpoles=fk.diagram.Veto.all(), snails=fk.diagram.Veto.massless())
caller = threading.get_ident()

for via_model in (True, False):
    def generate(progress=None, cancellation_token=None, **hooks):
        current = model.process([1000], [1000, 1000]) if via_model else process
        request = current.amplitude_request(loops=1, restrict=restriction, topology=topology, **hooks)
        run = fk.diagram.Run(threads=2, progress=progress, cancellation=cancellation_token)
        return request.generate(run=run).apply_feynman_rules(run=run).group(fk.diagram.Grouping("up_to_scalar"), run=run)

    baseline = generate()
    assert baseline.report.completed and len(baseline) > 0
    updates = []
    topologies = []

    def report(p):
        assert threading.get_ident() == caller
        assert isinstance(p, fk.diagram.GenerationProgress)
        assert p.completed >= 0
        assert p.total is None or p.completed <= p.total
        updates.append(p)

    snapshots = []
    def keep(view):
        assert threading.get_ident() == caller
        assert type(view).__name__ in ("SkeletonView", "DressingView", "GenerationDiagramView")
        assert all(stub is None or stub.data.pdg_code == 1000 for _, _, stub in view.edges())
        topologies.append((view, type(view).__name__))
        if view.is_complete:
            snapshots.append(view.complete_graph())
        return True

    result = generate(progress=report, prune_skeletons=keep, prune_dressings=keep, select=keep)
    assert result.report.completed and len(result) == len(baseline)
    assert {"SkeletonView", "DressingView", "GenerationDiagramView"} == {stage for _, stage in topologies}
    assert updates[0].stage == fk.diagram.Stage.Skeletons
    assert updates[-1].stage == fk.diagram.Stage.Done
    assert updates[-1].completed == len(result)
    stages = [fk.diagram.Stage.Skeletons, fk.diagram.Stage.Dressing, fk.diagram.Stage.Prepare, fk.diagram.Stage.Done,
        fk.diagram.Stage.Routing, fk.diagram.Stage.Numerators, fk.diagram.Stage.GroupingPreparation, fk.diagram.Stage.GroupingSamples,
        fk.diagram.Stage.GroupingComparison, fk.diagram.Stage.Grouping]
    assert list(dict.fromkeys(p.stage for p in updates)) == stages
    for before, after in zip(updates, updates[1:]):
        if before.stage == after.stage:
            assert before.completed <= after.completed
    # Scoped views expire, while explicitly materialized snapshots remain independent.
    for view, _ in topologies:
        try:
            view.n_vertices
        except ReferenceError:
            pass
        else:
            raise AssertionError("callback view escaped its scope")
    assert snapshots
    snapshots[0].add_node(graph.node(data=42))
    assert len(generate()) == len(baseline)

    updates.clear()
    empty = generate(progress=report, prune_skeletons=lambda view: False)
    assert empty.report.completed and len(empty) == 0
    assert updates[-1].stage == fk.diagram.Stage.Done and updates[-1].completed == 0

    for keyword in ("progress", "prune_skeletons", "prune_dressings", "select"):
        expected = RuntimeError("callback failed")
        def fail(*args):
            raise expected
        try:
            generate(**{keyword: fail})
        except RuntimeError as error:
            assert error is expected
        else:
            raise AssertionError("callback exception was lost")
        try:
            generate(**{keyword: 1})
        except TypeError:
            pass
        else:
            raise AssertionError("non-callable callback was accepted")
    for keyword in ("prune_skeletons", "prune_dressings", "select"):
        token = fk.diagram.CancellationToken()
        calls = []
        def cancel(view):
            calls.append(type(view).__name__)
            token.cancel()
            return True
        cancelled = generate(cancellation_token=token, **{keyword: cancel})
        assert calls == [{"prune_skeletons": "SkeletonView", "prune_dressings": "DressingView", "select": "GenerationDiagramView"}[keyword]]
        assert not cancelled.report.completed
        try:
            generate(**{keyword: lambda view: 1})
        except TypeError:
            pass
        else:
            raise AssertionError("a truthy non-bool verdict was accepted")
    assert len(generate()) == len(baseline)

# Directed snapshot edges carry the electron and point along its flow. External legs are the
# dangling half-edges of their edges: the incoming electron flows into the graph, so its leg is
# the sink, and the incoming positron is an electron flowing out, so its leg is the source.
sm_model = fk.Model.from_json(SM_MODEL_JSON)
legs = set()
def flows(view):
    graph = view.complete_graph()
    if graph is None:
        return True
    for edge in graph.edges():
        if edge.orientation == Orientation.Undirected:
            continue
        assert edge.orientation == Orientation.Default and edge.data.pdg_code == 11
        if edge.source is None:
            legs.add(("sink", edge.sink.data))
        elif edge.sink is None:
            legs.add(("source", edge.source.data))
    return True
annihilation = sm_model.process(["e-", "e+"], ["a", "a"])
assert len(annihilation.amplitude_request(loops=0, restrict=fk.diagram.Restrict().only_particles(["e-",22]), prune_dressings=flows).generate()) == 2
assert legs == {("sink", ("incoming", 0)), ("source", ("incoming", 1))}
"#).unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[cfg(unix)]
#[test]
fn python_signals_interrupt_both_generation_entry_points() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let graph_module = PyModule::new(py, "symbolica.community.graph").unwrap();
        linnet_py::register(&graph_module).unwrap();
        locals.set_item("graph", &graph_module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code = CString::new(
                r#"
import signal
import threading

model = fk.Model.from_json(MODEL_JSON)
process = model.process([1000], [1000, 1000])
restriction = fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"])
request = process.amplitude_request(loops=6, restrict=restriction, max_vertices=13)

def interrupt(signum, frame):
    raise expected_error("generation interrupted")

previous_handler = signal.signal(signal.SIGALRM, interrupt)
try:
    for expected_error in (KeyboardInterrupt, RuntimeError):
        for entry in (request.generate, request.count):
            signal.setitimer(signal.ITIMER_REAL, 0.05)
            try:
                entry(run=fk.diagram.Run(threads=2))
            except expected_error as error:
                assert str(error) == "generation interrupted"
            else:
                raise AssertionError("generation ignored its Python signal handler")
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)
    # The invoking thread must service signals while an opted-in worker releases the GIL.
    released = threading.Event()
    worker_calls = []
    expected = KeyboardInterrupt("slow worker interrupted")
    def release_and_interrupt(signum, frame):
        released.set()
        raise expected
    signal.signal(signal.SIGALRM, release_and_interrupt)
    def slow(view):
        worker_calls.append(1)
        signal.setitimer(signal.ITIMER_REAL, 0.05)
        assert released.wait(2), "calling thread did not service the signal"
        return True
    try:
        process.amplitude_request(loops=fk.diagram.Loops.total(1), restrict=restriction,
            topology=fk.diagram.TopologyRules(max_vertices=3), prune_skeletons=slow).generate(
                run=fk.diagram.Run(threads=2, thread_safe=True))
    except KeyboardInterrupt as error:
        assert error is expected
    else:
        raise AssertionError("worker callback blocked signal delivery")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
    assert worker_calls == [1]
finally:
    signal.signal(signal.SIGALRM, previous_handler)

# Interruption belongs to one call; subsequent generation must still complete.
result = process.amplitude_request(loops=0, restrict=restriction).generate(run=fk.diagram.Run(threads=2))
assert result.report.completed
assert len(result) == 1
"#,
            )
            .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn process_metadata_and_selectors_are_typed_and_round_trip() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let graph_module = PyModule::new(py, "symbolica.community.graph").unwrap();
        linnet_py::register(&graph_module).unwrap();
        locals.set_item("graph", &graph_module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        locals
            .set_item(
                "SM_MODEL_JSON",
                include_str!("../../../feynkit-model/tests/fixtures/sm.json"),
            )
            .unwrap();
        let code = CString::new(
                r#"
by_name = fk.diagram.ParticleSelector.by_name("1")
by_pdg = fk.diagram.ParticleSelector.by_pdg(1)
model = fk.Model.from_json(MODEL_JSON)
particle = model.particle("scalar_0")

assert by_name.name == "1"
try:
    by_name.pdg
except TypeError:
    pass
else:
    raise AssertionError("named selectors must reject PDG access")
assert by_name.is_name and not by_name.is_pdg
try:
    by_pdg.name
except TypeError:
    pass
else:
    raise AssertionError("PDG selectors must reject name access")
assert by_pdg.pdg == 1
assert by_pdg.is_pdg and not by_pdg.is_name
assert by_name == "1"
assert by_pdg == 1
assert by_name != by_pdg
try:
    by_pdg.pdg = 2
except AttributeError:
    pass
else:
    raise AssertionError("particle selectors must be immutable")

by_name = fk.diagram.ParticleSelector.by_name("scalar_1")
by_pdg = fk.diagram.ParticleSelector.by_pdg(1001)
mixed_process = model.process([particle, by_name, "scalar_2", 1001], [particle.antiparticle])
assert [
    selector.name if selector.is_name else selector.resolve(model).pdg_code
    for selector in mixed_process.incoming
] == [1000, "scalar_1", "scalar_2", 1001]
assert mixed_process.outgoing_alternatives[0][0].resolve(model).pdg_code == 1000

sm_model = fk.Model.from_json(SM_MODEL_JSON)
gluon = sm_model.particle_by_pdg(21)
gluon_process = sm_model.process([gluon], [gluon.antiparticle])
assert gluon_process.incoming[0].resolve(sm_model).pdg_code == 21
assert gluon_process.outgoing_alternatives[0][0].resolve(sm_model).pdg_code == 21

bottom = sm_model.particle_by_pdg(5)
bottom_process = sm_model.process([bottom], [bottom.antiparticle])
assert bottom_process.incoming[0].resolve(sm_model).pdg_code == 5
assert bottom_process.outgoing_alternatives[0][0].resolve(sm_model).pdg_code == -5

process = model.process([by_name, by_pdg], [fk.diagram.ParticleSelector.by_name("scalar_2"), fk.diagram.ParticleSelector.by_pdg(1000)])
assert all(isinstance(selector, fk.diagram.ParticleSelector) for selector in process.incoming)
assert process.incoming == [by_name, by_pdg]
assert process.outgoing_alternatives[0][0].name == "scalar_2"
assert process.outgoing_alternatives[0][1].pdg == 1000

round_tripped = model.process(process.incoming, process.outgoing_alternatives[0])
assert round_tripped.incoming == process.incoming
assert round_tripped.outgoing_alternatives == process.outgoing_alternatives
assert not hasattr(round_tripped, "particle_veto")
assert not hasattr(process, "loop_count")

selected = sm_model.process(["e-", "e+"], ["a", "a"])
restriction = fk.diagram.Restrict().only_particles([sm_model.particle("e-"), 22])
request = selected.amplitude_request(loops=0, restrict=restriction)
assert len(request.generate()) == 2
assert len(request.generate_diagrams().to_amplitude().diagrams) == 2
assert len(selected.cross_section_request(loops=1, restrict=restriction, max_vertices=4, cuts=fk.diagram.Cuts(blobs=fk.diagram.Range.exact(1), spectators=fk.diagram.Range.exact(0))).generate()) > 0
assert len(selected.amplitude_request(loops=0, restrict=fk.diagram.Restrict().only_particles([])).generate()) == 0
assert len(selected.amplitude_request(loops=0).generate()) == 2
assert len(selected.amplitude_request(loops=0, restrict=restriction.exclude_particles(["e-"])).generate()) == 0
# Resolved aliases share identity; repeated allow clauses intersect after resolution.
assert len(selected.amplitude_request(loops=0, restrict=restriction.only_particles([11,"a"])).generate()) == 2
assert len(selected.amplitude_request(loops=0, restrict=restriction.only_particles(["a"])).generate()) == 0
try:
    selected.amplitude_request(loops=0, restrict=fk.diagram.Restrict().only_particles(["missing_particle"]))
except fk.diagram.GenerationError:
    pass
else:
    raise AssertionError("particle selection accepted an unknown species")

cross_section = model.process([particle, by_pdg], [by_name])
cross_section = cross_section.with_final_state_alternatives(
    [[particle.antiparticle], [by_name], [by_pdg], ["scalar_2"], [1002]],
)
assert cross_section.incoming[0].resolve(model).pdg_code == 1000
assert cross_section.outgoing_alternatives[0][0].resolve(model).pdg_code == 1000
assert cross_section.outgoing_alternatives[1:] == [
    [by_name],
    [by_pdg],
    [fk.diagram.ParticleSelector.by_name("scalar_2")],
    [fk.diagram.ParticleSelector.by_pdg(1002)],
]

for particle_veto in ([particle, 1001], ["scalar_0"]):
    assert len(model.process([particle], [particle, particle]).amplitude_request(loops=0, restrict=fk.diagram.Restrict().exclude_particles(particle_veto)).generate()) == 0

foreign_model = fk.Model.from_json(MODEL_JSON.replace("scalar_0", "foreign_scalar_0"))
foreign_particle = foreign_model.particle("foreign_scalar_0")
for make in (
    lambda: model.process([foreign_particle], [foreign_particle.antiparticle]),
    lambda: model.process([particle], [particle,particle]).amplitude_request(loops=0, restrict=fk.diagram.Restrict().only_particles([foreign_particle])),
    lambda: model.process([particle], [particle,particle]).amplitude_request(loops=0, restrict=fk.diagram.Restrict().only_vertices([foreign_model.vertex_rules[0]])),
):
    try:
        make()
    except fk.diagram.GenerationError as error:
        assert "model" in str(error)
    else:
        raise AssertionError("foreign model identity was silently discarded")
"#,
            )
            .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn python_callbacks_reenter_shared_run() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code = CString::new(
            r#"
model = fk.Model.from_json(MODEL_JSON)
process = model.process([1000], [1000, 1000])
criteria = dict(
    loops=fk.diagram.Loops.total(0),
    restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
    topology=fk.diagram.TopologyRules(max_vertices=1),
)
run = fk.diagram.Run(threads=2)
baseline = process.amplitude_request(**criteria).generate(run=run)
assert baseline.report.completed and len(baseline) > 0
visited = [False, False]


def generate(depth):
    def keep(view):
        if not visited[depth]:
            visited[depth] = True
            nested = generate(depth + 1)
            assert nested.report.completed and len(nested) == len(baseline)
        return True

    hooks = {"prune_skeletons": keep} if depth < len(visited) else {}
    return process.amplitude_request(**criteria, **hooks).generate(run=run)


# Two waiting callback coordinators must not exhaust the shared two-worker pool.
result = generate(0)
assert all(visited)
assert result.report.completed and len(result) == len(baseline)
"#,
        )
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

/// Typed Python dressing predicates, batched on the calling thread, prune like the same
/// native predicate: the same diagrams with the same names,
/// ids, symmetry and overall factors, in the same order at every thread count.
#[test]
fn python_typed_hooks_prune_like_rust_hooks() {
    let model = Arc::new(Model::qcd());
    let ghosts: Vec<_> = model
        .particles()
        .iter()
        .filter(|particle| particle.is_ghost())
        .collect();
    let ghost_ids: Vec<_> = ghosts
        .iter()
        .map(|particle| model.particle_id(&particle.name).unwrap())
        .collect();
    let process = Process::new(["g", "g"], ["g", "g"]);
    let request = Request::amplitude(process.clone(), feynkit_generator::Loops::total(1..=1))
        .with_topology(feynkit_generator::TopologyRules {
            self_loops: false,
            ..Default::default()
        });
    let naming = feynkit_generator::NumeratorOptions::default()
        .with_naming(feynkit_generator::Naming::Named { prefix: "D".into() });
    let summary = |result: &feynkit_generator::BuiltDiagramSet| {
        result
            .diagrams()
            .iter()
            .map(|diagram| {
                (
                    diagram.name().map(str::to_owned),
                    diagram.id().unwrap(),
                    diagram.symmetry_factor(),
                    diagram.overall_factor().to_canonical_string(),
                )
            })
            .collect::<Vec<_>>()
    };
    Python::initialize();
    Python::attach(|py| {
        let locals = PyDict::new(py);
        let pdgs: Vec<_> = ghosts.iter().map(|particle| particle.pdg_code).collect();
        locals.set_item("GHOSTS", pdgs).unwrap();
        let code = CString::new(
                "def keep(view):\n    return all(stub is None or stub.data.pdg_code not in GHOSTS for _, _, stub in view.edges())\n",
            )
            .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
        let keep: Py<PyAny> = locals.get_item("keep").unwrap().unwrap().unbind();
        let mut sequential = None;
        for threads in [1, 8, 32] {
            let ghost_ids = ghost_ids.clone();
            let run = Run::default().threads(threads);
            let rust = request
                .clone()
                .prune_dressings(move |view| {
                    view.edges()
                        .all(|edge| edge.stub.is_none_or(|stub| !ghost_ids.contains(stub.field)))
                })
                .generate(model.clone(), &run)
                .unwrap()
                .build(&naming, &run)
                .unwrap();
            let python_request = RequestCore {
                inner: request.clone(),
                model: model.clone(),
                prune_skeletons: None,
                prune_dressings: Some(keep.clone_ref(py)),
                select: None,
                worker_hooks: Default::default(),
                check_heredity: false,
            };
            let controls = PyRun {
                inner: run.clone(),
                progress: None,
                thread_safe: false,
            };
            let compact = python_request.compact(py, Some(&controls), None).unwrap();
            let python = compact.inner.build(&naming, &run).unwrap();
            assert_eq!(summary(&python), summary(&rust), "{threads} threads");
            let sequential = sequential.get_or_insert_with(|| summary(&rust));
            assert_eq!(&summary(&rust), sequential, "{threads} threads");
            assert_eq!(sequential.len(), 277);
        }
    });
}

#[test]
fn worker_permission_keeps_progress_on_caller_and_preserves_failures_and_gc() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code=CString::new(r#"
import gc
import sys
import threading
import weakref
model = fk.Model.from_json(MODEL_JSON)
process = model.process([1000], [1000,1000])
criteria = dict(loops=fk.diagram.Loops.total(1), restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]), topology=fk.diagram.TopologyRules(max_vertices=3))
caller = threading.get_ident()
workers = set()
progress_threads = set()
def keep(view):
    workers.add(threading.get_ident())
    return True
run = fk.diagram.Run(threads=2, thread_safe=True, progress=lambda p: progress_threads.add(threading.get_ident()))
result = process.amplitude_request(**criteria, prune_skeletons=keep, prune_dressings=keep, select=keep).generate(run=run)
assert result.report.completed and len(result) > 0
assert progress_threads == {caller}
assert len(workers) == 1
assert workers == {caller} if sys.platform in ("emscripten","wasi") else caller not in workers
# Reject before allocating an unsendable Graph; retained views expire and collect safely.
retained = []
snapshots = []
def inspect_snapshot(view):
    assert view.n_vertices > 0
    retained.append(view)
    for method in (view.graph, view.complete_graph):
        if sys.platform in ("emscripten", "wasi"):
            snapshot = method()
            if snapshot is not None:
                snapshots.append(snapshot)
        else:
            try:
                method()
            except RuntimeError as error:
                assert "Graph snapshots require thread_safe=False on FeynKit Run and hooks" in str(error)
            else:
                raise AssertionError("a worker created an unsendable Graph")
    return True
snapshot_result = process.amplitude_request(**criteria, prune_skeletons=inspect_snapshot,
    prune_dressings=inspect_snapshot, select=inspect_snapshot).generate(run=run)
assert snapshot_result.report.completed and len(snapshot_result) == len(result)
for view in retained:
    try:
        view.graph()
    except ReferenceError:
        pass
    else:
        raise AssertionError("retained worker view did not expire")
for snapshot in snapshots:
    assert snapshot.n_nodes > 0
retained.clear()
del view
gc.collect()
if sys.platform not in ("emscripten", "wasi"):
    nested_errors = []
    def inspect_on_nested_worker(view):
        def inspect():
            try:
                view.graph()
            except RuntimeError as error:
                nested_errors.append(str(error))
        worker = threading.Thread(target=inspect)
        worker.start()
        worker.join()
        assert "Graph snapshots require thread_safe=False on FeynKit Run and hooks" in nested_errors[-1]
        return False
    assert len(process.amplitude_request(**criteria, prune_skeletons=inspect_on_nested_worker).generate()) == 0
    assert nested_errors
for hook in ("prune_skeletons","prune_dressings","select"):
    expected = RuntimeError("worker callback failed")
    calls = []
    def fail(view):
        calls.append(1)
        raise expected
    try:
        process.amplitude_request(**criteria, **{hook: fail}).generate(run=fk.diagram.Run(thread_safe=True))
    except RuntimeError as error:
        assert error is expected
    else:
        raise AssertionError("worker exception was lost")
    assert calls == [1]
    token = fk.diagram.CancellationToken()
    calls.clear()
    def cancel(view):
        calls.append(1)
        token.cancel()
        return True
    cancelled = process.amplitude_request(**criteria, **{hook: cancel}).generate(run=fk.diagram.Run(thread_safe=True,cancellation=token))
    assert calls == [1] and not cancelled.report.completed
# None continues; explicit False cancels; truthy unrelated values never coerce.
assert process.amplitude_request(**criteria).generate(run=fk.diagram.Run(progress=lambda p: None)).report.completed
assert not process.amplitude_request(**criteria).generate(run=fk.diagram.Run(progress=lambda p: False)).report.completed
# Final progress runs before each native owner seals its completion status.
def stop_at_done(update):
    return update.stage != fk.diagram.Stage.Done
request = process.amplitude_request(**criteria)
assert not request.generate(run=fk.diagram.Run(progress=stop_at_done)).report.completed
assert not request.count(run=fk.diagram.Run(progress=stop_at_done)).complete
assert not result.apply_feynman_rules(run=fk.diagram.Run(progress=stop_at_done)).report.completed
built = result.apply_feynman_rules()
assert not built.group(fk.diagram.Grouping(), run=fk.diagram.Run(progress=stop_at_done)).report.completed
build_updates = []
result.apply_feynman_rules(run=fk.diagram.Run(progress=lambda p: build_updates.append((p.stage, p.completed))))
assert [count for stage, count in build_updates if stage == fk.diagram.Stage.Numerators][0] == 0
for invalid in (1,"yes",object()):
    try:
        process.amplitude_request(**criteria).generate(run=fk.diagram.Run(progress=lambda p: invalid))
    except TypeError as error:
        assert "None or bool" in str(error)
    else:
        raise AssertionError("progress accepted a non-bool verdict")
def cycle():
    owner = {}
    def predicate(view):
        assert owner["request"] is not None
        return True
    request = process.amplitude_request(**criteria, prune_skeletons=predicate)
    owner["request"] = request
    compact = request.generate()
    return weakref.ref(predicate), compact
reference, compact = cycle()
gc.collect()
assert reference() is None and len(compact) > 0
"#).unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn staged_python_amplitude_preserves_squared_pairs_after_selection_and_grouping() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        locals
            .set_item(
                "MODEL_JSON",
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            )
            .unwrap();
        let code=CString::new(r#"
import copy
import json
definition = json.loads(MODEL_JSON)
low = next(rule for rule in definition["vertex_rules"] if rule["name"] == "V_3_SCALAR_000")
high = copy.deepcopy(low)
high["name"] = "V_3_HIGH"
high["couplings"] = [["HIGH"]]
definition["vertex_rules"] = [low,high]
coupling = copy.deepcopy(definition["couplings"][0])
coupling["name"] = "HIGH"
coupling["orders"] = [["QCD",2]]
definition["couplings"].append(coupling)
model = fk.Model.from_json(json.dumps(definition))
request = model.process(["scalar_0"],["scalar_0","scalar_0"]).amplitude_request(loops=0, orders=fk.diagram.Orders().squared_exact("QCD",3))
compact = request.generate()
assert len(compact) == request.count().diagrams == 2
built = compact.apply_feynman_rules(fk.diagram.NumeratorOptions(name_prefix=fk.diagram.Naming.named()))
grouping = fk.diagram.Grouping("identical",check_canonical_numerator=True)
grouped = built.group(grouping)
assert len(grouped) == 2
restricted = grouped.to_amplitude().squared().expression().to_expression()
unrestricted = fk.Amplitude(list(grouped)).squared().expression().to_expression()
assert restricted * 2 == unrestricted
for diagram in built:
    selected = built.select(fk.diagram.Selection(select=[diagram.name])).group(grouping)
    assert len(selected) == 1
    assert selected.to_amplitude().squared().expression().to_expression() == 0
"#).unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn python_requests_name_the_order_of_counterterms() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let code = CString::new(
            r#"
import json
import warnings

file = json.loads(fk.Model.phi4().to_json())
file["schema_version"] = 2
file["orders"].append(
    {"name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"}
)
file["couplings"].append(
    {
        "name": "GC_CT",
        "expression": "-1𝑖*lam^2",
        "value": None,
        "orders": [["SCALAR", 2], ["CT", 1]],
    }
)
[tree] = file["vertex_rules"]
file["vertex_rules"].append(
    {**tree, "name": "V_CT", "couplings": [["GC_CT"]], "role": "ct_finite", "loop_order": 1}
)
model = fk.Model.from_json(json.dumps(file))

tree, counterterm = model.vertex_rules
assert (tree.role, tree.loop_order) == ("tree", 0)
assert (counterterm.role, counterterm.loop_order) == ("ct_finite", 1)
assert "role" not in repr(tree) and "Role" not in tree._repr_html_()
assert 'role="ct_finite", loop_order=1' in repr(counterterm)
assert "ct_finite, loop order 1" in counterterm._repr_html_()


def rules(diagrams):
    return [[vertex.interaction for vertex in diagram.vertices] for diagram in diagrams]


particle = tree.particles[0]
process = model.process([particle, particle], [particle, particle])
request = process.amplitude_request(loops=0)
assert "unrestricted, but CT = 0 unless named" in request._repr_html_()
diagrams = request.generate_diagrams()
assert rules(diagrams) == [[tree.name]]
assert diagrams.report.omitted_counterterms == ["V_CT"]
assert "V_CT" in diagrams.report._repr_html_()
diagrams = process.generate_diagrams(loops=0, orders={"CT": 1})
assert rules(diagrams) == [["V_CT"]]
assert diagrams.report.omitted_counterterms == []
assert "left out" not in diagrams.report._repr_html_()

# The counts have the entry of the report, and an amplitude, which has no report, warns.
counts = request.count()
assert counts.omitted_counterterms == ["V_CT"]
assert "V_CT" in counts._repr_html_()
assert repr(counts).endswith('complete=true, omitted_counterterms=["V_CT"])')
counts = request.orders({"CT": 0}).count()
assert counts.omitted_counterterms == []
assert "V_CT" not in counts._repr_html_()
assert repr(counts).endswith("complete=true)")
for orders, expected in (({}, True), ({"CT": 0}, False), ({"CT": 1}, False)):
    for amplitude in (
        lambda: process.amplitude(loops=0, orders=orders),
        lambda: request.orders(orders).amplitude(),
        process.generate_diagrams(loops=0, orders=orders).to_amplitude,
    ):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            amplitude()
        assert [warning.category for warning in caught] == [UserWarning] * expected
        assert all("1 counterterm rule: 'V_CT'" in str(warning.message) for warning in caught)

# A selection of the rule asks for it together with its order, in either sequence.
selected = request.only_vertices([counterterm])
for both in (selected.orders({"CT": 1}), request.orders({"CT": 1}).only_vertices([counterterm])):
    assert rules(both.generate_diagrams()) == [["V_CT"]]
try:
    selected.generate_diagrams()
except fk.diagram.GenerationError as error:
    assert "'V_CT'" in str(error) and "power of 'CT'" in str(error)
else:
    raise AssertionError("a selection of a rule that is left out was accepted")

# A plain order bounds the forward graph, and one of the cut amplitude each side of the cut.
forward = process.cross_section_request(loops=1)
side = fk.diagram.CutAmplitude(orders={"CT": 1})
assert rules(forward.generate_diagrams()) == [[tree.name] * 2]
found = rules(forward.orders({"CT": 1}).generate_diagrams())
assert found and all(sorted(names) == ["V_CT", tree.name] for names in found)
both = forward.cuts(fk.diagram.Cuts(amplitude=side))
assert rules(both.generate_diagrams()) == [["V_CT"] * 2]
assert "0 unless named" in forward._repr_html_() and "0 unless named" not in both._repr_html_()
try:
    forward.orders(fk.diagram.Orders(perturbative={"CT": 1}))
except fk.diagram.GenerationError as error:
    assert "'CT' counts the loops of counterterms" in str(error)
else:
    raise AssertionError("the order of counterterms was accepted as a perturbative one")
"#,
        )
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn staged_python_selection_uses_run_progress_cancellation_and_errors() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        let code = CString::new(r#"
import threading
model = fk.Model.qed()
built = model.process(["e-","e+"],["a","a"]).generate_diagrams(loops=0)
assert len(built) == 2
calling_thread = threading.get_ident()
updates = []
def record(update):
    assert threading.get_ident() == calling_thread
    updates.append((update.stage,update.completed,update.total))
empty = built.select(fk.diagram.Selection(select=[]), run=fk.diagram.Run(threads=1,progress=record))
assert len(empty) == 0 and empty.report.completed
assert updates[0] == (fk.diagram.Stage.Selection,0,2)
assert updates[-1] == (fk.diagram.Stage.Done,0,0)
# Interior updates may coalesce, but the completed scan remains visible.
assert updates[-2] == (fk.diagram.Stage.Selection,2,2)
updates.clear()
assert empty.select(fk.diagram.Selection(),run=fk.diagram.Run(progress=record)).report.completed
assert updates == [(fk.diagram.Stage.Selection,0,0),(fk.diagram.Stage.Done,0,0)]
def cancel_before_work(update):
    return update.stage != fk.diagram.Stage.Selection
cancelled = built.select(fk.diagram.Selection(),run=fk.diagram.Run(progress=cancel_before_work))
assert len(cancelled) == 0 and not cancelled.report.completed
assert not cancelled.select(fk.diagram.Selection()).report.completed
assert len(built) == 2 and built.report.completed
assert not built.select(fk.diagram.Selection(),run=fk.diagram.Run(progress=lambda p:p.stage != fk.diagram.Stage.Done)).report.completed
expected = RuntimeError("selection progress failed")
seen = []
def fail(update):
    seen.append((update.stage,update.completed))
    raise expected
try:
    built.select(fk.diagram.Selection(),run=fk.diagram.Run(progress=fail))
except RuntimeError as error:
    assert error is expected
else:
    raise AssertionError("selection lost its progress exception")
assert seen == [(fk.diagram.Stage.Selection,0)]
try:
    built.select(fk.diagram.Selection(),run=fk.diagram.Run(progress=lambda _:1))
except TypeError as error:
    assert "None or bool" in str(error)
else:
    raise AssertionError("selection accepted a non-bool progress verdict")
forced = fk.diagram.Selection(forced_cuts=[[999]])
try:
    built.select(forced)
except fk.diagram.GenerationError:
    pass
else:
    raise AssertionError("complete selection lost its unknown-cut error")
cancelled = built.select(forced,run=fk.diagram.Run(progress=cancel_before_work))
assert len(cancelled) == 0 and not cancelled.report.completed
assert not cancelled.select(forced).report.completed
"#).unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn python_flavour_classes_preserve_physics_assignments_and_ranked_fields() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let graph = PyModule::new(py, "symbolica.community.graph").unwrap();
        linnet_py::register(&graph).unwrap();
        let locals = PyDict::new(py);
        locals.set_item("fk", &module).unwrap();
        locals.set_item("graph", &graph).unwrap();
        let code = CString::new(
            r#"from fractions import Fraction

assert fk.diagram.Classes is graph.Classes
assert fk.diagram.Bridges is graph.Bridges
model = fk.Model.standard_model()
process = model.process([22], [22])
restriction = fk.diagram.Restrict().only_particles([11, 13, 22])
rule_ids = {rule.name: index for index, rule in enumerate(model.vertex_rules)}
criteria = dict(
    loops=fk.diagram.Loops.total(1),
    restrict=restriction,
    topology=fk.diagram.TopologyRules(self_loops=False),
)


def leg_key(leg):
    return None if leg is None else (leg.state, leg.index)


def endpoint(half_edge):
    if half_edge is None:
        return (-1, "", -1)
    label = leg_key(half_edge.data)
    return (half_edge.node.index, *(label if label is not None else ("", -1)))


def exact(diagrams):
    result = {}
    for diagram in diagrams:
        canonical, _, aut, _ = diagram.graph.canonize(
            node_key=lambda rule: rule_ids[rule.name],
            edge_key=lambda particle: particle.pdg_code,
            half_edge_key=leg_key,
        )
        edges = []
        for edge in canonical.edges():
            ends = (endpoint(edge.source), endpoint(edge.sink))
            directed = edge.orientation != graph.Orientation.Undirected
            if not directed:
                ends = tuple(sorted(ends))
            elif edge.orientation == graph.Orientation.Reversed:
                ends = ends[::-1]
            edges.append((edge.data.pdg_code, directed, ends))
        key = (
            tuple(rule_ids[node.data.name] for node in canonical.nodes()),
            tuple(sorted(edges)),
        )
        assert key not in result
        assert aut == diagram.aut
        result[key] = (
            diagram.aut,
            tuple(sorted(rule_ids[rule.name] for rule in diagram.rules)),
        )
    return result


reference = None
for mode in (fk.diagram.Classes.none(), graph.Classes.auto(), None):
    options = {} if mode is None else {"classes": mode}
    run = fk.diagram.Run(threads=1, **options)
    request = process.amplitude_request(**criteria)
    assert not hasattr(request, "classes")
    counts = request.count(run=run)
    diagrams = request.generate(run=run)
    assert counts.complete and diagrams.report.completed
    assert counts.diagrams == len(diagrams) == 2
    assert counts.sum_inv_aut == Fraction(2)
    actual = exact(diagrams)
    assert len(actual) == 2
    if reference is None:
        reference = actual
    else:
        assert actual == reference
    sewn = model.process([11, -11], [22, 22]).cross_section_request(loops=1)
    assert not hasattr(sewn, "classes")

retained, classes, particles, terminal_checks = [], [], [], []


def inspect(view):
    for index, (_, _, stub) in enumerate(view.edges()):
        value = view.field(index)
        flow = view.flow(index)
        if value is None:
            assert stub is None and flow is None
            continue
        assert type(value) is graph.Dressed
        retained.append(view)
        if value.kind == "class":
            assert type(value.members) is tuple and len(value.members) == 2
            assert {member.pdg_code for member in value.members} == {11, 13}
            assert all(type(member) is fk.model.Particle for member in value.members)
            assert value.particle is None and stub is None
            assert flow in (graph.Flow.Source, graph.Flow.Sink)
            classes.append(value)
        else:
            assert value.kind == "particle" and value.members is None
            assert type(value.particle) is fk.model.Particle
            assert value.particle.pdg_code in {11, 13}
            assert stub.data is value.particle
            assert flow == (graph.Flow.Source if stub.direction else graph.Flow.Sink)
            particles.append(value)
    return True


def select(view):
    assert type(view) is graph.GenerationDiagramView
    assert graph.GenerationDiagramView is not graph.DiagramView
    for index, _ in enumerate(view.edges()):
        value = view.field(index)
        assert value is not None and value.kind == "particle"
        terminal_checks.append(value)
    return inspect(view)


# Model particle IDs have gaps here; the callback's rank table must restore actual records.
request = process.amplitude_request(**criteria, prune_dressings=inspect, select=select)
assert not request.class_dressings
observed = request.generate(run=fk.diagram.Run(threads=2))
assert observed.report.completed and exact(observed) == reference
assert particles and not classes
particles.clear()
terminal_checks.clear()
request.class_dressings = True
assert request.class_dressings
observed = request.generate(run=fk.diagram.Run(threads=2))
assert observed.report.completed and exact(observed) == reference
assert classes and particles
assert terminal_checks, "completed-field assertions must execute"
for value in classes:
    assert {member.pdg_code for member in value.members} == {11, 13}
    assert all(
        any(particle.particle is member for particle in particles)
        for member in value.members
    )
for view in retained:
    for access in (view.field, view.flow):
        try:
            access(0)
        except ReferenceError:
            pass
        else:
            raise AssertionError("field/flow escaped the callback scope")

# A particle-only veto must reject a complete flavour in both callback modes.
electron_criteria = dict(criteria, restrict=fk.diagram.Restrict().only_particles([11, 22]))
electron_reference = exact(
    process.amplitude_request(**electron_criteria).generate(
        run=fk.diagram.Run(threads=1, classes=fk.diagram.Classes.none())
    )
)
assert len(electron_reference) == 1 and electron_reference != reference
for worker in (False, True):
    for opt_in in (False, True):
        request = process.amplitude_request(**criteria)
        request.class_dressings = opt_in

        @request.prune_dressings(thread_safe=worker)
        def electrons_only(view):
            for index, _ in enumerate(view.edges()):
                value = view.field(index)
                if value is None:
                    continue
                if value.kind == "class":
                    assert opt_in
                elif abs(value.particle.pdg_code) == 13:
                    return False
            return True

        selected = request.generate(run=fk.diagram.Run(threads=2, thread_safe=worker))
        assert selected.report.completed and exact(selected) == electron_reference

# Execute the exported property's examples against the valid request setup above.
import doctest

request.class_dressings = False
example = doctest.DocTestParser().get_doctest(
    fk.diagram.AmplitudeRequest.class_dressings.__doc__,
    dict(request=request),
    "AmplitudeRequest.class_dressings",
    "AmplitudeRequest.class_dressings",
    0,
)
result = doctest.DocTestRunner().run(example)
assert result.failed == 0 and result.attempted >= 2
"#,
        )
        .unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
    });
}

#[test]
fn request_decorators_preserve_dispatch_gc_and_heredity_contracts() {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals
            .set_item("__name__", "request_decorator_contract")
            .unwrap();
        let code = CString::new(include_str!("../../tests/request_decorator_contract.py")).unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
        locals
            .get_item("check_request_decorators")
            .unwrap()
            .unwrap()
            .call1((
                &module,
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            ))
            .unwrap();
    });
}

/// Run one function of `tests/staged_shorthand_contract.py` with the native module.
fn check_staged_shorthands(check: &str, with_model: bool) {
    Python::initialize();
    Python::attach(|py| {
        let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
        crate::initialize_feynkit(&module).unwrap();
        let locals = PyDict::new(py);
        locals
            .set_item("__name__", "staged_shorthand_contract")
            .unwrap();
        let code = CString::new(include_str!("../../tests/staged_shorthand_contract.py")).unwrap();
        py.run(&code, Some(&locals), Some(&locals)).unwrap();
        let check = locals.get_item(check).unwrap().unwrap();
        if with_model {
            check.call1((
                &module,
                include_str!("../../tests/fixtures/scalars_2p_3p.json"),
            ))
        } else {
            check.call1((&module,))
        }
        .unwrap();
    });
}

#[test]
fn range_and_order_shorthands_match_typed_inputs_and_reject_bools() {
    check_staged_shorthands("check_range_and_order_shorthands", false);
}

#[test]
fn amputated_topology_preset_matches_rust_and_accepts_overrides() {
    check_staged_shorthands("check_topology_presets", false);
}

#[test]
fn name_prefix_shorthand_keeps_names_opt_in() {
    check_staged_shorthands("check_name_prefix_shorthand", false);
}

#[test]
fn sector_models_keep_requested_flavors_and_masses() {
    check_staged_shorthands("check_sector_models", false);
}

#[test]
fn eager_process_methods_return_what_they_name() {
    check_staged_shorthands("check_eager_process_methods", false);
}

#[test]
fn fluent_requests_refine_immutably_and_keep_hooks() {
    check_staged_shorthands("check_fluent_requests", false);
}

#[test]
fn feynman_rules_apply_to_compact_and_routed_diagrams() {
    check_staged_shorthands("check_feynman_rule_stages", false);
}

#[test]
fn request_shorthands_keep_explicit_loop_domains() {
    check_staged_shorthands("check_request_shorthands", true);
}

#[test]
fn inline_numerator_options_exclude_explicit_options() {
    check_staged_shorthands("check_inline_numerator_options", false);
}

#[test]
fn request_build_preserves_hooks_progress_and_cancellation() {
    check_staged_shorthands("check_request_build_execution", false);
}

#[test]
fn concise_standard_model_amplitude_matches_typed_form() {
    check_staged_shorthands("check_standard_model_snippet", false);
}

#[test]
fn grouping_accepts_mode_strings_and_rejects_other_inputs() {
    check_staged_shorthands("check_grouping_shorthand", false);
}

#[test]
fn restrict_keywords_match_chained_clauses_and_exclude_restrict() {
    check_staged_shorthands("check_restrict_keywords", true);
}

#[test]
fn topology_string_shorthands_match_typed_vetoes_and_bridges() {
    check_staged_shorthands("check_topology_shorthands", false);
}

#[test]
fn qgraf_topology_rules_translate_supported_options_and_explain_the_rest() {
    check_staged_shorthands("check_qgraf_topology_rules", false);
}

#[test]
fn inline_topology_keywords_build_presets_and_exclude_topology() {
    check_staged_shorthands("check_inline_topology_keywords", false);
}

#[test]
fn inline_threads_match_run_and_exclude_explicit_run() {
    check_staged_shorthands("check_inline_threads", false);
}

/// `help(Class)` renders the class docstring, so every constructor whose `Parameters` are
/// shared macros documents them on the runtime class, exactly as its `__new__` stub does.
#[test]
fn runtime_class_docstrings_carry_their_constructor_parameters() {
    Python::initialize();
    Python::attach(|py| {
        for doc in &CONSTRUCTOR_DOCS {
            let class = (doc.type_object)(py);
            let name = class.name().unwrap().to_string();
            let runtime: String = class.getattr("__doc__").unwrap().extract().unwrap();
            assert_eq!(runtime, doc.class_doc, "{name}.__doc__");
            let parameters = &doc.new_doc[doc.new_doc.find("Parameters\n----------\n").unwrap()..];
            assert!(
                runtime.ends_with(parameters),
                "{name}.__doc__ lacks its constructor sections"
            );
            assert_eq!(
                runtime.matches("Parameters\n----------\n").count(),
                1,
                "{name}"
            );
        }
    });
}
