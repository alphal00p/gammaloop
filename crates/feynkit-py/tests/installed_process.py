"""Neutral external states create explicit staged physics requests."""

import inspect
import subprocess
import sys
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

from symbolica import E, S
from symbolica.community import hepkit as hep
from symbolica.community.graph import Bridges

model = hep.Model.standard_model()
process = model.process(["e-", "e+"], ["a", "a"])
assert process.model.name == model.name
assert not hasattr(process, "loop_count")
assert "Process(" in repr(process)
for old in (
    "Generator",
    "GenerationType",
    "GenerationSettings",
    "GenerationOptions",
    "GenerationResult",
):
    assert not hasattr(hep, old)
for old in (
    "generate_amplitude",
    "generate_cross_section",
    "with_filters",
):
    assert not hasattr(hep.Process, old)
assert not hasattr(hep.Model, "generate_diagrams")
assert not hasattr(process, "generation_type")
for current in (
    "generate_diagrams",
    "amplitude",
    "cross_section",
    "amplitude_request",
    "cross_section_request",
):
    assert callable(getattr(process, current)), current

request = process.amplitude_request(loops=hep.diagram.Loops.total(0))
named = hep.diagram.NumeratorOptions(name_prefix=hep.diagram.Naming.named("D"))
compact = request.generate()
assert len(compact) == request.count().diagrams == 2
result = compact.apply_feynman_rules(named)
assert len(result) == 2
amplitude = result.to_amplitude()
assert isinstance(amplitude, hep.Amplitude)
assert {d.id for d in amplitude.diagrams} == {d.id for d in result}
assert amplitude.expression() == hep.Amplitude(result.diagrams).expression()
assert amplitude.expression().rank == 4
assert isinstance(amplitude.conjugate(), hep.Amplitude)
assert isinstance(amplitude.squared(), hep.SquaredAmplitude)

dimensional = result.to_amplitude(
    hep.amplitude.AmplitudeOptions(dimension=S("D"), real=[S("real_coupling")])
)
assert (
    dimensional.expression()
    == hep.Amplitude(
        result.diagrams, dimension=S("D"), real=[S("real_coupling")]
    ).expression()
)

# Make the former cross-section cut and cyclic restrictions explicit.
xs_topology = hep.diagram.TopologyRules(
    max_vertices=4,
    self_energies=hep.diagram.Veto.all(),
    tadpoles=hep.diagram.Veto.all(),
    snails=hep.diagram.Veto.massless(),
)
xs_cuts = hep.diagram.Cuts(
    blobs=hep.diagram.Range.exact(1), spectators=hep.diagram.Range.exact(0)
)
xs_request = process.cross_section_request(
    loops=hep.diagram.Loops.forward(1), topology=xs_topology, cuts=xs_cuts
)
cross_section = xs_request.generate().apply_feynman_rules(named)
assert isinstance(cross_section, hep.diagram.FeynmanDiagramSet)
assert cross_section.report.completed and len(cross_section) > 0
assert all(diagram.loop_count == 1 and diagram.cuts for diagram in cross_section)
assert not hasattr(process, "loop_count")
assert not hasattr(process, "symmetrizes_final")
assert {d.id for d in request.generate().apply_feynman_rules(named)} == {
    d.id for d in result
}

for method in (process.amplitude_request, process.cross_section_request):
    signature = inspect.signature(method)
    assert signature.parameters["loops"].default is inspect.Parameter.empty
    assert (
        not {
            "particle_veto",
            "vertex_allow",
            "vertex_veto",
            "maximum_bridges",
            "progress",
            "filter_zero_color",
        }
        & signature.parameters.keys()
    )
    assert signature.parameters["topology"].default is None
    try:
        method()
    except TypeError:
        pass
    else:
        raise AssertionError("physics request accepted implicit loops")
assert inspect.signature(hep.diagram.Run).parameters["progress"].default == "auto"
assert repr(hep.diagram.TopologyRules().bridges) == repr(Bridges.any())
assert (
    hep.diagram.Cuts().blobs.maximum is None
    and hep.diagram.Cuts().spectators.maximum is None
)
assert (
    inspect.signature(hep.diagram.NumeratorOptions)
    .parameters["filter_zero_color"]
    .default
    is False
)
try:
    hep.diagram.Grouping("zeroes")
except ValueError:
    pass
else:
    raise AssertionError("zero filtering is still exposed as a grouping mode")

# Color filtering is independently opt-in at the explicit construction boundary.
for discovery, expected in (
    (request, result.diagrams),
    (request, amplitude.diagrams),
    (xs_request, cross_section.diagrams),
):
    updates = []
    filtered = discovery.generate().apply_feynman_rules(
        hep.diagram.NumeratorOptions(
            name_prefix=hep.diagram.Naming.named("D"), filter_zero_color=True
        ),
        run=hep.diagram.Run(progress=updates.append),
    )
    assert [d.to_json() for d in filtered] == [d.to_json() for d in expected]
    assert any(p.stage == hep.diagram.Stage.ZeroColor for p in updates)
    assert all(p.zero_numerator_count == 0 for p in updates)
    assert updates[-1].stage == hep.diagram.Stage.Done

updates = []
unfiltered_zeroes = compact.apply_feynman_rules(
    hep.diagram.NumeratorOptions(
        prefactor=E("0"), name_prefix=hep.diagram.Naming.named("D")
    )
)
assert len(unfiltered_zeroes) == len(result)
filtered_zeroes = compact.apply_feynman_rules(
    hep.diagram.NumeratorOptions(
        prefactor=E("0"),
        name_prefix=hep.diagram.Naming.named("D"),
        filter_zero_color=True,
    ),
    run=hep.diagram.Run(progress=updates.append),
)
assert len(filtered_zeroes) == 0
assert filtered_zeroes.report.zero_numerator_count == len(unfiltered_zeroes)
assert updates[-1].zero_numerator_count == filtered_zeroes.report.zero_numerator_count
filter_updates = [p for p in updates if p.stage == hep.diagram.Stage.ZeroColor]
assert filter_updates and filter_updates[-1].completed == len(unfiltered_zeroes)
assert filter_updates[-1].zero_numerator_count == len(unfiltered_zeroes)
assert all(
    before.zero_numerator_count <= after.zero_numerator_count
    for before, after in zip(filter_updates, filter_updates[1:])
)

# Notebook progress shows the live zero count and closes every indicator it opens:
# known-total stages swap the spinner for a progress bar.
context = MagicMock()
indicator = context.__enter__.return_value
marimo = SimpleNamespace(
    running_in_notebook=lambda: True,
    status=SimpleNamespace(
        spinner=MagicMock(return_value=context),
        progress_bar=MagicMock(return_value=context),
    ),
    output=SimpleNamespace(_output=SimpleNamespace(flush=MagicMock())),
)
with patch.dict(sys.modules, {"marimo": marimo}):
    compact.apply_feynman_rules(
        hep.diagram.NumeratorOptions(prefactor=E("0"), filter_zero_color=True),
        run=hep.diagram.Run(progress="auto"),
    )
filter_subtitles = [
    call.args[-1]
    for call in indicator.update.call_args_list
    if call.args[-2] == "Filtering zero-color diagrams"
]
assert filter_subtitles
assert f"{len(unfiltered_zeroes)} zero graphs filtered" in filter_subtitles[-1]
assert context.__enter__.call_count == context.__exit__.call_count >= 1
context.__exit__.assert_called_with(None, None, None)

cancel = hep.diagram.CancellationToken()
cancel.cancel()
incomplete = request.generate(run=hep.diagram.Run(cancellation=cancel))
assert not incomplete.report.completed
try:
    incomplete.apply_feynman_rules().to_amplitude()
except hep.diagram.GenerationError as error:
    assert "cancelled" in str(error)
else:
    raise AssertionError("cancelled generation produced an amplitude")
try:
    process.generate_diagrams(
        loops=hep.diagram.Loops.total(0),
        topology=hep.diagram.TopologyRules(bridges=Bridges.at_most(0)),
    ).to_amplitude()
except hep.amplitude.AmplitudeError as error:
    assert "empty" in str(error).lower() or "one diagram" in str(error).lower()
else:
    raise AssertionError("empty generation produced an amplitude")

scalar_model = hep.Model(Path(__file__).parent / "fixtures/scalars_2p_3p.json")
scalar = scalar_model.process([1000], [1000, 1000])
inclusive = scalar.with_final_state_alternatives([[1000], [1000, 1000]])
assert scalar.outgoing_alternatives != inclusive.outgoing_alternatives
for method in (inclusive.amplitude_request, inclusive.amplitude):
    try:
        method(loops=hep.diagram.Loops.total(0))
    except hep.diagram.GenerationError:
        pass
    else:
        raise AssertionError("an amplitude accepted multiple external states")
updates: list[hep.diagram.GenerationProgress] = []
scalar_request = scalar.amplitude_request(
    loops=hep.diagram.Loops.total(0),
    restrict=hep.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
)
generate = partial(
    scalar_request.generate, run=hep.diagram.Run(threads=1, progress=updates.append)
)
assert isinstance(generate().apply_feynman_rules().to_amplitude(), hep.Amplitude)
assert updates[-1].stage == hep.diagram.Stage.Done
print(
    "Process: staged diagrams, amplitudes, physical cuts, dimensions, cancellation, defaults and callbacks passed"
)

# Restrictions are immutable request criteria, reused across discovery operations.
qed_vertex = model.vertex_rule("V_98")
restricted_process = model.process([model.particle("e-"), "e+"], ["a", "a"])
restriction = hep.diagram.Restrict().only_vertices([qed_vertex])
original_restriction = repr(restriction)
restricted = restricted_process.amplitude_request(
    loops=hep.diagram.Loops.total(0), restrict=restriction
)
assert {d.id for d in restricted.generate().apply_feynman_rules(named)} == {
    d.id for d in result
}
assert {
    d.id
    for d in restricted.generate().apply_feynman_rules(named).to_amplitude().diagrams
} == {d.id for d in result}
assert {
    d.id
    for d in restricted_process.cross_section(
        loops=hep.diagram.Loops.forward(1),
        restrict=restriction,
        topology=xs_topology,
        cuts=xs_cuts,
        name_prefix=hep.diagram.Naming.named("D"),
    )
} == {d.id for d in cross_section}
vetoed = restriction.exclude_particles(["e-"]).exclude_vertices([qed_vertex])
assert repr(restriction) == original_restriction
for blocked in (
    restricted_process.amplitude_request(
        loops=hep.diagram.Loops.total(1), restrict=vetoed
    ),
    restricted_process.cross_section_request(
        loops=hep.diagram.Loops.forward(1), restrict=vetoed, cuts=xs_cuts
    ),
):
    assert len(blocked.generate()) == 0
try:
    restricted_process.generate_diagrams(
        loops=hep.diagram.Loops.total(0), restrict=vetoed
    ).to_amplitude()
except hep.amplitude.AmplitudeError:
    pass
else:
    raise AssertionError("amplitude construction bypassed request restrictions")
assert (
    len(
        process.amplitude_request(
            loops=hep.diagram.Loops.total(0), restrict=hep.diagram.Restrict()
        ).generate()
    )
    == 2
)
assert (
    len(
        process.amplitude_request(
            loops=hep.diagram.Loops.total(0),
            restrict=hep.diagram.Restrict().only_vertices([]),
        ).generate()
    )
    == 0
)
assert {
    d.id
    for d in process.generate_diagrams(
        loops=hep.diagram.Loops.total(0),
        restrict=hep.diagram.Restrict().merge(restriction),
    )
} == {d.id for d in result}
for name in ("restrict", "topology", "loops"):
    try:
        setattr(restricted, name, None)
    except AttributeError:
        pass
    else:
        raise AssertionError("request criteria are mutable")

# Bad references fail before any generation work begins.
for make in (
    lambda: model.process(["missing_particle"], []),
    lambda: process.amplitude_request(
        loops=hep.diagram.Loops.total(0),
        restrict=hep.diagram.Restrict().exclude_particles(["missing_particle"]),
    ),
    lambda: process.amplitude_request(
        loops=hep.diagram.Loops.total(0),
        restrict=hep.diagram.Restrict().only_vertices(["missing_vertex"]),
    ),
    lambda: process.amplitude_request(
        loops=hep.diagram.Loops.total(0),
        restrict=hep.diagram.Restrict().exclude_vertices(["missing_vertex"]),
    ),
    lambda: process.with_final_state_alternatives([["missing_particle"]]),
):
    try:
        make()
    except hep.diagram.GenerationError:
        pass
    else:
        raise AssertionError("request accepted an unknown model member")
try:
    hep.Process(model, [], [])
except TypeError:
    pass
else:
    raise AssertionError("Process must be constructed from Model.process")
print(
    "Model.process: validation, immutable restrictions, unrestricted defaults and shared criteria passed"
)

# Inline restriction keywords and threads= match the reusable objects.
inline_vertices = restricted_process.amplitude_request(
    loops=0, only_vertices=[qed_vertex]
)
assert repr(inline_vertices.restrict()) == repr(restriction)
assert repr(inline_vertices.restrict()) == repr(
    hep.diagram.Restrict(only_vertices=[qed_vertex])
)
assert {
    d.id
    for d in inline_vertices.generate_diagrams(
        name_prefix=hep.diagram.Naming.named("D"), threads=1
    )
} == {d.id for d in result}
inline_excluded = process.amplitude_request(loops=0, exclude_particles=["mu-"])
assert repr(inline_excluded.restrict()) == repr(
    hep.diagram.Restrict(exclude_particles=["mu-"])
)
assert repr(inline_excluded.restrict()) == repr(
    hep.diagram.Restrict().exclude_particles(["mu-"])
)
assert inline_excluded.count(threads=1).diagrams == 2
assert (
    len(
        process.amplitude_request(loops=0, exclude_particles=["e-"]).generate(threads=1)
    )
    == 0
)
inline_only = process.amplitude_request(loops=0, only_particles=["e-", "a"])
assert repr(inline_only.restrict()) == repr(
    hep.diagram.Restrict(only_particles=["e-", "a"])
)
assert len(inline_only.generate(threads=1)) == 2
assert (
    len(process.amplitude_request(loops=0, only_particles=["mu-"]).generate(threads=1))
    == 0
)
threaded = request.generate_diagrams(name_prefix="D", threads=1)
assert [d.id for d in threaded] == [
    d.id
    for d in request.generate_diagrams(name_prefix="D", run=hep.diagram.Run(threads=1))
]


def expect_type_error(fragments, call, **keywords):
    try:
        call(**keywords)
    except TypeError as error:
        assert all(fragment in str(error) for fragment in fragments), error
    else:
        raise AssertionError(f"expected TypeError containing {fragments}")


for method in (
    process.amplitude_request,
    process.cross_section_request,
    process.generate_diagrams,
    process.amplitude,
    process.cross_section,
):
    for keywords in (
        {"restrict": restriction, "exclude_particles": ["mu-"]},
        {"restrict": restriction, "only_vertices": [qed_vertex]},
    ):
        expect_type_error(["restrict=", "not both"], method, loops=1, **keywords)
    expect_type_error(
        ["topology=", "not both"],
        method,
        loops=1,
        topology=xs_topology,
        max_vertices=4,
    )
for operation in (
    request.generate,
    request.count,
    request.generate_diagrams,
    request.amplitude,
    partial(process.generate_diagrams, loops=0),
):
    expect_type_error(
        ["run=", "threads=", "not both"],
        operation,
        run=hep.diagram.Run(threads=1),
        threads=1,
    )
print("Process: inline restriction keywords, threads= and their exclusions passed")

# Sector models filter the Standard Model; methods are named after what they return.
down = hep.Model.qcd(quarks=["d"], massless=["d"])
assert sorted(p.name for p in down.particles) == ["d", "d~", "g", "ghG", "ghG~"]
assert down.particle("d").is_massless and down.particle("d~").is_massless
leptons = hep.Model.qed(fermions=["e-", "mu-"], massless=True)
assert sorted(p.name for p in leptons.particles) == ["a", "e+", "e-", "mu+", "mu-"]
assert all(leptons.particle(name).is_massless for name in ("e-", "e+", "mu-", "mu+"))

annihilation = down.process(["d", "d~"], ["g", "g"])
eager = annihilation.generate_diagrams(loops=0, name_prefix="D", threads=1)
assert type(eager) is hep.diagram.FeynmanDiagramSet
assert len(eager) > 0 and all(d.name.startswith("D") for d in eager)
assert type(iter(eager)) is hep.diagram.FeynmanDiagramIterator
bare = annihilation.generate_diagrams(loops=0, numerators=False, threads=1)
assert type(bare) is hep.diagram.DiagramSet and len(bare) == len(eager)
staged = bare.apply_feynman_rules(name_prefix="D", threads=1)
assert type(staged) is hep.diagram.FeynmanDiagramSet
assert [d.id for d in staged] == [d.id for d in eager]
routed = bare.route(name_prefix="D", threads=1)
assert type(routed) is hep.diagram.RoutedSet
assert [d.id for d in routed.apply_feynman_rules(threads=1)] == [d.id for d in eager]
summed = annihilation.amplitude(loops=0, name_prefix="D", threads=1)
assert type(summed) is hep.Amplitude
assert {d.id for d in summed.diagrams} == {d.id for d in eager}
assert summed.expression() == eager.to_amplitude().expression()

fluent = annihilation.amplitude_request(loops=0)
assert type(fluent) is hep.diagram.AmplitudeRequest
assert repr(fluent).startswith("AmplitudeRequest(")
assert "Amplitude request" in fluent._repr_html_()
assert [d.id for d in fluent.generate_diagrams(name_prefix="D", threads=1)] == [
    d.id for d in eager
]
assert [d.id for d in fluent.generate(numerators=True, name_prefix="D")] == [
    d.id for d in eager
]
assert type(fluent.generate(threads=1)) is hep.diagram.DiagramSet
assert {d.id for d in fluent.amplitude(name_prefix="D", threads=1).diagrams} == {
    d.id for d in eager
}

# Refinements return new requests and leave the original unchanged; called with no
# argument, the criteria accessors return the current value.
qgraf_loop = leptons.process(["e-"], ["e-"]).amplitude_request(loops=1)
refined = qgraf_loop.qgraf(["onepi", "notadpole", "nosnail"])
assert type(refined) is hep.diagram.AmplitudeRequest and refined is not qgraf_loop
assert repr(refined.topology()) != repr(qgraf_loop.topology())
assert repr(refined.topology()) == repr(
    hep.diagram.TopologyRules.qgraf(["onepi", "notadpole", "nosnail"])
)
inline_qgraf = qgraf_loop.process.amplitude_request(
    loops=1, qgraf=["onepi", "notadpole", "nosnail"]
)
assert repr(inline_qgraf.topology()) == repr(refined.topology())
assert refined.count(threads=1).diagrams == inline_qgraf.count(threads=1).diagrams
retopologized = qgraf_loop.topology(refined.topology())
assert repr(retopologized.topology()) == repr(refined.topology())
reordered = fluent.orders({"QCD": 2})
assert type(reordered) is hep.diagram.AmplitudeRequest
assert repr(reordered.orders()) != repr(fluent.orders())
restricted_fluent = fluent.restrict(hep.diagram.Restrict().exclude_particles(["d"]))
assert type(restricted_fluent) is hep.diagram.AmplitudeRequest
assert len(restricted_fluent.generate(threads=1)) == 0
assert isinstance(fluent.symmetrize(), hep.diagram.Symmetrize)

one_cut = hep.diagram.Cuts(blobs=1, spectators=0)
forward = leptons.process(["e-", "e+"], ["mu-", "mu+"]).cross_section_request(
    loops=1, cuts=one_cut
)
assert type(forward) is hep.diagram.CrossSectionRequest
assert repr(forward).startswith("CrossSectionRequest(")
assert "Cross-section request" in forward._repr_html_()
assert isinstance(forward.cuts(), hep.diagram.Cuts)
assert type(forward.cuts(one_cut)) is hep.diagram.CrossSectionRequest
assert type(forward.snails()) is hep.diagram.CrossSectionRequest
graphs = forward.generate_diagrams(name_prefix="D", threads=1)
assert type(graphs) is hep.diagram.FeynmanDiagramSet and len(graphs) > 0
assert all(d.cuts for d in graphs)
compact_graphs = forward.generate(threads=1)
assert type(compact_graphs) is hep.diagram.DiagramSet
assert len(compact_graphs.apply_feynman_rules(threads=1)) == len(graphs)
eager_graphs = forward.process.cross_section(
    loops=1, cuts=one_cut, name_prefix="D", threads=1
)
assert type(eager_graphs) is hep.diagram.FeynmanDiagramSet
assert [d.id for d in eager_graphs] == [d.id for d in graphs]
eager_compact = forward.process.cross_section(
    loops=1, cuts=one_cut, numerators=False, threads=1
)
assert type(eager_compact) is hep.diagram.DiagramSet
assert len(eager_compact) == len(compact_graphs)
for removed in ("Request", "BuiltDiagramSet", "BuiltDiagramIterator"):
    assert not hasattr(hep.diagram, removed), removed
for removed in ("into_amplitude", "build"):
    assert not hasattr(hep.diagram.FeynmanDiagramSet, removed), removed
assert not hasattr(hep.diagram.DiagramSet, "build")
assert not hasattr(hep.diagram.RoutedSet, "numerators")
assert not hasattr(hep.diagram.AmplitudeRequest, "build")
print("Process: sector models, eager methods and fluent requests passed")

# Run the shared native/installed contract in its own model session.
subprocess.run(
    [sys.executable, str(Path(__file__).with_name("request_decorator_contract.py"))],
    check=True,
)
