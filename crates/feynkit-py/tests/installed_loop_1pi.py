"""Explicit bridge policies preserve mixed tree/loop diagram sets."""

import inspect
from pathlib import Path

from symbolica.community import hepkit as hep
from symbolica.community.graph import Bridges

model = hep.Model(Path(__file__).parent / "fixtures/scalars_2p_3p.json")
states = [1000, 1000]


def identities(result: hep.diagram.BuiltDiagramSet, loops: int) -> set[str]:
    return {diagram.id for diagram in result if diagram.loop_count == loops}


for merged_restrictions in (True, False):
    restriction = hep.diagram.Restrict().only_vertices(["V_3_SCALAR_000"])
    if merged_restrictions:
        restriction = hep.diagram.Restrict().merge(restriction)

    def generate(
        loops: tuple[int, int] = (0, 1),
        bridges: Bridges = Bridges.one_pi_in_loops(),
        topology: hep.diagram.TopologyRules | None = None,
    ) -> hep.diagram.BuiltDiagramSet:
        if topology is None:
            topology = hep.diagram.TopologyRules(max_vertices=4, bridges=bridges)
        return (
            model.process(states, states)
            .amplitude(
                loops=hep.diagram.Loops.total(loops),
                restrict=restriction,
                topology=topology,
            )
            .generate(run=hep.diagram.Run(threads=1))
            .build(hep.diagram.NumeratorOptions(naming=hep.diagram.Naming.named("D")))
        )

    loop_1pi = generate()
    all_graphs = generate(bridges=Bridges.any())
    strict = generate(bridges=Bridges.at_most(0))
    assert len(identities(loop_1pi, 0)) == 3
    assert identities(loop_1pi, 0) == identities(all_graphs, 0)
    assert not identities(strict, 0)
    assert identities(loop_1pi, 1)
    assert identities(loop_1pi, 1) == identities(strict, 1)
    assert len(identities(all_graphs, 1)) > len(identities(loop_1pi, 1))
    assert identities(generate(loops=(1, 1)), 1) == identities(loop_1pi, 1)
    assert identities(generate(bridges=Bridges.one_pi_in_loops()), 0) == identities(
        loop_1pi, 0
    )
    assert len(generate(loops=(0, 0), bridges=Bridges.at_most(1))) == 3
    minimal = (
        model.process(states, states)
        .amplitude(
            loops=hep.diagram.Loops.total((0, 1)),
            restrict=restriction,
            topology=hep.diagram.TopologyRules(max_vertices=4),
        )
        .generate(run=hep.diagram.Run(threads=1))
        .build()
    )
    assert {d.id for d in minimal} == {d.id for d in all_graphs}

    # The strict preset is exactly TopologyRules(bridges=Bridges.one_pi()).
    one_pi = generate(topology=hep.diagram.TopologyRules.one_pi(max_vertices=4))
    explicit = generate(
        topology=hep.diagram.TopologyRules(
            max_vertices=4, bridges=hep.diagram.Bridges.one_pi()
        )
    )
    assert {d.id for d in one_pi} == {d.id for d in explicit}
    assert {d.id for d in one_pi} == {d.id for d in strict}
    # Strict 1PI removes tree-level exchanges but keeps the 1PI loop diagrams.
    assert not identities(one_pi, 0)
    assert identities(one_pi, 1) == identities(loop_1pi, 1)
    # Bridge-attached tadpoles and external-leg self-energies carry an internal bridge:
    # Bridges.any() keeps them, the 1PI preset removes exactly those diagrams.
    reducible = {
        d.id for d in all_graphs if d.loop_count == 1 and d.bridges().internal_edges
    }
    assert reducible
    assert all(not d.bridges().internal_edges for d in one_pi)
    assert identities(one_pi, 1) == identities(all_graphs, 1) - reducible
    # Strict 1PI already excludes them, so their vetoes cannot remove anything more.
    vetoed = generate(
        topology=hep.diagram.TopologyRules.one_pi(
            max_vertices=4,
            tadpoles=hep.diagram.Veto.all(),
            self_energies=hep.diagram.Veto.all(),
        )
    )
    assert {d.id for d in vetoed} == {d.id for d in one_pi}
    # Snails create no bridge; their veto remains a configurable refinement.
    no_snails = generate(
        topology=hep.diagram.TopologyRules.one_pi(
            max_vertices=4, snails=hep.diagram.Veto.all()
        )
    )
    assert {d.id for d in no_snails} <= {d.id for d in one_pi}

# TopologyRules.one_pi() lives in the diagram submodule and matches the explicit spelling.
assert hep.diagram.Bridges is Bridges
assert not hasattr(hep, "TopologyRules") and not hasattr(hep, "Bridges")
preset = hep.diagram.TopologyRules.one_pi()
assert isinstance(preset, hep.diagram.TopologyRules)
assert repr(preset.bridges) == repr(hep.diagram.Bridges.one_pi())
assert repr(preset) == repr(
    hep.diagram.TopologyRules(bridges=hep.diagram.Bridges.one_pi())
)
# Every non-bridge field keeps its TopologyRules() default.
for field in ("self_loops", "zero_flow_edges", "max_vertices"):
    assert getattr(preset, field) == getattr(hep.diagram.TopologyRules(), field)
for veto in ("self_energies", "tadpoles", "snails"):
    assert not getattr(preset, veto).enabled()
# Keyword overrides apply on top of the strict bridge policy.
overridden = hep.diagram.TopologyRules.one_pi(
    snails=hep.diagram.Veto.massless(), self_loops=False, max_vertices=4
)
assert repr(overridden.bridges) == repr(hep.diagram.Bridges.one_pi())
assert repr(overridden.snails) == repr(hep.diagram.Veto.massless())
assert overridden.snails.enabled()
assert not overridden.self_loops and overridden.max_vertices == 4
assert repr(overridden) == repr(
    hep.diagram.TopologyRules(
        bridges=hep.diagram.Bridges.one_pi(),
        snails=hep.diagram.Veto.massless(),
        self_loops=False,
        max_vertices=4,
    )
)
# The preset fixes the bridge policy; it is not a keyword.
assert "bridges" not in inspect.signature(hep.diagram.TopologyRules.one_pi).parameters
try:
    hep.diagram.TopologyRules.one_pi(bridges=Bridges.any())
except TypeError:
    pass
else:
    raise AssertionError("TopologyRules.one_pi() accepted a bridge override")
# phi^4 2 -> 2 at one loop: only the s-, t- and u-channel bubbles are 1PI.
phi4 = hep.Model.phi4().process(["phi", "phi"], ["phi", "phi"])
bubbles = phi4.amplitude(loops=1, topology=hep.diagram.TopologyRules.one_pi()).build()
assert len(bubbles) == 3
assert all(not d.bridges().internal_edges for d in bubbles)
assert len(phi4.amplitude(loops=1).build()) > len(bubbles)
assert len(
    phi4.amplitude(
        loops=1,
        topology=hep.diagram.TopologyRules.one_pi(snails=hep.diagram.Veto.massless()),
    ).build()
) <= len(bubbles)

for method in (hep.Process.amplitude, hep.Process.cross_section):
    assert (
        inspect.signature(method).parameters["loops"].default is inspect.Parameter.empty
    )
    assert "maximum_bridges" not in inspect.signature(method).parameters

standard_model = hep.Model.standard_model()
diphoton = (
    standard_model.process(["e-", "e+"], ["a", "a"])
    .amplitude(loops=hep.diagram.Loops.total(0))
    .generate()
    .build()
)
assert len(diphoton) == 2
assert all(diagram.loop_count == 0 for diagram in diphoton)
print(
    "Bridge policies: immutable restrictions, mixed loop ranges, explicit limits, "
    "the TopologyRules.one_pi() preset and minimal defaults passed"
)
