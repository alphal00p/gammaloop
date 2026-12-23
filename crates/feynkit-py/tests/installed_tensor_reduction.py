"""Keep four-loop gluon tensor projection factored in an installed host."""

from time import perf_counter

from symbolica import E
from symbolica.community.tensor import TensorExpression

from symbolica.community import hepkit as fk
from symbolica.community.graph import Bridges

diagrams = (
    fk.Model.qcd()
    .process(["g"], ["g"])
    .amplitude_request(
        loops=fk.diagram.Loops.total(4),
        restrict=fk.diagram.Restrict().exclude_particles(["u", "c", "s", "t", "b"]),
        topology=fk.diagram.TopologyRules(
            bridges=Bridges.one_pi_in_loops(),
            self_energies=fk.diagram.Veto.all(),
            tadpoles=fk.diagram.Veto.all(),
            snails=fk.diagram.Veto.massless(),
        ),
    )
    .generate(run=fk.diagram.Run(progress="auto"))
    .apply_feynman_rules(
        fk.diagram.NumeratorOptions(name_prefix=fk.diagram.Naming.named("D")),
        run=fk.diagram.Run(progress="auto"),
    )
    .diagrams
)
gluons = [
    diagram
    for diagram in diagrams
    if len(diagram.internal_edges) == 11
    and all(edge.particle_name == "g" for edge in diagram.internal_edges)
]
assert gluons
for diagram in (gluons[0], gluons[len(gluons) // 2], gluons[-1]):
    original = diagram.to_json()
    projected = diagram.numerator_expression() * diagram.projector_expression()
    start = perf_counter()
    reduced = diagram.tensor_reduce(E("D"))
    elapsed = perf_counter() - start
    assert isinstance(reduced, TensorExpression)
    assert reduced.structure == projected.structure
    assert diagram.to_json() == original
    # The regression used to distribute eight six-term vertices before
    # projection. Inspect the retained expression without expanding it.
    assert len(str(reduced.to_expression())) < 200_000
    print(f"{diagram.name}: {elapsed:.3f}s")
