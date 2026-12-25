"""Coherent amplitudes close physical ports and reproduce a massive QED result."""

import re
import xml.etree.ElementTree as ET

from symbolica import E, S
from symbolica.community import hepkit as hep
from symbolica.community.tensor import TensorExpression


def external_metrics_snapshot(view):
    # EXTERNAL METRICS FIXTURE in points, not browser measurements.
    request = view.measurement_request()
    return view.measured(
        measurements={
            "id": request["id"],
            "metrics": [
                {"id": label["id"], "width": 24.0, "height": 12.0, "baseline": 9.0}
                for label in request["labels"]
            ],
        }
    )


model = hep.Model.standard_model()
generated = model.process(["e-", "e+"], ["a", "a"]).generate_diagrams(
    loops=hep.diagram.Loops.total(0),
    restrict=hep.diagram.Restrict().only_vertices(["V_98"]),
    topology=hep.diagram.TopologyRules(max_vertices=2),
    name_prefix="D",
)
amplitude = hep.Amplitude(generated.diagrams)
assert len(amplitude.diagrams) == len(amplitude.terms) == 2
assert [leg.index for leg in amplitude.legs] == [0, 1, 2, 3]
assert [leg.particle.name for leg in amplitude.legs] == ["e-", "e+", "a", "a"]
assert [leg.state for leg in amplitude.legs] == ["incoming"] * 2 + ["outgoing"] * 2
assert isinstance(amplitude.expression(), TensorExpression)
assert amplitude.expression().rank == 4
assert amplitude.expression().axes == tuple(
    slot for leg in amplitude.legs for slot in leg.slots
)
for diagram in generated.diagrams:
    assert set(diagram.numerator_expression().structure.axes) == set(
        amplitude.expression().structure.axes
    )
assert [leg.tensor_index for leg in amplitude.legs] == [
    E(f"gammalooprs::hedge({i},1)") for i in range(4)
]
assert "term_0_dummy" not in str(amplitude.expression())
assert amplitude.conjugate().is_conjugated
assert not amplitude.conjugate().conjugate().is_conjugated
assert "conj" not in str(amplitude.conjugate().expression().to_expression())
assert external_metrics_snapshot(amplitude.render()).to_html()

squared = amplitude.squared()
assert squared.expression().rank == 8
assert "index_scope" in str(squared.expression().to_expression())
assert "′" in squared._repr_html_()
# The bra copy scopes its internal indices; scope wrappers and dummy IDs are
# identifiers, not display labels.
expression = squared.expression()
exact = expression.to_expression()
assert "index_scope" in str(exact)
assert not re.search(r"d_\d+|index_scope", expression.to_typst())
html = squared._repr_html_()
math = ET.fromstring(html[html.index("<math") : html.index("</math>") + 7])
assert not re.search(r"d_\d+|index_scope", "".join(math.itertext()))
assert expression.to_expression() == exact
assert squared.spin_summed == []
fermions = squared.sum_spins([0, 1], average_initial=True)
assert fermions.expression().rank == 4
assert fermions.spin_summed == [0, 1]

P = S("gammalooprs::P")
mass, charge = S("UFO::Me", "UFO::ee")
s, t, u = S("amplitude_test::s", "amplitude_test::t", "amplitude_test::u")
kin = hep.Kinematics.mandelstam(
    [P(i) for i in range(4)], [mass**2, mass**2, E("0"), E("0")], [s, t, u]
)
x, y = t - mass**2, u - mass**2
expected = (
    2
    * charge**4
    * (x / y + y / x + 4 * mass**2 * s / (x * y) - 4 * mass**4 * s**2 / (x**2 * y**2))
)
for references in (None, {2: P(3), 3: P(2)}, {2: P(0), 3: P(0)}):
    closed = fermions.sum_spins(references=references).sum_colors()
    expression = closed.expression()
    assert expression.is_scalar
    # The gamma pass reaches its own fixed point. Physical polarization sums
    # then require distributing contracted tensor factors, not scalar algebra.
    scalar = (
        expression.simplify_algebra(gamma=True, epsilon=True)
        .contract(collect_chains=False, collect_traces=False)
        .to_dots()
    )
    result = kin.apply(scalar.to_expression())
    assert (result - expected).replace(s, 2 * mass**2 - t - u).together() == E("0")
    assert closed.sum_spins().expression().to_expression() == expression.to_expression()

for operation in (
    lambda: hep.Amplitude([]),
    lambda: fermions.sum_spins([0], average_initial=True),
    lambda: squared.sum_colors([99]),
    lambda: squared.sum_spins([0], references={3: P(1)}),
):
    try:
        operation()
    except hep.amplitude.AmplitudeError:
        pass
    else:
        raise AssertionError("invalid amplitude operation was accepted")

assert hep.SquaredAmplitude.from_diagram(generated.diagrams[0]).expression().rank == 8
D = S("amplitude_test::D")
dimensional = hep.Amplitude(generated.diagrams, dimension=D)
assert [leg.slots[0].representation.dimension for leg in dimensional.legs] == [
    E("4"),
    E("4"),
    D,
    D,
]
assert dimensional.squared().sum_spins().expression().is_scalar

# Process.amplitude() generates and sums in one call; AmplitudeRequest.amplitude() and
# FeynmanDiagramSet.to_amplitude() give the same amplitude from a request or a set.
criteria = {
    "loops": hep.diagram.Loops.total(0),
    "restrict": hep.diagram.Restrict().only_vertices(["V_98"]),
    "topology": hep.diagram.TopologyRules(max_vertices=2),
}
diphoton = model.process(["e-", "e+"], ["a", "a"])
eager = diphoton.amplitude(**criteria, name_prefix="D")
assert type(eager) is hep.Amplitude
assert [d.id for d in eager.diagrams] == [d.id for d in generated.diagrams]
assert eager.expression() == amplitude.expression()
assert generated.to_amplitude().expression() == amplitude.expression()
request = diphoton.amplitude_request(**criteria)
assert request.amplitude(name_prefix="D").expression() == amplitude.expression()
eager_dimensional = diphoton.amplitude(**criteria, dimension=D, name_prefix="D")
assert eager_dimensional.expression() == dimensional.expression()
assert (
    request.generate()
    .apply_feynman_rules(hep.diagram.NumeratorOptions(name_prefix="D"))
    .to_amplitude(hep.amplitude.AmplitudeOptions(dimension=D))
    .expression()
    == dimensional.expression()
)
assert generated.to_amplitude(dimension=D).expression() == dimensional.expression()

z = S("amplitude_test::z")
scalar_diagram = hep.FeynmanDiagram.from_dot(
    model,
    'digraph { a [num="amplitude_test::z"]; ext [style=invis]; '
    'ext -> a [particle="H"]; a -> ext [particle="H"]; a -> ext [particle="H"]; }',
)
real_amplitude = hep.Amplitude.from_diagram(scalar_diagram, real=[z])
assert real_amplitude.conjugate().expression().to_expression() == z
assert real_amplitude.squared().expression().to_expression() == z**2

print(
    "Amplitude: physical ports, conjugation, interference, state sums and massive diphoton oracle passed"
)
