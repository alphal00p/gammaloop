"""Check interactive native SVG output for diagrams and physics subgraph views."""

import json
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

from IPython.core.formatters import DisplayFormatter
from marimo._output.formatting import try_format
from symbolica.community import graph as rendering
from symbolica.community import hepkit as fk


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


model = fk.Model(Path(__file__).parent / "fixtures/scalars_2p_3p.json")
diagram = next(
    candidate
    for candidate in model.process(["scalar_0"], ["scalar_0", "scalar_0"])
    .amplitude(
        loops=fk.diagram.Loops.total(1),
        restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
        topology=fk.diagram.TopologyRules(
            max_vertices=3,
            self_loops=True,
            bridges=fk.diagram.Bridges.one_pi_in_loops(),
            self_energies=fk.diagram.Veto.all(),
            tadpoles=fk.diagram.Veto.all(),
            snails=fk.diagram.Veto.massless(),
        ),
    )
    .generate()
    .build(fk.diagram.NumeratorOptions(naming=fk.diagram.Naming.named("D")))
    .diagrams
    if len(
        {
            edge.source if edge.source is not None else edge.target
            for edge in candidate.external_edges
        }
    )
    > 1
)
region = diagram.filter(edge=lambda edge: not edge.is_external)

for value in (model.process(["scalar_0"], ["scalar_0"]), diagram, region):
    view = value.render(
        config=rendering.RenderSettings(drawing=rendering.DrawOptions(node_radius=5))
    )
    assert isinstance(view, rendering.DiagramView)
    assert callable(value._mime_) and callable(value._repr_mimebundle_)
    widget_bundle, _ = DisplayFormatter().format(view)
    assert "application/vnd.jupyter.widget-view+json" in widget_bundle
    assert "image/svg+xml" not in widget_bundle
    drawing = external_metrics_snapshot(view)
    bundle, _ = DisplayFormatter().format(drawing)
    assert bundle["text/html"] == drawing.to_html()
    assert bundle["image/svg+xml"] == drawing.to_svg()
    formatted = try_format(drawing)
    assert formatted.mimetype == "text/html"
    assert formatted.data == drawing.to_html()
    assert formatted.exception is None

snapshot = diagram.to_json()
namespace = "{http://www.w3.org/2000/svg}"
xlink = "{http://www.w3.org/1999/xlink}"
edges = {edge.id: edge for edge in diagram.edges}
expected = (
    {("node", vertex.id) for vertex in diagram.vertices}
    | {("edge", edge_id) for edge_id in edges}
    | {("halfedge", half.index) for half in diagram.to_graph().half_edges()}
)
canonical = ET.fromstring(
    external_metrics_snapshot(diagram.to_graph().render()).to_svg()
)
shared_script = canonical.find(namespace + "script").text

for value in (diagram, region):
    svg = external_metrics_snapshot(value.render()).to_svg()
    root = ET.fromstring(svg)
    assert root.get("data-linnet-interactive") == "true"
    assert "feynkit-diagram-svg" in root.get("class", "")
    assert 'data-theme="dark"' in svg
    targets = root.findall(".//*[@data-linnet-kind]")
    identities = {
        (target.attrib["data-linnet-kind"], int(target.attrib["data-linnet-id"]))
        for target in targets
    }
    assert identities == expected
    assert Counter(
        (target.attrib["data-linnet-kind"], int(target.attrib["data-linnet-id"]))
        for target in targets
        if target.get("tabindex") == "0"
    ) == Counter(dict.fromkeys(expected, 1))
    for target in targets:
        assert target.get("href") is None
        assert target.get(xlink + "href") is None
        assert target.get("role") == "button"
        assert target.get("aria-pressed") == "false"
        if target.get("data-linnet-kind") == "edge":
            edge = edges[int(target.attrib["data-linnet-id"])]
            detail = json.loads(target.attrib["data-linnet-detail"])
            assert detail["particle"] == edge.particle_name
            assert detail["pdg"] == edge.particle_pdg
            assert (detail["source"], detail["sink"]) == (edge.source, edge.target)
            if edge.is_external:
                assert detail["external-state"] == edge.external_state
    scripts = root.findall(namespace + "script")
    assert len(scripts) == 1 and scripts[0].text == shared_script
    output = try_format(value)
    assert output.exception is None, output.traceback
    assert output.mimetype == "text/html"
    assert "marimo-ui-element" in output.data
    assert callable(value._mime_) and callable(value._repr_mimebundle_)
    assert diagram.to_json() == snapshot
    if value is region:
        assert any(
            element.get("stroke", "").lower() == "#77777773"
            and element.get("stroke-dasharray")
            for element in root.iter()
        ), "inspection must retain the muted, dotted subgraph context"

print("installed FeynmanDiagram and Subgraph SVG interaction checks passed")

# Opening initial-state connections changes only the drawing. Both displayed
# stubs must still inspect and select the same edge in the canonical diagram.

cross_section = (
    model.process(["scalar_0"], ["scalar_0", "scalar_0"])
    .cross_section(
        loops=fk.diagram.Loops.forward(1),
        restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
        topology=fk.diagram.TopologyRules(
            max_vertices=2,
            self_loops=True,
            bridges=fk.diagram.Bridges.one_pi_in_loops(),
            self_energies=fk.diagram.Veto.all(),
            tadpoles=fk.diagram.Veto.all(),
            snails=fk.diagram.Veto.massless(),
        ),
        cuts=fk.diagram.Cuts(
            blobs=fk.diagram.Range.exact(1), spectators=fk.diagram.Range.exact(0)
        ),
    )
    .generate()
    .build(fk.diagram.NumeratorOptions(naming=fk.diagram.Naming.named("D")))
    .diagrams[0]
)
snapshot = cross_section.to_json()
graph = cross_section.to_graph()
edges = {edge.id: edge for edge in cross_section.edges}
expected = (
    {("node", vertex.id) for vertex in cross_section.vertices}
    | {("edge", edge_id) for edge_id in edges}
    | {("halfedge", half.index) for half in graph.half_edges()}
)
for style in (
    fk.diagram.DiagramStyle(show_momentum=True),
    fk.diagram.DiagramStyle(split_initial_state=True, show_momentum=True),
    fk.diagram.DiagramStyle(split_initial_state=False, show_momentum=True),
):
    split = style.split_initial_state is not False
    for value in (
        cross_section,
        cross_section.filter(edge=lambda edge: edge.is_external),
    ):
        root = ET.fromstring(
            external_metrics_snapshot(value.render(style=style)).to_svg()
        )
        targets = root.findall(".//*[@data-linnet-kind]")
        assert {
            (target.attrib["data-linnet-kind"], int(target.attrib["data-linnet-id"]))
            for target in targets
        } == expected
        assert Counter(
            (target.attrib["data-linnet-kind"], int(target.attrib["data-linnet-id"]))
            for target in targets
            if target.get("tabindex") == "0"
        ) == Counter(dict.fromkeys(expected, 1))
        fragments = {edge: set() for edge in edges}
        for target in targets:
            kind = target.attrib["data-linnet-kind"]
            identity = int(target.attrib["data-linnet-id"])
            detail = json.loads(target.attrib["data-linnet-detail"])
            if kind == "node":
                assert set(detail["edges"]) == {
                    edge.id
                    for edge in edges.values()
                    if identity in (edge.source, edge.target)
                }
            else:
                edge = edges[detail["edge"]]
                assert (detail["source"], detail["sink"]) == (edge.source, edge.target)
                assert detail["particle"] == edge.particle_name
                assert "momentum" in detail
                if kind == "edge":
                    assert identity == edge.id
                    fragments[identity].add(detail["name"])
                else:
                    native = graph.edges()[edge.id]
                    owner, partner = (
                        (native.source, native.sink)
                        if detail["flow"] == "source"
                        else (native.sink, native.source)
                    )
                    assert identity == owner.index
                    assert detail["pair"] == partner.index
        assert {edge: len(names) for edge, names in fragments.items()} == {
            edge.id: 2 if split and edge.is_external else 1 for edge in edges.values()
        }
        assert cross_section.to_json() == snapshot

print("split and sewn cross-section SVG identity and highlighting checks passed")
