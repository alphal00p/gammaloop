"""Model records expose their content in text, notebook HTML and process blobs."""

import html
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from IPython.lib.pretty import pretty
from symbolica.community import graph as render
from symbolica.community import hepkit as hep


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
vertex = model.vertex_rule("V_98")
text = repr(vertex)
for value in (*vertex.particles, *vertex.lorentz_structures):
    assert value in text
for row in vertex.couplings:
    for coupling in row:
        if coupling is not None:
            assert coupling in text
rich = vertex._repr_html_()
assert all(
    label in rich
    for label in ("Color structures", "Lorentz structures", "Coupling terms", "Orders")
)
assert pretty(vertex) == repr(vertex)

for members in (
    model.particles,
    model.vertex_rules,
    model.parameters,
    model.couplings,
    model.lorentz_structures,
    model.propagators,
    model.functions,
    model.form_factors,
):
    for member in members:
        rendered = member._repr_html_()
        assert html.escape(member.name) in rendered
        assert "<table" in rendered
        assert member.name in repr(member)
        assert "\x1b" not in repr(member)
        assert pretty(member) == repr(member)

assert "charge=" in repr(model.particle("e-"))
assert "mass=" in repr(model.particle("e-"))
z_boson = model.particle("Z")._repr_html_()
assert "<mi>Γ</mi>" in z_boson and ">WZ<" not in z_boson
assert "ZERO" not in model.particle("a")._repr_html_()
assert "expression=" in repr(model.couplings[0])
assert "structure=" in repr(model.lorentz_structures[0])
assert "numerator=" in repr(model.propagators[0])

process = model.process(["e-", "e+"], ["a", "a"])
request = process.amplitude_request(
    loops=hep.diagram.Loops.total(0),
    restrict=hep.diagram.Restrict().only_vertices([vertex]),
)
process_view = process.render()
process_snapshot = external_metrics_snapshot(process_view)
svg = process_snapshot.to_svg()
root = ET.fromstring(svg)
assert root.tag == "{http://www.w3.org/2000/svg}svg"
assert list(root.iter("{http://www.w3.org/2000/svg}path"))
assert root.find('.//*[@class="linnet-math-label"]') is not None
assert ".linnet-math-label{color:var(--feynkit-ink)}" in svg
assert "prefers-color-scheme:dark" in svg
# Notebook HTML pairs the schematic with a MathML reaction and record table;
# the SVG export stays a standalone drawing.
card = process_snapshot.to_html()
for needle in (
    '<section class="feynkit-process" data-channels="single">',
    '<math display="inline">',
    ">Model</th>",
    "<code>11, -11 → 22, 22</code>",
    ">2 → 2</td>",
):
    assert needle in card, needle
assert card.index("<math") > card.index("<svg")
assert "feynkit-process" not in svg and "<math" not in svg.split("<defs", 1)[0][:200]
# Restrictions belong to the staged AmplitudeRequest; the Process schematic owns the
# external states.
assert repr(request).startswith("AmplitudeRequest(")
allowed = json.loads(repr(request)[len("AmplitudeRequest(") : -1])["restrictions"][
    "vertex_allow"
]
assert len(allowed) == len(allowed[0]) == 1
assert allowed[0][0]["kind"] == "id" and allowed[0][0]["value"]["model"]
assert ET.fromstring(process_snapshot.to_svg()).tag == root.tag
assert (
    ET.fromstring(
        external_metrics_snapshot(
            process.render(config=render.RenderSettings())
        ).to_svg()
    ).tag
    == root.tag
)


def carrier_paths(svg_root):
    return [
        path
        for path in svg_root.iter("{http://www.w3.org/2000/svg}path")
        if path.get("fill") == "none"
        and path.get("stroke-linecap") == "round"
        and not path.get("d", "").rstrip().lower().endswith("z")
    ]


def carrier_points(path):
    numbers = [float(n) for n in re.findall(r"-?\d+(?:\.\d+)?", path.attrib["d"])]
    return list(zip(numbers[::2], numbers[1::2]))


def visible_leg_chains(svg_root):
    """Group consecutive carrier path segments (e.g. split Bezier legs) into distinct legs."""
    chains = []
    for path in carrier_paths(svg_root):
        pts = carrier_points(path)
        if not pts:
            continue
        start, end = pts[0], pts[-1]
        if max(abs(x - start[0]) + abs(y - start[1]) for x, y in pts) <= 1e-6:
            continue
        merged = False
        for chain in chains:
            if (
                abs(chain[-1][0] - start[0]) < 1e-2
                and abs(chain[-1][1] - start[1]) < 1e-2
            ):
                chain.extend(pts[1:])
                merged = True
                break
            if abs(chain[0][0] - end[0]) < 1e-2 and abs(chain[0][1] - end[1]) < 1e-2:
                chain[:0] = pts[:-1]
                merged = True
                break
        if not merged:
            chains.append(list(pts))
    return chains


def carrier_x(path):
    # Carriers are absolute paths; older renderers translated them instead.
    if "transform" in path.attrib:
        return float(re.search(r"translate\(([-\d.]+)", path.attrib["transform"])[1])
    pts = carrier_points(path)
    return sum(x for x, _ in pts) / len(pts)


# A compact process blob must leave four visible legs, with incoming legs left of
# outgoing ones, without inheriting the much wider amplitude centroid target.
width, height = map(float, root.attrib["viewBox"].split()[2:])
assert width / height < 1.5
carriers = carrier_paths(root)
assert len(carriers) == 4
edge_x = [carrier_x(p) for p in carriers]
assert max(edge_x[:2]) < min(edge_x[2:])

# Enlarged blob radii widen the drawing while retaining four distinct visible legs.
for config in (
    render.RenderSettings(drawing=render.DrawOptions(node_radius=5)),
    render.RenderSettings(drawing=render.DrawOptions(node_radius=6)),
):
    larger = ET.fromstring(
        external_metrics_snapshot(process.render(config=config)).to_svg()
    )
    assert float(larger.attrib["viewBox"].split()[2]) > width
    assert len(visible_leg_chains(larger)) == 4
    edge_ids = {
        el.get("data-linnet-id")
        for el in larger.iter()
        if el.get("data-linnet-kind") == "edge"
    }
    assert len(edge_ids) == 4

# Process legs are pinned around the blob, so spacing overrides preserve valid
# pinned geometry without collapsing legs.
spaced = ET.fromstring(
    external_metrics_snapshot(
        process.render(
            config=render.RenderSettings(
                layouts=render.LayoutSettings(impred_spacing=20)
            )
        )
    ).to_svg()
)
assert abs(float(spaced.attrib["viewBox"].split()[2]) - width) < 1e-3
assert len(visible_leg_chains(spaced)) == 4

# A single flow has no preferred side: its external legs spread around the blob.
for incoming, outgoing in ((["a"] * 4, []), ([], ["a"] * 4)):
    radial = ET.fromstring(
        external_metrics_snapshot(model.process(incoming, outgoing).render()).to_svg()
    )
    radial_width, radial_height = map(float, radial.attrib["viewBox"].split()[2:])
    assert 0.7 < radial_width / radial_height < 1.5

for other in (
    model.process(["H"], ["b", "b~"]),
    model.process([], []),
    process.with_final_state_alternatives([["a", "a"], ["mu-", "mu+"]]),
):
    assert (
        ET.fromstring(external_metrics_snapshot(other.render()).to_svg()).tag
        == root.tag
    )

# Multi-channel measured HTML embeds every schematic channel with no unresolved
# placeholder and pairs it with the reaction MathML, PDG signature and channels.
inclusive_vacuum = process.with_final_state_alternatives([["a", "a"], []])
inclusive_html = external_metrics_snapshot(inclusive_vacuum.render()).to_html()
assert "<!--linnet-svg-" not in inclusive_html
assert inclusive_html.count("data-linnet-interactive") >= 2
assert 'data-channels="multiple"' in inclusive_html
assert "<code>11, -11 \u2192 22, 22 | \u2205</code>" in inclusive_html
assert "2 \u2192 2 | 0 (2 final-state alternatives)" in inclusive_html
assert '<math display="inline">' in inclusive_html

# The same asset preparation must preserve existing diagram rendering.
diagram = request.generate().apply_feynman_rules(
    hep.diagram.NumeratorOptions(name_prefix=hep.diagram.Naming.named("D"))
)[0]
assert all(item.interaction == vertex.name for item in diagram.vertices)
assert (
    ET.fromstring(external_metrics_snapshot(diagram.render()).to_svg()).tag == root.tag
)

# User model metadata is escaped before being inserted into rich output.
scalar = hep.Model(Path(__file__).parent / "fixtures/scalars_2p_3p.json")
definition = json.loads(scalar.to_json())
definition["vertex_rules"][0]["name"] = 'V_<tag>&"quoted"'
definition["functions"] = [{"name": "square", "arguments": ["z"], "expression": "z^2"}]
definition["form_factors"] = [{"name": "FF", "type": "scalar", "value": "1/(1+z^2)"}]
escaped = hep.Model.from_json(json.dumps(definition))
for member in (escaped.functions[0], escaped.form_factors[0]):
    assert member.name in member._repr_html_()
    assert "z" in repr(member)
    assert pretty(member) == repr(member)

custom = next(v for v in escaped.vertex_rules if "<tag>" in v.name)
assert "V_&lt;tag&gt;&amp;&quot;quoted&quot;" in custom._repr_html_()
assert "<tag>" not in custom._repr_html_()
print(
    "Model displays: all member records, SVG processes, alternatives, vacuum, escaping and diagram rendering passed"
)
