"""Offline prepared views use explicit metrics and never import optional compilers."""

import builtins
import importlib.abc
import inspect
import itertools
import json
import math
import pydoc
import re
import sys
import xml.etree.ElementTree as ET

import symbolica.community.graph
from symbolica.community import graph as render
from symbolica.community import hepkit as hep
from symbolica.community import tensor as spenso
from symbolica.core import S

assert symbolica.community.graph is render

original_import = builtins.__import__


class NoLinnet(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path, target=None):
        if fullname.split(".")[0] == "linnet":
            raise AssertionError("native graph analysis tried to import linnet")


no_linnet = NoLinnet()
sys.meta_path.insert(0, no_linnet)


def import_without_renderers(name, globals=None, locals=None, fromlist=(), level=0):
    if name.split(".")[0] in {"typst", "linnet", "gammaloop"}:
        raise AssertionError(f"rendering tried to import {name}")
    return original_import(name, globals, locals, fromlist, level)


builtins.__import__ = import_without_renderers


def external_metrics_snapshot(view):
    # EXTERNAL METRICS FIXTURE in points; no browser measurement is claimed.
    request = view.measurement_request()
    assert request["coordinate_system"] == "svg-user-units"
    assert request["font_style"]["fontSize"] == "9px"
    assert request["font_style"]["lineHeight"] == "1"
    assert "points_per_css_pixel" not in request
    assert [label["id"] for label in request["labels"]] == list(
        range(len(request["labels"]))
    )
    for label in request["labels"]:
        ET.fromstring(
            f'<math xmlns="http://www.w3.org/1998/Math/MathML">{label["mathml"]}</math>'
        )
    return view.measured(
        measurements={
            "id": request["id"],
            "metrics": [
                {"id": label["id"], "width": 24.0, "height": 12.0, "baseline": 9.0}
                for label in request["labels"]
            ],
        }
    )


def check_source_project(expression):
    # Compilation belongs to the explicit optional typst-py harness.
    before = expression.to_expression()
    project = expression.to_typst_project()
    assert {"main.typ", "render.typ", "notation.typ", "tree.cbor"} <= project.keys()
    assert all(isinstance(value, bytes) and value for value in project.values())
    assert expression.to_expression() == before
    return project


def check_render_snapshot(value):
    config = render.RenderSettings(drawing=render.DrawOptions(node_radius=5))
    view = value.render(config=config)
    assert type(view) is render.DiagramView
    config.drawing = render.DrawOptions(node_radius=6)
    drawing = external_metrics_snapshot(view)
    assert isinstance(drawing, render.DiagramRender)
    svg, html = drawing.to_svg(), drawing.to_html()
    ET.fromstring(svg)
    # HTML shares the font at document scope; standalone SVG retains its copy.
    without_font = re.sub(
        r'<style data-linnet-font="true">.*?</style>', "", svg, flags=re.DOTALL
    )
    assert without_font in html
    assert html.count("data:font/woff2;base64,") == 1
    assert drawing._repr_svg_() == svg
    assert drawing._repr_html_() == html
    assert drawing._mime_() == ("text/html", html)
    try:
        drawing.to_linnest()
    except ValueError as error:
        assert "outlined labels" in str(error)
    else:
        raise AssertionError("MathML snapshot accepted an outlined Typst export")
    assert repr(drawing) == "DiagramRender()"
    # Neither measuring nor later exports replay the captured mutable settings.
    config.drawing = render.DrawOptions(node_radius=7)
    assert view.measured().to_svg() == svg
    assert drawing.to_svg() == svg
    assert drawing._repr_html_() == html
    assert drawing._mime_() == ("text/html", html)


def drawn_edges(view):
    """Inspection details of an offline snapshot, one per drawn edge or opened half."""
    svg = external_metrics_snapshot(view).to_svg()
    assert external_metrics_snapshot(view).to_svg() == svg
    edges = {}
    for element in ET.fromstring(svg).iter():
        if element.attrib.get("data-linnet-kind") in {"edge", "halfedge"}:
            detail = json.loads(element.attrib["data-linnet-detail"])
            edges.setdefault(detail["name"], detail)
    assert edges
    return edges


def leg_snapshot(edges):
    """Each physical leg's particle, flow orientation and open end, by external state."""
    return {
        (detail["external-state"], detail["external-index"]): (
            detail["particle"],
            detail["orientation"],
            detail["source"] is None,
            detail["sink"] is None,
        )
        for detail in edges.values()
        if "external-state" in detail
    }


def check_particle_flow(model, edges):
    """Directed lines follow the particle flow, exactly as in a finalized diagram."""
    for detail in edges.values():
        particle = model.particle(detail["particle"])
        if detail["orientation"] != "undirected":
            expected = "reversed" if particle.is_antiparticle else "default"
            assert detail["orientation"] == expected, detail


# The graph style names half-edge 0 by its number, as in `μ_0` and `a_0`. Alphabet
# labels never take the subscript 0: their first cycle has none, and later
# cycles count from 1.
GRAPH_INDEX = re.compile(r"<msub><mi[^>]*>[^<]+</mi><mi>0</mi></msub>")
RAW_INDEX = "<mi>.</mi>"


def check_tensor_index_styles(amplitude):
    """Half-edge indices print with the tensor display settings of the terms."""
    diagram = amplitude.diagrams[0]

    def indices(style):
        return external_metrics_snapshot(diagram.render(style=style)).to_svg()

    alphabet = indices(hep.diagram.DiagramStyle(show_tensor_indices=True))
    graph_style = hep.diagram.DiagramStyle(
        show_tensor_indices=True,
        tensor_settings=spenso.DisplaySettings(
            index_style="graph", show_dimensions=True
        ),
    )
    graph = indices(graph_style)
    raw = indices(hep.diagram.DiagramStyle(show_tensor_indices=True, index_style="raw"))
    assert GRAPH_INDEX.search(graph) and "<mi>coad</mi>" in graph
    assert not GRAPH_INDEX.search(alphabet) and "<mi>coad</mi>" not in alphabet
    assert RAW_INDEX in raw and RAW_INDEX not in alphabet + graph
    # Explicit style fields refine the selected tensor settings.
    raw_dimensions = indices(graph_style.replace(index_style="raw"))
    assert RAW_INDEX in raw_dimensions and "<mi>coad</mi>" in raw_dimensions
    assert "<mi>coad</mi>" not in indices(graph_style.replace(show_dimensions=False))
    assert repr(hep.diagram.DiagramStyle(index_style="raw", show_dimensions=True)) == (
        "DiagramStyle(show_dimensions=True, index_style='raw')"
    )
    assert "tensor_settings=" in repr(graph_style)
    for invalid in (
        lambda: hep.diagram.DiagramStyle(index_style="greek"),
        lambda: graph_style.replace(index_style="Graph"),
    ):
        try:
            invalid()
        except ValueError as error:
            assert "index_style" in str(error) or "index style" in str(error)
        else:
            raise AssertionError("an unknown index style was accepted")

    def rendered(style=None, **settings):
        return external_metrics_snapshot(
            amplitude.render(
                max_diagrams=1,
                style=style,
                term_settings=spenso.DisplaySettings(**settings),
            )
        )

    # Term settings print the weighted term and default the diagram indices.
    shown = hep.diagram.DiagramStyle(show_tensor_indices=True)
    graph_terms = rendered(shown, index_style="graph")
    assert GRAPH_INDEX.search(graph_terms.diagrams[0].to_svg())
    alphabet_terms = rendered(shown, index_style="alphabet")
    assert not GRAPH_INDEX.search(alphabet_terms.diagrams[0].to_svg())
    hidden = rendered(index_style="graph").to_html()
    assert hidden != rendered(index_style="alphabet").to_html()
    assert GRAPH_INDEX.search(hidden.split('class="fk-row"', 1)[1]), hidden[:4000]
    # The style keeps priority over the term settings.
    raw_terms = rendered(
        hep.diagram.DiagramStyle(show_tensor_indices=True, index_style="raw"),
        index_style="graph",
    )
    assert RAW_INDEX in raw_terms.diagrams[0].to_svg()


def check_staged_snapshots():
    """Skeletons, prepared and signed routed geometries before numerators."""
    standard_model = hep.Model.standard_model()
    for incoming, outgoing in ((["u", "u~"], ["g", "g"]), (["e-", "e+"], ["a", "a"])):
        discovered = (
            standard_model.process(incoming, outgoing)
            .amplitude_request(loops=0)
            .generate()
        )
        names = incoming + outgoing
        # Incoming legs enter their vertex; outgoing legs leave it.
        expected = {
            (state, index): (name, state == "incoming", state == "outgoing")
            for index, name in enumerate(names)
            for state in ["incoming" if index < len(incoming) else "outgoing"]
        }
        for skeleton in discovered.skeletons:
            edges = drawn_edges(skeleton.render())
            legs = leg_snapshot(edges)
            assert {key: (p, s, t) for key, (p, _, s, t) in legs.items()} == expected
            assert {detail["orientation"] for detail in edges.values()} == {
                "undirected"
            }
        routed = discovered.route(name_prefix="T")
        built = routed.apply_feynman_rules()
        assert len(discovered) == len(routed) == len(built) > 0
        charged = 0
        geometries = [routed[index] for index in range(len(routed))]
        for prepared, geometry, diagram in zip(discovered, geometries, built):
            stages = [
                drawn_edges(prepared.render()),
                drawn_edges(geometry.render()),
                drawn_edges(diagram.render()),
            ]
            # The incoming antifermion keeps its physical label and reversed arrow.
            legs = [leg_snapshot(edges) for edges in stages]
            assert legs[0] == legs[1] == legs[2], legs
            assert {key: (p, s, t) for key, (p, _, s, t) in legs[0].items()} == expected
            for edges in stages:
                check_particle_flow(standard_model, edges)
            charged += sum(o != "undirected" for _, o, _, _ in legs[0].values())
            # Routed drawings carry the finalized graph's own half-edges.
            routed_edges = stages[1].values()
            hedges = [
                detail[end]
                for detail in routed_edges
                for end in ("source-hedge", "sink-hedge")
                if detail[end] is not None
            ]
            assert all(isinstance(hedge, int) for hedge in hedges)
            assert (
                len(set(hedges))
                == len(hedges)
                == sum(
                    (detail["source"] is not None) + (detail["sink"] is not None)
                    for detail in routed_edges
                )
            )
        assert charged == 2 * len(built)

    scalar_model = hep.Model.phi3()
    vetoes = dict(
        bridges=hep.diagram.Bridges.one_pi_in_loops(),
        self_energies=hep.diagram.Veto.all(),
        tadpoles=hep.diagram.Veto.all(),
        snails=hep.diagram.Veto.massless(),
    )
    sewn = (
        scalar_model.process(["phi"], ["phi", "phi"])
        .cross_section_request(
            loops=hep.diagram.Loops.forward(1),
            topology=hep.diagram.TopologyRules(
                max_vertices=2, self_loops=True, **vetoes
            ),
            cuts=hep.diagram.Cuts(
                blobs=hep.diagram.Range.exact(1), spectators=hep.diagram.Range.exact(0)
            ),
        )
        .generate()
        .route(name_prefix="X")[0]
    )
    unsplit = drawn_edges(
        sewn.render(style=hep.diagram.DiagramStyle(split_initial_state=False))
    )
    split = drawn_edges(
        sewn.render(style=hep.diagram.DiagramStyle(split_initial_state=True))
    )
    sewn_names = [
        name
        for name, detail in unsplit.items()
        if "external-state" in detail
        and detail["source"] is not None
        and detail["sink"] is not None
    ]
    assert sewn_names
    for name in sewn_names:
        assert name not in split
        for half in ("source", "sink"):
            opened = split[f"{name}-{half}"]
            # Opening keeps the sewn edge's inspection identity and half-edges.
            for key in ("edge", "source-hedge", "sink-hedge", "external-state"):
                assert opened[key] == unsplit[name][key], (key, opened)
    assert len(split) == len(unsplit) + len(sewn_names)

    triangle = (
        scalar_model.process(["phi"], ["phi", "phi"])
        .amplitude_request(
            loops=hep.diagram.Loops.total(1),
            topology=hep.diagram.TopologyRules(**vetoes),
        )
        .generate()
    )
    default = triangle.route(name_prefix="L")[0]

    def carriers(geometry):
        edges = drawn_edges(geometry.render())
        return {detail["edge"] for detail in edges.values() if detail["is_lmb"]}, edges

    default_carriers, edges = carriers(default)
    assert default_carriers == set(default.loop_momentum_basis.loop_edges)
    chosen = next(
        detail["edge"]
        for detail in edges.values()
        if "external-state" not in detail and detail["edge"] not in default_carriers
    )
    pinned = triangle.route(
        name_prefix="L", loop_momentum_bases=[(default.name, [chosen])]
    )[0]
    assert pinned.name == default.name
    assert pinned.loop_momentum_basis.loop_edges == [chosen]
    assert carriers(pinned)[0] == {chosen}


try:
    # Constructor signatures, documented properties, and early errors make
    # settings discoverable without importing the optional graph bindings.
    for settings_type in (
        render.RenderSettings,
        render.DrawOptions,
        render.LayoutSettings,
        render.Stroke,
    ):
        signature = inspect.signature(settings_type)
        assert signature.parameters
        assert all(
            parameter.kind is inspect.Parameter.KEYWORD_ONLY
            for parameter in signature.parameters.values()
        )
        assert repr(settings_type()).startswith(f"{settings_type.__name__}(")
    assert "node_radius" in pydoc.render_doc(render.DrawOptions)
    assert "impred_steps" in pydoc.render_doc(render.LayoutSettings)
    for construct, keywords in (
        (render.DrawOptions, {"node_radius": -1}),
        (render.DrawOptions, {"node_radius": float("nan")}),
        (render.LayoutSettings, {"algorithm": "unknown"}),
        (render.LayoutSettings, {"tree_dx": 0}),
        (render.LayoutSettings, {"impred_step_scale": 0}),
        (render.LayoutSettings, {"impred_spacing": float("inf")}),
        (render.LayoutSettings, {"impred_external_max_points": 4}),
        (render.LayoutSettings, {"impred_contract_chord_ratio": 2}),
        (render.Stroke, {"thickness": -1}),
        (render.Stroke, {"dash": "unknown"}),
    ):
        try:
            construct(**keywords)
        except (TypeError, ValueError):
            pass
        else:
            raise AssertionError(f"invalid settings accepted: {keywords}")
    try:
        hep.diagram.DiagramStyle(show_partcle=False)
    except TypeError:
        pass
    else:
        raise AssertionError("misspelled setting names must be rejected")
    model = hep.Model.qcd()
    process = model.process(["g"], ["g"])
    settings = render.RenderSettings(
        layouts=render.LayoutSettings(impred_steps=2),
        drawing=render.DrawOptions(
            node_fill=render.Color("#112233"),
            node_stroke=render.Stroke(paint=render.Color("#445566"), thickness=2),
            edge_stroke=render.Stroke(
                paint=render.Color("#778899"),
                dash=render.Dash(render.DashPattern.Dashed),
            ),
        ),
    )
    assert settings.layouts.pass_count == 1
    styled = ET.fromstring(
        external_metrics_snapshot(process.render(config=settings)).to_svg()
    )
    assert any(node.get("fill") == "#112233" for node in styled.iter())
    assert any(node.get("stroke") == "#445566" for node in styled.iter())
    assert any(node.get("stroke") == "#778899" for node in styled.iter())
    check_render_snapshot(process)
    assert not hasattr(process, "_repr_html_")
    assert (
        "DiagramView" in process._repr_mimebundle_(include=["text/plain"])["text/plain"]
    )
    inclusive = process.with_final_state_alternatives([["g"], ["u", "u~"]])
    combined = ET.fromstring(external_metrics_snapshot(inclusive.render()).to_svg())
    figures = combined.findall("{http://www.w3.org/2000/svg}svg")
    assert len(figures) == 2
    for figure in figures:
        assert float(figure.attrib["width"]) == float(
            figure.attrib["viewBox"].split()[2]
        )
    # Process geometry keeps the compact default interaction blob (r = 1.15 -> ~15.5pt)
    # and respects explicit enlarged node_radius overrides while keeping visible legs.
    # Check the rendered SVG: seed-only checks miss pins lost during layout.
    ns = "{http://www.w3.org/2000/svg}"
    for incoming, outgoing, config, min_radius in (
        (["g"], ["g"], render.RenderSettings(), 14),
        (["u", "u~"], ["u", "u~"], render.RenderSettings(), 14),
        (["g", "g"], ["g", "g", "g"], render.RenderSettings(), 14),
        (["u"] * 4, [], render.RenderSettings(), 14),
        ([], ["u"] * 4, render.RenderSettings(), 14),
        (
            ["u", "u~"],
            ["u", "u~"],
            render.RenderSettings(drawing=render.DrawOptions(node_radius=5)),
            60,
        ),
        (
            ["u", "u~"],
            ["u", "u~"],
            render.RenderSettings(drawing=render.DrawOptions(node_radius=6)),
            75,
        ),
    ):
        drawing = ET.fromstring(
            external_metrics_snapshot(
                model.process(incoming, outgoing).render(config=config)
            ).to_svg()
        )
        blob = drawing.find(ns + "circle")
        cx, cy, radius = (float(blob.attrib[k]) for k in ("cx", "cy", "r"))
        assert radius >= min_radius, (radius, min_radius)
        paths = [p for p in drawing.findall(ns + "path") if p.get("fill") == "none"]
        # A straight particle line can be emitted as several cubic segments.
        legs = []
        for path in paths:
            coords = list(map(float, re.findall(r"-?\d+(?:\.\d+)?", path.attrib["d"])))
            start, end = coords[:2], coords[-2:]
            if legs and math.dist(legs[-1][1], start) < 0.01:
                legs[-1][1] = end
            else:
                legs.append([start, end])
        assert len(legs) == len(incoming) + len(outgoing)
        tips = []
        for i, (start, end) in enumerate(legs):
            tip, contact = (start, end) if i < len(incoming) else (end, start)
            assert math.isclose(math.dist(contact, (cx, cy)), radius, abs_tol=0.01)
            assert math.dist(tip, contact) > 0.5 * radius
            tips.append(tip)
        if incoming and outgoing:
            left, right = tips[: len(incoming)], tips[len(incoming) :]
            assert all(x < cx for x, y in left)
            assert all(x > cx for x, y in right)
            for side in (left, right):
                assert all(a[1] < b[1] for a, b in itertools.pairwise(side))
        else:
            # One-sided processes surround the blob instead of occupying a side.
            xs, ys = zip(*tips)
            assert min(xs) < cx < max(xs) and min(ys) < cy < max(ys)
    ET.fromstring(external_metrics_snapshot(model.process([], []).render()).to_svg())
    amplitude = (
        process.amplitude_request(
            loops=hep.diagram.Loops.total(2),
            topology=hep.diagram.TopologyRules(
                bridges=hep.diagram.Bridges.one_pi_in_loops(),
                self_energies=hep.diagram.Veto.all(),
                tadpoles=hep.diagram.Veto.all(),
                snails=hep.diagram.Veto.massless(),
            ),
        )
        .generate_diagrams(name_prefix="D")
        .to_amplitude()
    )
    assert len(amplitude.diagrams) == 48
    assert not hasattr(amplitude, "_repr_html_")
    assert (
        "DiagramView"
        in amplitude._repr_mimebundle_(include=["text/plain"])["text/plain"]
    )
    assert "<svg" in external_metrics_snapshot(amplitude.render()).to_html()
    for name in (
        "DiagramRender",
        "DiagramView",
        "LayoutSettings",
        "Stroke",
        "RenderSettings",
    ):
        assert getattr(render, name).__module__ == "symbolica.community.graph"
        assert not hasattr(spenso, name)
    for name in (
        "DiagramRender",
        "DiagramView",
        "LayoutSettings",
        "Stroke",
        "RenderSettings",
    ):
        assert not hasattr(hep, name)
    assert inspect.signature(amplitude.render).parameters["max_diagrams"].default == 6
    snapshot = external_metrics_snapshot(
        amplitude.render(
            config=render.RenderSettings(
                drawing=render.DrawOptions(
                    edge_stroke=render.Stroke(paint=render.Color("#123456"))
                )
            ),
            max_diagrams=2,
            term_settings=spenso.DisplaySettings(show_dimensions=True),
        )
    )
    assert type(snapshot) is render.DiagramRender
    assert len(snapshot.diagrams) == 2
    assert all(isinstance(item, render.DiagramRender) for item in snapshot.diagrams)
    assert all("#123456" in item.to_svg() for item in snapshot.diagrams)
    assert snapshot._mime_() == ("text/html", snapshot.to_html())
    assert snapshot._repr_html_() == snapshot.to_html()
    assert "Showing 2 of 48" in snapshot.to_html()
    assert snapshot.to_html().count('class="fk-row"') == 2
    assert external_metrics_snapshot(amplitude.render(max_diagrams=0)).diagrams == []
    assert len(amplitude.diagrams) == 48
    small = hep.Amplitude(amplitude.diagrams[:2])
    assert len(external_metrics_snapshot(small.render(max_diagrams=None)).diagrams) == 2
    assert (
        "Showing"
        not in external_metrics_snapshot(small.render(max_diagrams=None)).to_html()
    )
    try:
        external_metrics_snapshot(amplitude.render(max_diagrams=-1))
    except OverflowError:
        pass
    else:
        raise AssertionError("negative amplitude preview limit was accepted")
    diagram = amplitude.diagrams[0]
    check_render_snapshot(diagram)
    check_render_snapshot(diagram.filter(edge=lambda edge: not edge.is_external))
    # Naming belongs to the surrounding caption, not the SVG's title row.
    renamed_data = json.loads(diagram.to_json())
    renamed_data["name"] = "caption-only-name"
    renamed = hep.FeynmanDiagram.from_json(model, json.dumps(renamed_data))
    drawing = external_metrics_snapshot(renamed.render())
    assert renamed.name in drawing.to_html()
    assert drawing.to_svg() == external_metrics_snapshot(diagram.render()).to_svg()
    untitled_bounds = ET.fromstring(drawing.to_svg()).get("viewBox").split()
    titled_bounds = (
        ET.fromstring(
            external_metrics_snapshot(
                renamed.render(config=render.RenderSettings(title="Explicit title"))
            ).to_svg()
        )
        .get("viewBox")
        .split()
    )
    assert float(titled_bounds[3]) > float(untitled_bounds[3])
    style = hep.diagram.DiagramStyle(show_particle=False, show_node_index=True)
    basis = diagram.loop_momentum_basis
    view = diagram.render(style=style, lmb=basis)
    drawing = external_metrics_snapshot(view)
    assert drawing.to_html() == view.measured().to_html()
    assert drawing.to_svg() == view.measured().to_svg()
    assert diagram.loop_momentum_basis.loop_edges == basis.loop_edges
    assert "<math" in drawing.to_svg()
    check_tensor_index_styles(amplitude)
    ET.fromstring(external_metrics_snapshot(diagram.render()).to_svg())
    ET.fromstring(
        external_metrics_snapshot(
            diagram.render(
                config=render.RenderSettings(
                    layouts=render.LayoutSettings(impred_steps=2)
                ),
                style=hep.diagram.DiagramStyle(show_particle=False),
            )
        ).to_svg()
    )
    expression = diagram.numerator_expression()
    assert isinstance(expression, spenso.TensorExpression)
    assert "<math" in expression.to_html()
    check_source_project(expression)
    # The remaining graph types also render without Typst graph plugins.
    ET.fromstring(
        external_metrics_snapshot(
            process.render(style=hep.diagram.DiagramStyle(show_particle=False))
        ).to_svg()
    )
    network = spenso.TensorNetwork(spenso.TensorExpression(S("direct_svg_test::x") + 2))
    ET.fromstring(
        external_metrics_snapshot(
            network.render(config=render.RenderSettings(title="Native network"))
        ).to_svg()
    )
    assert network.to_typst()
    scalar = hep.Model.phi3()
    cross = (
        scalar.process(["phi"], ["phi", "phi"])
        .cross_section_request(
            loops=hep.diagram.Loops.forward(1),
            topology=hep.diagram.TopologyRules(
                max_vertices=2,
                self_loops=True,
                bridges=hep.diagram.Bridges.one_pi_in_loops(),
                self_energies=hep.diagram.Veto.all(),
                tadpoles=hep.diagram.Veto.all(),
                snails=hep.diagram.Veto.massless(),
            ),
            cuts=hep.diagram.Cuts(
                blobs=hep.diagram.Range.exact(1), spectators=hep.diagram.Range.exact(0)
            ),
        )
        .generate_diagrams(name_prefix="D")[0]
    )
    original = cross.to_json()
    # Diagram and cut cards fall back to the strip view for an empty selection.
    for item in (cross, cross.cuts[0]):
        html = hep.diagram.DiagramGallery([item], views=[]).to_html()
        assert html.count('data-view-idx="') == 1, type(item).__name__
        assert 'data-view-label="Strip"' in html
    tree = (
        scalar.process(["phi"], ["phi", "phi"])
        .amplitude_request(
            loops=hep.diagram.Loops.total(0),
            topology=hep.diagram.TopologyRules(
                bridges=hep.diagram.Bridges.one_pi_in_loops(),
                self_energies=hep.diagram.Veto.all(),
                tadpoles=hep.diagram.Veto.all(),
                snails=hep.diagram.Veto.massless(),
            ),
        )
        .generate_diagrams(name_prefix="D")[0]
    )
    exported = [cross, tree]
    restored = hep.FeynmanDiagram.from_dot_set(
        scalar, "\n".join(item.to_dot() for item in exported)
    )
    assert isinstance(restored, list)
    assert [item.to_json() for item in restored] == [
        item.to_json() for item in exported
    ]
    assert (
        hep.FeynmanDiagram.from_dot_set(scalar, cross.to_dot())[0].to_json() == original
    )
    # An invalid second graph must not silently return the first one.
    for invalid in ("digraph broken {", diagram.to_dot()):
        try:
            hep.FeynmanDiagram.from_dot_set(scalar, cross.to_dot() + "\n" + invalid)
        except hep.diagram.DiagramError:
            pass
        else:
            raise AssertionError("invalid DOT collection was partially imported")
    # Selection and graph algorithms must work without the Python Linnet wheel,
    # including partial half-edges, physics callbacks, and returned result objects.
    full = cross.filter(edge=lambda edge: True)
    assert full.to_json() == original
    assert full.is_connected()
    assert len(full.connected_components()) == 1
    empty = cross.subgraph()
    assert empty.is_connected() and empty.connected_components() == []
    assert full.subgraph(empty).half_edge_indices() == []
    assert (~empty).half_edge_indices() == full.half_edge_indices()
    for half in cross.half_edges:
        assert isinstance(half, hep.diagram.DiagramHalfEdge)
        assert half.flow in {"source", "sink"}
        selected = cross.subgraph(half_edges=[half.id])
        assert selected.half_edge_indices() == [half.id]
        assert selected.denominator_expression() == spenso.TensorExpression(1)
        assert cross.filter(
            half_edge=lambda item: item.id == half.id
        ).half_edge_indices() == [half.id]
        assert half.vertex in {half.edge.source, half.edge.target}
    for vertex in cross.vertices:
        assert (
            cross.filter(node=lambda item: item.id == vertex.id).half_edge_indices()
            == cross.subgraph(nodes=[vertex.id]).half_edge_indices()
        )
    internal = cross.filter(edge=lambda edge: not edge.is_external)
    assert not internal.filter(edge=lambda edge: edge.is_external)
    assert isinstance(internal.boundary(), hep.diagram.Subgraph)
    assert isinstance(full.bridges(), hep.diagram.Subgraph)
    cycles, covered = full.cycle_basis()
    # Sewn initial-state carriers participate in structural cycles but are
    # excluded from the physical momentum-basis loop count.
    assert len(cycles) == len(full.edges) - len(full.vertices) + 1
    assert all(isinstance(cycle, hep.diagram.Subgraph) for cycle in cycles)
    assert covered.loop_count == 0 and covered.is_connected()
    assert len(covered.edges) == len(full.vertices) - 1
    forests = full.all_spanning_forests()
    assert forests and all(
        forest.is_connected() and len(forest.edges) == len(full.vertices) - 1
        for forest in forests
    )
    assert full.all_bonds() and full.all_bonds(min_size=99) == []
    partitions = full.all_cuts([0], [1])
    assert partitions and all(
        isinstance(cut, hep.diagram.CutPartition) for cut in partitions
    )
    for cut in partitions:
        assert cut.source_side.vertices[0].id == 0
        assert cut.target_side.vertices[0].id == 1
        assert {half.edge.id for half in cut.boundary_left.half_edges} == {
            half.edge.id for half in cut.boundary_right.half_edges
        }
        assert not (cut.boundary_left & cut.boundary_right)
    for traverse in (full.depth_first_traverse, full.breadth_first_traverse):
        tree = traverse(0)
        assert isinstance(tree, hep.diagram.TraversalTree)
        assert [vertex.id for vertex in tree.nodes] == [0, 1]
        assert tree.parent(0) is None and tree.parent(1).id == 0
        assert [vertex.id for vertex in tree.children(0)] == [1]
        assert [vertex.id for vertex in tree.ancestors(1)] == [0]
        assert len(tree.subgraph.edges) == len(tree.nodes) - 1
        assert tree.covers(full).half_edge_indices() == full.half_edge_indices()
        non_tree = [
            half
            for half in cross.half_edges
            if half.id not in tree.subgraph.half_edge_indices()
        ]
        assert non_tree
        fundamental = tree.fundamental_cycle(non_tree[0].id)
        assert fundamental.is_connected() and len(fundamental.edges) == 2
        assert tree.fundamental_cycle(tree.subgraph.half_edge_indices()[0]) is None
        assert (
            traverse(
                0,
                include=next(half.id for half in cross.half_edges if half.vertex == 0),
            )
            .nodes[0]
            .id
            == 0
        )
    foreign = hep.FeynmanDiagram.from_json(scalar, original).subgraph(nodes=[0])
    for operation, error_type in (
        (lambda: cross.subgraph(object()), TypeError),
        (lambda: cross.subgraph(foreign), ValueError),
        (lambda: tree.covers(foreign), ValueError),
        (lambda: cross.subgraph(nodes=[99]), IndexError),
        (lambda: cross.subgraph(edges=[99]), IndexError),
        (lambda: cross.subgraph(half_edges=[99]), IndexError),
        (lambda: cross.depth_first_traverse(99), IndexError),
        (lambda: cross.depth_first_traverse(0, include=99), IndexError),
        (lambda: empty.depth_first_traverse(0), ValueError),
        (lambda: full.all_bonds(min_size=0), ValueError),
        (lambda: full.all_bonds(min_size=2, max_size=1), ValueError),
        (lambda: full.all_cuts([], [1]), ValueError),
        (lambda: full.all_cuts([0], [0]), ValueError),
        (lambda: full.all_cuts([99], [1]), IndexError),
    ):
        try:
            operation()
        except error_type:
            pass
        else:
            raise AssertionError("invalid native graph input was accepted")
    assert cross.to_json() == original
    # Zero-crown interactions survive selection, component/forest results, and
    # singleton traversals even though they have no half-edge bit to select.
    zero_model = json.loads(scalar.to_json())
    zero_model["vertex_rules"][0]["particles"] = []
    zero_model["lorentz_structures"][0]["spins"] = []
    zero_scalar = hep.Model.from_json(json.dumps(zero_model))
    isolated = hep.FeynmanDiagram.from_dot(
        zero_scalar, "digraph isolated { a [num=2]; b [num=3]; }"
    )
    compact = hep.FeynmanDiagram.from_dot_set(
        zero_scalar,
        "digraph first { a [num=2]; } digraph second { b [num=3]; }",
    )
    assert [item.name for item in compact] == ["first", "second"]
    assert not isolated.is_connected()
    components = isolated.connected_components()
    assert [component.isolated_node_indices() for component in components] == [[0], [1]]
    assert isolated.subgraph(
        nodes=[0]
    ).numerator_expression() == spenso.TensorExpression(2)
    assert isolated.filter(
        node=lambda vertex: vertex.id == 1
    ).isolated_node_indices() == [1]
    assert isolated.all_spanning_forests()[0].isolated_node_indices() == [0, 1]
    for traverse in (isolated.depth_first_traverse, isolated.breadth_first_traverse):
        tree = traverse(0)
        assert [vertex.id for vertex in tree.nodes] == [0]
        assert tree.subgraph.isolated_node_indices() == [0]
        assert tree.covers(isolated.subgraph(nodes=[0, 1])).isolated_node_indices() == [
            0
        ]
        assert tree.parent(0) is None and tree.children(0) == tree.ancestors(0) == []
    tadpole = (
        hep.Model.phi4()
        .process(["phi"], ["phi"])
        .amplitude_request(
            loops=hep.diagram.Loops.total(1),
            topology=hep.diagram.TopologyRules(
                max_vertices=1,
                self_loops=True,
                bridges=hep.diagram.Bridges.one_pi_in_loops(),
                self_energies=hep.diagram.Veto.all(),
                tadpoles=hep.diagram.Veto.all(),
                snails=hep.diagram.Veto.massless(),
            ),
        )
        .generate_diagrams(name_prefix="D")[0]
    )
    assert len(tadpole.cycle_basis()[0]) == 1
    for traverse in (tadpole.depth_first_traverse, tadpole.breadth_first_traverse):
        tree = traverse(0)
        assert [vertex.id for vertex in tree.nodes] == [0]
        internal_half = next(
            half for half in tadpole.half_edges if not half.edge.is_external
        )
        assert len(tree.fundamental_cycle(internal_half.id).edges) == 1
    sewn_identities = None
    for split in (False, True):
        svg = external_metrics_snapshot(
            cross.render(style=hep.diagram.DiagramStyle(split_initial_state=split))
        ).to_svg()
        root = ET.fromstring(svg)
        targets = [n for n in root.iter() if "data-linnet-kind" in n.attrib]
        identities = {
            (n.attrib["data-linnet-kind"], n.attrib["data-linnet-id"]) for n in targets
        }
        assert identities
        if sewn_identities is None:
            sewn_identities = identities
        else:
            assert identities == sewn_identities
        assert cross.to_json() == original
        edges = {e.id: e for e in cross.edges}
        for node in targets:
            detail = json.loads(node.attrib["data-linnet-detail"])
            if node.attrib["data-linnet-kind"] != "node":
                edge = edges[detail["edge"]]
                assert (detail["source"], detail["sink"]) == (edge.source, edge.target)
                assert detail["particle"] == edge.particle_name
    check_staged_snapshots()
    custom = json.loads(scalar.to_json())
    custom["particles"][0]["typstname"] = "alpha_1"
    custom["particles"][0]["antitypstname"] = "alpha_1"
    for parameter in custom["parameters"]:
        parameter["typstname"] = "beta_2"
        parameter.pop("texname", None)
    labelled = hep.Model.from_json(json.dumps(custom))
    assert labelled.particle("phi").typstname == "alpha_1"
    assert json.loads(labelled.to_json())["particles"][0]["typstname"] == "alpha_1"
    ET.fromstring(
        external_metrics_snapshot(labelled.process(["phi"], ["phi"]).render()).to_svg()
    )
    parameter = labelled.parameter("g").symbol
    assert "beta_2" in parameter.to_typst()
    assert "g" in spenso.TensorExpression(parameter).to_latex()
    assert "mitex" not in parameter.to_typst()
    check_source_project(spenso.TensorExpression(parameter))
    # Every authored Standard Model label must produce valid MathML offline.
    standard = hep.Model.standard_model()
    electron_mass = standard.parameter("Me")
    mass_html = spenso.TensorExpression(electron_mass.symbol**2).to_html()
    mass_math = ET.fromstring(
        mass_html[mass_html.index("<math") : mass_html.index("</math>") + 7]
    )
    assert any(
        [node.text for node in sub] == ["m", "e"]
        for sub in mass_math.findall(".//{*}msup//{*}msub")
    )
    ET.fromstring(
        external_metrics_snapshot(
            standard.process([p.name for p in standard.particles], []).render()
        ).to_svg()
    )
    all_parameters = sum(p.symbol for p in standard.parameters)
    check_source_project(spenso.TensorExpression(all_parameters))
    assert not hasattr(sys.modules["symbolica.community"], "linnet")
    assert "linnet" not in sys.modules
    assert "typst" not in sys.modules
    print(
        "Offline QCD process, 48 two-loop diagrams, cross sections, networks, and MathML label sources validated with external metrics fixtures"
    )
finally:
    builtins.__import__ = original_import
    sys.meta_path.remove(no_linnet)
