"""Verify rich-display payloads against native CFF objects, including filtered results."""

import json
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path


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


def nesting_levels(vertices, path):
    """Independent oracle: a region lies outside every region it contains."""
    levels = {}
    for surface in sorted(
        {s for s in path if vertices[s]}, key=lambda s: (len(vertices[s]), s)
    ):
        inside = set(vertices[surface])
        levels[surface] = max(
            (level + 1 for other, level in levels.items() if vertices[other] <= inside),
            default=0,
        )
    return levels


def ids(text):
    return {int(value) for value in text.split(",") if value}


def check_geometry_bank(data, svg):
    """Rust-owned nesting levels and Linnet's CFF geometry bank."""
    vertices = [set(surface["v"]) for surface in data["surfaces"]]
    banks = [n for n in svg.iter() if "data-linnet-energy-geometry" in n.attrib]
    assert len(banks) == 1 and banks[0].attrib["data-linnet-energy-geometry"] == "cff"
    bank = banks[0]
    assert bank.attrib["style"] == "display:none"
    expected = set()
    for orientation in data["orientations"]:
        assert len(orientation["levels"]) == len(orientation["terms"])
        for term, levels in zip(
            orientation["terms"], orientation["levels"], strict=True
        ):
            levels = {int(k): v for k, v in levels.items()}
            assert levels == nesting_levels(vertices, term), (term, levels)
            expected |= set(levels.items())
    contours = {
        (int(n.attrib["data-contour-surface"]), int(n.attrib["data-contour-level"])): n
        for n in bank
        if "data-contour-surface" in n.attrib
    }
    assert set(contours) == expected
    for (surface, _), contour in contours.items():
        members = vertices[surface]
        # Physical vertex IDs survive the scene's dense node order.
        assert ids(contour.attrib["data-contour-nodes"]) == members
        assert ids(contour.attrib["data-contour-edges"]) == {
            edge["id"]
            for edge in data["edges"]
            if edge["source"] in members and edge["target"] in members
        }
        assert "C" in contour.attrib["d"]
    paired = {
        edge["id"]
        for edge in data["edges"]
        if edge["source"] is not None and edge["target"] is not None
    }
    frames = {
        int(n.attrib["data-midpoint-edge"])
        for n in bank
        if "data-midpoint-edge" in n.attrib
    }
    assert frames == paired
    bands = {
        (
            int(n.attrib["data-band-edge"]),
            n.attrib["data-flow"],
            float(n.attrib["data-slot"]),
            n.attrib["data-band-spacing"],
        )
        for n in bank
        if "data-band-edge" in n.attrib
    }
    assert len(bands) == len(paired) * 2 * 9 * 2
    for edge in data["edges"]:
        owners = {
            (n.attrib["data-flow"], int(n.attrib["data-owner"]))
            for n in bank
            if n.attrib.get("data-mini-halfedge") is not None
            and int(n.attrib["data-edge"]) == edge["id"]
        }
        expected_owners = {
            (flow, vertex)
            for flow, vertex in (("source", edge["source"]), ("sink", edge["target"]))
            if vertex is not None
        }
        assert owners == expected_owners, (edge, owners)


def check_static_family(fk, result):
    """Static native family drawings: vector outlines, Kurvst bands, arrowheads."""
    orientation = result.orientations[0]
    family = orientation.families[0]
    svg = family.to_svg(style=fk.diagram.DiagramStyle(show_particle=False))
    assert "--feynkit-cff-1" in svg
    document = ET.fromstring(svg[svg.index("<svg") :])
    # Outlines are vector paths; no raster filters are drawn.
    assert not [
        n
        for n in document.iter()
        if n.tag.rpartition("}")[2] in ("filter", "feMorphology")
    ]
    vertices = [set(surface.vertices) for surface in result.surfaces]
    keys = [(surface.kind, surface.index) for surface in result.surfaces]
    path = [
        keys.index((factor.surface.kind, factor.surface.index))
        for factor in family.factors
        for _ in range(factor.power)
    ]
    levels = nesting_levels(vertices, path)
    regions = [
        n for n in document.iter() if n.attrib.get("data-linnet-region") == "true"
    ]
    assert {
        (int(n.attrib["data-region-id"]), int(n.attrib["data-region-level"]))
        for n in regions
    } == set(levels.items())
    for region in regions:
        assert (
            ids(region.attrib["data-region-nodes"])
            == vertices[int(region.attrib["data-region-id"])]
        )
        assert "C" in region.attrib["d"]
    bands = [n for n in document.iter() if n.attrib.get("data-linnet-band") == "true"]
    banded = {int(n.attrib["data-band-surface"]) for n in bands}
    assert banded and banded <= {s for s in path if vertices[s]}
    for band in bands:
        path_data = next(n for n in band.iter() if n.tag.endswith("path")).attrib["d"]
        assert "C" in path_data
    gallery = result.gallery(max_families=2)
    page = gallery.to_html()
    assert page.count('data-linnet-region="true"') >= len(regions)
    assert f"Orientation {orientation.id}" in page
    assert "<html" in result.to_html(max_families=1)
    single = orientation.gallery(max_families=1, title="One family")
    assert "One family" in single.to_html()
    try:
        result.gallery(orientations=[10**6])
    except ValueError as error:
        assert "not retained" in str(error)
    else:
        raise AssertionError("unknown orientations must be rejected")
    styled = external_metrics_snapshot(
        result.render(style=fk.diagram.DiagramStyle(show_particle=True))
    ).to_html()
    assert 'data-linnet-energy-geometry="cff"' in styled
    return page


def check_display(diagram, result):
    before = result.to_expression()
    view = result.render()
    html = external_metrics_snapshot(view).to_html()
    assert result.to_expression() == before
    assert "</script><script>throw 'unsafe'</script>" not in html
    data = json.loads(
        re.search(
            r"<script type=\"application/json\" data-cff>(.*?)</script>", html
        ).group(1)
    )
    assert data["name"] == diagram.name
    assert len(data["orientations"]) == len(result.orientations)
    for native, displayed in zip(
        result.orientations, data["orientations"], strict=True
    ):
        assert displayed["id"] == native.id
        assert {int(k): v for k, v in displayed["directions"].items()} == dict(
            native.edge_orientations
        )
        expected = [
            sorted(
                ("h" if f.surface.kind == "H" else "energy", f.surface.index)
                for f in family.factors
                for _ in range(f.power)
            )
            for family in native.families
        ]
        actual = [
            [
                (data["surfaces"][key]["kind"], data["surfaces"][key]["index"])
                for key in term
            ]
            for term in displayed["terms"]
        ]
        assert [sorted(term) for term in actual] == expected
    for native, displayed in zip(result.surfaces, data["surfaces"], strict=True):
        assert displayed["v"] == native.vertices
        assert displayed["e"] == [
            e for e, c in native.energy_coefficients.items() if c == 1
        ]
        assert displayed["negative"] == [
            e for e, c in native.energy_coefficients.items() if c == -1
        ]
        assert displayed["q"] == [[e, int(c)] for e, c in native.external_shift.items()]
    svg = ET.fromstring(
        re.search(r"<template data-drawing>(.*?)</template>", html, re.DOTALL).group(1)
    )
    edges = {edge.id: edge for edge in diagram.edges}
    carriers = [node for node in svg.iter() if "data-linnet-carrier" in node.attrib]
    assert len(carriers) == len(diagram.half_edges)
    owners = set()
    for carrier in carriers:
        detail = json.loads(carrier.attrib["data-linnet-detail"])
        edge = edges[detail["edge"]]
        assert detail["node"] == (
            edge.source if detail["flow"] == "source" else edge.target
        )
        assert carrier.attrib["tabindex"] == "-1"
        owners.add(detail["half-edge"])
    assert len(owners) == len(diagram.half_edges)
    assert {
        int(n.attrib["data-linnet-node"])
        for n in svg.iter()
        if "data-linnet-node" in n.attrib
    } == {v.id for v in diagram.vertices}
    check_geometry_bank(data, svg)
    return html


def compact_widget(view):
    """Live Marimo widget HTML: anchor details move into one SVG table."""
    external_metrics_snapshot(view)
    widget = view._widget_html()
    assert "data-linnet-detail-ref=" in widget
    assert "data-linnet-details" in widget
    assert "data-linnet-detail=" not in widget
    return widget


def check_cff_displays(fk, diagrams):
    assert not hasattr(fk, "CffResult")
    pages = []
    galleries = []
    widget = None
    for diagram in diagrams:
        result = diagram.integrate_energy(method="cff")
        assert type(result) is fk.energy.CffRepresentation
        assert type(result).__name__ == "CffRepresentation"
        assert type(result).__module__ == "symbolica.community.hepkit.energy"
        assert repr(result).startswith("CffRepresentation(")
        assert not hasattr(diagram, "build_cff")
        assert not hasattr(diagram.subgraph(nodes=[0]), "build_cff")
        pages.append(check_display(diagram, result))
        if diagram.loop_count == 1:
            galleries.append(check_static_family(fk, result))
        if diagram.loop_count == 3:
            widget = compact_widget(result.render())
            assert len(result.orientations) == 686
            assert len(result) == 3432
            for coefficient in result.pole_coefficients(
                result.raised_surface_groups()[0]
            ):
                pages.append(check_display(diagram, coefficient))
            pages.append(
                check_display(
                    diagram,
                    diagram.integrate_energy(
                        method="cff",
                        fixed_orientations={diagram.internal_edges[0].id: True},
                    ),
                )
            )
            pages.append(
                check_display(
                    diagram,
                    diagram.integrate_energy(
                        method="cff", contracted_edges=[diagram.internal_edges[0].id]
                    ),
                )
            )
            pages.append(
                check_display(
                    diagram, diagram.subgraph(nodes=[0]).integrate_energy(method="cff")
                )
            )
            zero = diagram.integrate_energy(
                method="cff", fixed_orientations={0: True, 1: False, 2: True, 3: False}
            )
            assert not zero.orientations
            pages.append(check_display(diagram, zero))

    # Collections share the same theme/frame helper; keep their preview contract.
    collection_owner = (
        fk.Model.phi3()
        .process(["phi"], ["phi", "phi"])
        .generate_diagrams(
            loops=0,
            max_vertices=1,
            one_pi="loops",
            self_energies="all",
            tadpoles="all",
            snails="massless",
            name_prefix="D",
        )
    )
    collection = external_metrics_snapshot(collection_owner.render()).to_html()
    assert (
        'class="feynkit-collection" data-feynkit-notebook data-linnet-frame-owner'
        in collection
    )

    if directory := os.environ.get("CFF_DISPLAY_TEST_OUTPUT"):
        target = Path(directory)
        target.mkdir(parents=True, exist_ok=True)
        (target / "collection.html").write_text(collection, encoding="utf-8")
        for index, html in enumerate(pages):
            (target / f"cff-{index}.html").write_text(html, encoding="utf-8")
        for index, html in enumerate(galleries):
            (target / f"gallery-cff-{index}.html").write_text(html, encoding="utf-8")
        if widget is not None:
            (target / "widget-cff.html").write_text(widget, encoding="utf-8")
    print(f"CFF explorer: {len(pages)} native displays passed")
