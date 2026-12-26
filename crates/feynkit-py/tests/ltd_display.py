"""Verify LTD explorer payloads, geometry banks and static residues natively."""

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


def ids(text):
    return {int(value) for value in text.split(",") if value}


def tag(node):
    return node.tag.rpartition("}")[2]


def path_bounds(d):
    """Bounds of Linnet's absolute path data, from its coordinate pairs."""
    values = [float(v) for v in re.findall(r"-?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?", d)]
    xs, ys = values[0::2], values[1::2]
    return min(xs), min(ys), max(xs), max(ys)


def component(routing, tree, start, removed):
    """Independent oracle: vertices reached from `start` in the forest."""
    reached, changed = {start}, True
    while changed:
        changed = False
        for edge in tree:
            tail, head = routing[edge]["tail"], routing[edge]["head"]
            if edge != removed and (tail in reached) != (head in reached):
                reached |= {tail, head}
                changed = True
    return reached


def check_cycle(data, residue, cut, cycle):
    """A cut cycle is closed, crosses only the cut, and reproduces its sign."""
    routing = data["routing"]
    directions = {int(edge): sign for edge, sign in cycle["directions"].items()}
    sign = -1 if residue["signs"][cut] == "Reversed" else 1
    assert directions[cut] == sign
    assert not set(directions) & (set(residue["cuts"]) - {cut})
    balance = {}
    for edge, direction in directions.items():
        balance[routing[edge]["head"]] = (
            balance.get(routing[edge]["head"], 0) + direction
        )
        balance[routing[edge]["tail"]] = (
            balance.get(routing[edge]["tail"], 0) - direction
        )
    assert not any(balance.values()), (cut, directions)
    chords = data["reference_chords"]
    on_cycle = [index for index, chord in enumerate(chords) if chord in directions]
    assert cycle["loop"] == on_cycle[-1] and cycle["latest"] == chords[cycle["loop"]]
    # Oriented by the latest chord: it agrees with the routing's loop momentum.
    assert directions[cycle["latest"]] == 1


def check_geometry(data, svg):
    """Rust-owned partitions and cycles, and Linnet's LTD geometry bank."""
    routing = data["routing"]
    expected = {}
    for residue in data["residues"]:
        cuts = set(residue["cuts"])
        tree = [edge for edge in range(len(routing)) if edge not in cuts]
        partitions = {int(k): v for k, v in residue["edge_partitions"].items()}
        assert set(partitions) == {int(edge) for edge in residue["propagator_factors"]}
        for edge, key in partitions.items():
            part = component(routing, tree, routing[edge]["head"], edge)
            assert routing[edge]["tail"] not in part
            assert key == "-".join(map(str, sorted(part)))
            assert data["partitions"][key] == sorted(part)
            expected[key] = part
        for cut, cycle in residue["cut_cycles"].items():
            check_cycle(data, residue, int(cut), cycle)
    assert set(data["partitions"]) == set(expected)

    banks = [n for n in svg.iter() if "data-linnet-energy-geometry" in n.attrib]
    assert len(banks) == 1 and banks[0].attrib["data-linnet-energy-geometry"] == "ltd"
    bank = banks[0]
    assert bank.attrib["style"] == "display:none"
    contours = {
        n.attrib["data-partition-key"]: n
        for n in bank
        if "data-partition-key" in n.attrib
    }
    assert set(contours) == set(expected)
    width, height = (float(v) for v in svg.attrib["viewBox"].split()[2:])
    for key, contour in contours.items():
        assert ids(contour.attrib["data-partition-nodes"]) == expected[key]
        assert "C" in contour.attrib["d"]
        # Outlines fit the initial canvas, so the camera never clips them.
        x0, y0, x1, y1 = path_bounds(contour.attrib["d"])
        assert 0 <= x0 and 0 <= y0 and x1 <= width and y1 <= height, key
    halves = {}
    ends = {}
    for n in bank:
        if "data-ltd-halfedge" in n.attrib:
            key = (int(n.attrib["data-edge"]), n.attrib["data-variant"])
            halves.setdefault(key, set()).add(n.attrib["data-flow"])
            values = [
                float(v)
                for v in re.findall(
                    r"-?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?", n.attrib["d"]
                )
            ]
            # Split faces: where the source half ends and the sink half starts.
            face = values[-2:] if n.attrib["data-flow"] == "source" else values[:2]
            ends[(*key, n.attrib["data-flow"])] = face
    internal = set(data["edges"])
    for edge in internal:
        for variant in ("full", "cut", "pole"):
            assert halves[(edge, variant)] == {"source", "sink"}, (edge, variant)
    for edge in data["external_routing"]:
        assert {v for (e, v) in halves if e == int(edge)} == {"full"}
    frames = {
        int(n.attrib["data-midpoint-edge"]): n
        for n in bank
        if "data-midpoint-edge" in n.attrib
    }
    assert set(frames) == internal
    for edge, frame in frames.items():
        for key in ("data-x", "data-angle", "data-cycle-x", "data-cycle-angle"):
            float(frame.attrib[key])
        # Pole and cut chevrons sit on the exact split faces of their halves.
        for variant in ("cut", "pole"):
            for face, flow in (("src", "source"), ("snk", "sink")):
                x = float(frame.attrib[f"data-{variant}-{face}-x"])
                y = float(frame.attrib[f"data-{variant}-{face}-y"])
                float(frame.attrib[f"data-{variant}-{face}-angle"])
                ex, ey = ends[(edge, variant, flow)]
                assert abs(x - ex) < 0.01 and abs(y - ey) < 0.01, (edge, variant, face)


def check_reserved_labels(fk, ltd, data):
    """The explorer reserves its `q_e +` and `p_i` labels whatever the style."""
    internal = set(data["edges"])
    external = {int(edge) for edge in data["external_routing"]}
    for style in (
        fk.diagram.DiagramStyle(show_edge_index=False),
        fk.diagram.DiagramStyle(show_particle=True),
    ):
        view = ltd.render(style=style)
        labels = view.measurement_request()["labels"]
        html = external_metrics_snapshot(view).to_html()
        template = re.search(
            r"<template data-drawing>(.*?)<svg data-ltd-labels>", html, re.DOTALL
        ).group(1)
        native = ET.fromstring(template)
        placed = set()
        for anchor in native.iter():
            if anchor.attrib.get("data-linnet-kind") != "edge":
                continue
            detail = json.loads(anchor.attrib["data-linnet-detail"])
            if "transform" in anchor.attrib and "half-edge" not in detail:
                placed.add(int(detail["edge"]))
        assert placed == internal | external, (style, placed)
        # Only node indices, `q_e +` and `p_i` pages are measured: no particle
        # names or edge indices the explorer would discard.
        texts = " ".join(label["mathml"] for label in labels)
        assert texts.count("<mo>+</mo></mrow>") == len(internal), texts
        assert 'mathvariant="normal">e<' not in texts


def check_static_residue(fk, ltd, data, residue):
    """Static native residues: vector partition, split pole and cut markers."""
    svg = residue.to_svg(style=fk.diagram.DiagramStyle(show_particle=False))
    assert "--feynkit-ltd-cut" in svg and "--feynkit-ltd-region" in svg
    document = ET.fromstring(svg[svg.index("<svg") :])
    # Vector outlines and Kurvst gaps: no masks or raster filters.
    assert not [n for n in document.iter() if tag(n) in ("mask", "filter")]
    assert not [n for n in document.iter() if "data-linnet-energy-geometry" in n.attrib]
    displayed = data["residues"][residue.id]
    routing = data["routing"]
    regions = [
        n for n in document.iter() if n.attrib.get("data-linnet-region") == "true"
    ]
    poles = {
        int(n.attrib["data-pole-edge"]): n
        for n in document.iter()
        if n.attrib.get("data-linnet-pole") == "true"
    }
    inspected = min((int(e) for e in displayed["propagator_factors"]), default=None)
    part = set()
    if inspected is None:
        assert not regions
    else:
        key = displayed["edge_partitions"][str(inspected)]
        part = set(data["partitions"][key])
        [region] = regions
        assert region.attrib["data-region-id"] == key
        assert ids(region.attrib["data-region-nodes"]) == part
        assert "C" in region.attrib["d"]
        surface = poles.pop(data["edges"][inspected])
        assert surface.attrib["data-pole-role"] == "surface"
        assert surface.attrib["data-pole-sign"] == "1"
        # Its momentum enters the partition.
        assert surface.attrib["data-boundary-incidence"] == "-1"
    assert set(poles) == set(residue.cut_edges)
    for cut, marker in poles.items():
        dense = data["edges"].index(cut)
        assert marker.attrib["data-pole-role"] == "cut"
        assert int(marker.attrib["data-pole-sign"]) == residue.pole_signs[cut]
        incidence = (routing[dense]["tail"] in part) - (routing[dense]["head"] in part)
        assert int(marker.attrib["data-boundary-incidence"]) == incidence
        faces = [n for n in marker.iter() if tag(n) == "path"]
        assert len(faces) == 2, cut


def check_ltd_displays(fk, diagrams):
    galleries = []
    for diagram in diagrams:
        ltd = diagram.integrate_energy(method="ltd")
        assert type(ltd) is fk.energy.LtdRepresentation
        html = external_metrics_snapshot(ltd.render()).to_html()
        assert "</script><script>throw 'unsafe'</script>" not in html
        data = json.loads(
            re.search(
                r'<script type="application/json" data-ltd>(.*?)</script>', html
            ).group(1)
        )
        assert len(data["residues"]) == len(ltd)
        # The native drawing precedes the HTML-only MathML label sources.
        template = re.search(
            r"<template data-drawing>(.*?)<svg data-ltd-labels>", html, re.DOTALL
        ).group(1)
        native = ET.fromstring(template)
        check_geometry(data, native)
        check_reserved_labels(fk, ltd, data)
        for residue in ltd.residues[:3]:
            check_static_residue(fk, ltd, data, residue)
        # Residue scope and render keywords share the same native bank.
        residue = ltd.residues[-1]
        scoped = external_metrics_snapshot(
            residue.render(style=fk.diagram.DiagramStyle(show_particle=True))
        ).to_html()
        assert 'data-linnet-energy-geometry="ltd"' in scoped
        if diagram.loop_count == 1:
            gallery = ltd.gallery(max_residues=2)
            page = gallery.to_html()
            assert page.count('data-linnet-region="true"') >= 2
            assert page.count('data-linnet-pole="true"') >= 2
            assert "Residue 0" in page and "Residue 1" in page
            assert "<html" in ltd.to_html(max_residues=1)
            single = ltd.gallery(residues=[len(ltd) - 1], title="One residue")
            assert "One residue" in single.to_html()
            try:
                ltd.gallery(residues=[10**6])
            except ValueError as error:
                assert "not retained" in str(error)
            else:
                raise AssertionError("unknown residues must be rejected")
            galleries.append(page)

    if directory := os.environ.get("CFF_DISPLAY_TEST_OUTPUT"):
        target = Path(directory)
        target.mkdir(parents=True, exist_ok=True)
        for index, page in enumerate(galleries):
            (target / f"gallery-ltd-{index}.html").write_text(page, encoding="utf-8")
    print(f"LTD explorer: {len(diagrams)} native displays and static residues passed")
