"""Run against the installed community library; export browser fixtures to argv[1]."""

import json
import re
import sys
from pathlib import Path
from unittest.mock import patch

import marimo as mo
from symbolica import E, S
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


def payload(source):
    return json.loads(
        re.search(
            r'<script type="application/json" data-ltd>(.*?)</script>', source
        ).group(1)
    )


def check(diagram, name, directory):
    ltd = diagram.integrate_energy(method="ltd")
    assert type(ltd) is hep.energy.LtdRepresentation
    assert repr(ltd).startswith("LtdRepresentation(residues=")
    before = ltd.to_expression(expand_surfaces=False)
    view = ltd.render()
    request = view.measurement_request()
    source = external_metrics_snapshot(view).to_html()
    assert ltd.to_expression(expand_surfaces=False) == before
    data = payload(source)
    assert len(data["residues"]) == len(ltd)
    assert data["edges"] == [e.id for e in diagram.internal_edges]
    assert [
        data["edges"][i] for i in data["reference_chords"]
    ] == diagram.loop_momentum_basis.loop_edges
    assert callable(ltd._mime_) and callable(ltd._repr_mimebundle_)
    for value in (ltd, view):
        with patch.object(mo.ui, "anywidget", wraps=mo.ui.anywidget) as adapter:
            markup = mo.as_html(value).text
        adapter.assert_called_once()
        widget = adapter.call_args.args[0]
        try:
            assert "marimo-ui-element" in markup
            assert widget.request["labels"] == request["labels"]
            assert "measure" in widget._esm
            if value is view:
                assert payload(widget.rendered["html"]) == data
        finally:
            widget.close()

    # Compare the complete displayed scalar products against native Symbolica
    # residues. This catches lost coefficients, multiplicities and ID remapping.
    ose, momentum, cind = S("gammalooprs::OSE", "gammalooprs::Q", "spenso::cind")
    internal = [ose(i) for i in data["edges"]]
    external = [
        momentum(i, cind(0)) for i in diagram.loop_momentum_basis.external_edges
    ]
    surfaces = [
        sum((E(c) * internal[i] for i, c in s["expression"]["internal"]), E("0"))
        + sum(
            (E(c) * external[i] for i, c in s["expression"]["external"]),
            E(s["expression"]["constant"]),
        )
        for s in data["surfaces"]
    ]
    for residue in ltd.residues:
        assert set(residue.pole_signs) == set(residue.cut_edges)
        for edge, sign in residue.pole_signs.items():
            assert residue.energy_map[edge] == sign * ose(edge)
        for edge, pair in residue.surface_pairs.items():
            assert (
                (pair.minus.to_expression() - residue.energy_map[edge] + ose(edge))
                .expand()
                .is_zero()
            )
            assert (
                (pair.plus.to_expression() - residue.energy_map[edge] - ose(edge))
                .expand()
                .is_zero()
            )
    for r, native in zip(
        data["residues"],
        [residue.to_expression() for residue in ltd.residues],
        strict=True,
    ):
        reconstructed = E("0")
        for term in r["terms"]:
            coefficient = E(term["coefficient"])
            for edge in term["energies"]:
                coefficient /= 2 * internal[edge]
            for chain in term["chains"]:
                value = coefficient
                for surface in chain:
                    value /= surfaces[surface]
                reconstructed += value
        assert (reconstructed - native).together().is_zero(), (name, r["id"])
    (directory / f"ltd-{name}.html").write_text(source, encoding="utf-8")
    return ltd, data


def main(directory):
    directory.mkdir(parents=True, exist_ok=True)
    model = hep.Model.phi3()
    triangle = (
        model.process(["phi"], ["phi", "phi"])
        .generate_diagrams(
            loops=hep.diagram.Loops.total(1),
            topology=hep.diagram.TopologyRules(
                max_vertices=3,
                bridges=hep.diagram.Bridges.at_most(0),
                self_energies=hep.diagram.Veto.all(),
                tadpoles=hep.diagram.Veto.all(),
                snails=hep.diagram.Veto.massless(),
            ),
            name_prefix="D",
        )
        .diagrams[0]
    )
    ltd, data = check(triangle, "triangle", directory)
    assert len(ltd) == 3
    # The live Marimo widget's compact transport references anchor details
    # from one table at the end of the SVG.
    view = ltd.render()
    external_metrics_snapshot(view)
    widget = view._widget_html()
    assert "data-linnet-detail-ref=" in widget and "data-linnet-details" in widget
    assert payload(widget) == data
    (directory / "widget-ltd-triangle.html").write_text(widget, encoding="utf-8")
    # Style overrides change neither which labels the explorer paints nor
    # the room Rust reserves for them.
    for name, style in (
        ("unindexed", hep.diagram.DiagramStyle(show_edge_index=False)),
        ("particles", hep.diagram.DiagramStyle(show_particle=True)),
    ):
        styled = external_metrics_snapshot(ltd.render(style=style)).to_html()
        (directory / f"ltd-{name}.html").write_text(styled, encoding="utf-8")
    # The explorer keeps Rust's half-edge labels above the residue drawing and
    # their leaders inside it, between the edges and the nodes.
    labelled = external_metrics_snapshot(
        ltd.render(style=hep.diagram.DiagramStyle(show_half_edge_index=True))
    ).to_html()
    assert 'class="linnet-half-edge-label"' in labelled
    assert labelled.count('class="linnet-half-edge-leader"') == labelled.count(
        'class="linnet-half-edge-label"'
    )
    (directory / "ltd-half-edges.html").write_text(labelled, encoding="utf-8")
    # The quark propagator of a diagram carries tensor indices, whose exact slots
    # the native inspector adds to a pinned card.
    qcd = hep.Model.qcd(quarks=["d"])
    self_energy = (
        qcd.process(["d"], ["d"])
        .generate_diagrams(
            loops=hep.diagram.Loops.total(1),
            topology=hep.diagram.TopologyRules(
                max_vertices=2,
                bridges=hep.diagram.Bridges.at_most(0),
            ),
        )
        .diagrams[0]
    )
    style = hep.diagram.DiagramStyle(show_half_edge_index=True)
    quark = external_metrics_snapshot(self_energy.render(style=style)).to_html()
    (directory / "quark-half-edges.html").write_text(quark, encoding="utf-8")
    # The residue explorer and the galleries show the same indices and slots. The
    # initial state of a forward graph adds an annulus to the strip of a gallery.
    residues = external_metrics_snapshot(
        self_energy.integrate_energy(method="ltd").render(style=style)
    ).to_html()
    (directory / "quark-residues.html").write_text(residues, encoding="utf-8")
    forward = (
        qcd.process(["g"], ["d", "d~"])
        .cross_section(
            loops=hep.diagram.Loops.forward(1),
            topology=hep.diagram.TopologyRules(
                max_vertices=2,
                bridges=hep.diagram.Bridges.one_pi_in_loops(),
            ),
        )
        .diagrams[0]
    )
    gallery = forward.gallery(cuts=[], style=style, include_trace=True).to_html()
    (directory / "quark-gallery.html").write_text(gallery, encoding="utf-8")
    # Dispatch retains the concrete native types, algebra and constructor
    # conventions, rather than wrapping the results in an opaque common object.
    for method, expected in [
        ("cff", triangle.integrate_energy(method="cff")),
        ("ltd", ltd),
    ]:
        result = triangle.integrate_energy(method=method)
        assert type(result) is type(expected)
        assert result.to_expression() == expected.to_expression()
    try:
        triangle.integrate_energy(method="unknown")
    except ValueError as error:
        assert "'cff' or 'ltd'" in str(error)
    else:
        raise AssertionError("an unknown energy representation was accepted")
    cff = triangle.integrate_energy(method="cff").to_expression(expand_surfaces=True)
    momentum, cind = S("gammalooprs::Q", "spenso::cind")
    basis = triangle.loop_momentum_basis
    # CFF keeps all external energies; LTD uses the stored routing, which
    # eliminates the dependent external energy by momentum conservation.
    for edge in triangle.external_edges:
        routed = sum(
            (
                c * momentum(i, cind(0))
                for i, c in zip(
                    basis.external_edges, basis.edge_signatures[edge.id].external
                )
            ),
            E("0"),
        )
        cff = cff.replace(momentum(edge.id, cind(0)), routed)
    # Both conversions include the same contour and on-shell convention.
    assert (ltd.to_expression() - cff).together().is_zero()

    triple = hep.FeynmanDiagram.from_dot(
        model,
        (Path(__file__).parent / "fixtures/ltd_three_loop.dot").read_text(
            encoding="utf-8"
        ),
    )
    _, data = check(triple, "three-loop", directory)
    assert triple.loop_count == 3 and len(data["residues"]) == 56
    reordered = triple.with_loop_momentum_edges(
        list(reversed(triple.loop_momentum_basis.loop_edges))
    )
    _, other = check(reordered, "reordered", directory)
    assert data["reference_chords"] == list(reversed(other["reference_chords"]))
    assert [r["signs"] for r in data["residues"]] != [
        r["signs"] for r in other["residues"]
    ]

    tree = (
        model.process(["phi", "phi"], ["phi", "phi"])
        .generate_diagrams(
            loops=hep.diagram.Loops.total(0),
            topology=hep.diagram.TopologyRules(
                bridges=hep.diagram.Bridges.one_pi_in_loops(),
                self_energies=hep.diagram.Veto.all(),
                tadpoles=hep.diagram.Veto.all(),
                snails=hep.diagram.Veto.massless(),
            ),
            name_prefix="D",
        )
        .diagrams[0]
    )
    check(tree, "tree", directory)
    contact = (
        model.process(["phi"], ["phi", "phi"])
        .generate_diagrams(
            loops=hep.diagram.Loops.total(0),
            topology=hep.diagram.TopologyRules(
                bridges=hep.diagram.Bridges.one_pi_in_loops(),
                self_energies=hep.diagram.Veto.all(),
                tadpoles=hep.diagram.Veto.all(),
                snails=hep.diagram.Veto.massless(),
            ),
            name_prefix="D",
        )
        .diagrams[0]
    )
    check(contact, "contact", directory)
    tadpole = (
        model.process(["phi"], [])
        .generate_diagrams(
            loops=hep.diagram.Loops.total(1),
            topology=hep.diagram.TopologyRules(
                max_vertices=1, self_loops=True, zero_flow_edges=True
            ),
            name_prefix="D",
        )
        .diagrams[0]
    )
    check(tadpole, "tadpole", directory)

    scalar = hep.Model(Path(__file__).parent / "fixtures/scalars_2p_3p.json")
    raised = next(
        d
        for d in scalar.process(["scalar_0"], ["scalar_0"])
        .generate_diagrams(
            loops=hep.diagram.Loops.total(1),
            restrict=hep.diagram.Restrict().only_vertices(
                ["V_2_SCALAR_00", "V_3_SCALAR_000"]
            ),
            topology=hep.diagram.TopologyRules(
                max_vertices=3,
                self_loops=False,
                bridges=hep.diagram.Bridges.one_pi_in_loops(),
                self_energies=hep.diagram.Veto.all(),
                tadpoles=hep.diagram.Veto.all(),
                snails=hep.diagram.Veto.massless(),
            ),
            name_prefix="D",
        )
        .diagrams
        if len(d.internal_edges) == 3
    )
    _, data = check(raised, "raised", directory)
    assert any(
        len(t["energies"]) > len(set(t["energies"]))
        for r in data["residues"]
        for t in r["terms"]
    )

    try:
        triangle.subgraph(edges=[triangle.internal_edges[0].id]).integrate_energy(
            method="ltd"
        )
    except hep.diagram.DiagramError:
        pass
    else:
        raise AssertionError("partial subgraph silently used its parent diagram")
    unsafe = hep.FeynmanDiagram.from_dot(
        model,
        (Path(__file__).parent / "fixtures/ltd_three_loop.dot")
        .read_text(encoding="utf-8")
        .replace("triple_box", "unsafe</script><script>throw 1</script>"),
    )
    unsafe_view = unsafe.integrate_energy(method="ltd").render()
    source = external_metrics_snapshot(unsafe_view).to_html()
    assert "</script><script>throw 1</script>" not in source
    repeated_view = ltd.render()
    repeated_source = external_metrics_snapshot(repeated_view).to_html()
    (directory / "ltd-multiple.html").write_text(
        repeated_source + repeated_source, encoding="utf-8"
    )
    print(
        "LtdRepresentation: native algebra, ordered routing, repeated poles and Marimo dispatch passed"
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
