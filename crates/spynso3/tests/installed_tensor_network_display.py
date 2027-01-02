"""Linnest renders executable networks without evaluating their source formula."""

import json
import re
import unittest
import xml.etree.ElementTree as ET
import sys
from collections import Counter
from pathlib import Path
from types import ModuleType
from unittest.mock import patch

from symbolica.core import Expression

E = Expression.parse
from symbolica.community.graph import (
    DiagramRender,
    DiagramView,
    LayoutSettings,
    RenderSettings,
    Stroke,
    Color,
    DrawOptions,
    LayoutAlgorithm,
)
from symbolica.community.tensor import (
    DisplaySettings,
    Representation,
    Tensor,
    TensorExpression,
    TensorName,
    TensorNetwork,
)


def fixture_linnest(owner, **kwargs):
    # Source-only control: fake compiler returns vector paths with known metrics.
    # Real typography is checked by the explicit optional typst-py harness.
    compiler = ModuleType("typst")
    calls = []

    def compile_labels(main, *, root, format):
        assert format == "svg"
        main, root = Path(main), Path(root)
        assert main.is_absolute() and root.is_absolute()
        assert main == root / "main.typ"
        assert {
            path.relative_to(root).as_posix()
            for path in root.rglob("*")
            if path.is_file()
        } == {"main.typ"}
        source = main.read_bytes().decode()
        assert "linnest-metrics:" in source
        calls.append(source)
        vector_page = (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 12">'
            '<path d="M1 1H23V11H1Z" fill="black"/>'
            '<a href="linnest-metrics:24,9,9,12"><rect width="1" height="1"/></a>'
            "</svg>"
        ).encode()
        return [vector_page] * (source.count("#pagebreak()") + 1)

    compiler.compile = compile_labels
    with patch.dict(sys.modules, {"typst": compiler}):
        result = owner.to_linnest(**kwargs)
    assert calls, "explicit outlined export did not use the fixture compiler"
    return result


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


def graph_labels(network):
    labels = {}
    for node in ET.fromstring(
        external_metrics_snapshot(network.render()).to_svg()
    ).iter():
        if node.attrib.get("data-linnet-kind") not in {"node", "edge"}:
            continue
        detail = json.loads(node.attrib["data-linnet-detail"])
        if "label-typst" in detail:
            labels[(node.attrib["data-linnet-kind"], node.attrib["data-linnet-id"])] = (
                detail["label-typst"]
            )
    return list(labels.values())


SVG = "{http://www.w3.org/2000/svg}"


def half_edges(svg):
    """The details, tooltips and labels of every half-edge, by ID.

    `rows` are those of the compact card, `pinned` those that pinning it adds.
    """
    root = ET.fromstring(svg)
    halves = {}
    for node in root.iter():
        if node.attrib.get("data-linnet-kind") != "halfedge":
            continue
        half = halves.setdefault(
            int(node.attrib["data-linnet-id"]),
            {"details": [], "titles": set(), "sides": set()},
        )
        half["details"].append(json.loads(node.attrib["data-linnet-detail"]))
        half["titles"].update(title.text for title in node.iter(f"{SVG}title"))
        if "data-linnet-half-edge-target" in node.attrib:
            half["sides"].add(node.attrib["data-linnet-half-edge-target"])
    for half in halves.values():
        # Every hit region of a half-edge carries the same details.
        assert all(detail == half["details"][0] for detail in half["details"])
        half["detail"] = half["details"][0]
        half["rows"] = dict(half["detail"]["properties"])
        half["pinned"] = dict(half["detail"]["expanded-properties"])
    return halves


def label_sources(network, **kwargs):
    """The MathML of every label of a drawing: nodes, edges and half-edges."""
    request = network.render(**kwargs).measurement_request()
    return [label["mathml"] for label in request["labels"]]


def edge_labels(svg):
    """The label in the middle of every tensor slot edge, by edge ID."""
    labels = {}
    for node in ET.fromstring(svg).iter():
        if node.attrib.get("data-linnet-kind") == "edge":
            detail = json.loads(node.attrib["data-linnet-detail"])
            if "label-mathml" in detail:
                labels[detail["edge"]] = detail["label-mathml"]
    return labels


def quark_contraction(dual_first=False):
    # The color fundamental is not self-dual: the two tensors own dual slots.
    quark = Representation.cof(3)
    ket = TensorName("network_half_edges::ket")(quark)
    bra = TensorName("network_half_edges::bra")(quark.dual())
    factors = (bra("i"), ket("i")) if dual_first else (ket("i"), bra("i"))
    return (factors[0] * factors[1]).to_network()


class NetworkDisplayTests(unittest.TestCase):
    def test_half_edge_ids_keep_the_edge_labels(self):
        network = quark_contraction()
        before = network.to_dot()

        def drawing(**kwargs):
            svg = external_metrics_snapshot(network.render(**kwargs)).to_svg()
            return half_edges(svg), edge_labels(svg)

        plain, midpoints = drawing()
        self.assertEqual(len(midpoints), 1, "one contraction")
        self.assertIn("Input", {half["detail"]["chip"] for half in plain.values()})
        for half in plain.values():
            self.assertEqual(half["sides"], set(), "no labels by default")
        ids, labelled_midpoints = drawing(show_half_edge_index=True)
        self.assertEqual(labelled_midpoints, midpoints)
        self.assertEqual(ids.keys(), plain.keys())
        for hedge, half in ids.items():
            # Expression dependencies are labelled as well as tensor slots.
            self.assertEqual(half["sides"], {half["detail"]["flow"]})
            self.assertEqual(half["detail"], plain[hedge]["detail"])

        default = label_sources(network)
        labels = label_sources(network, show_half_edge_index=True)
        # The IDs come on top of the node and edge labels, which stay as drawn.
        added = Counter(labels) - Counter(default)
        self.assertEqual(Counter(default) - Counter(labels), Counter())
        self.assertCountEqual(
            [re.findall(r"<mi>h</mi><mn>(\d+)</mn>", label) for label in added],
            [[str(hedge)] for hedge in plain],
        )
        self.assertEqual(sum(added.values()), len(plain))
        for midpoint in midpoints.values():
            self.assertEqual(default.count(midpoint), 1)
            self.assertEqual(labels.count(midpoint), 1)
        self.assertEqual(network.to_dot(), before)

    def test_contracted_half_edges_keep_the_duality_of_their_tensor(self):
        for dual_first in (False, True):
            network = quark_contraction(dual_first)
            halves = half_edges(external_metrics_snapshot(network.render()).to_svg())
            slots = {
                half["pinned"]["Node"].rsplit(" ", 1)[1]: half
                for half in halves.values()
                if "Slot" in half["pinned"]
            }
            self.assertEqual(slots.keys(), {"ket", "bra"})
            for name, duality in (("ket", "base"), ("bra", "dual")):
                half, other = slots[name], slots["bra" if name == "ket" else "ket"]
                detail = half["detail"]
                # The card itself: one row, without any row of the edge.
                index = detail["chip"]
                representation = "cof*(3)" if duality == "dual" else "cof(3)"
                self.assertEqual(detail["badge"], representation)
                self.assertEqual(detail["context"], f"{name} · slot 0")
                self.assertEqual(
                    detail["properties"], [["Duality", f"{duality} · dual pairing"]]
                )
                # Pinning it adds the exact slot, its node and the other half-edge.
                slot = f"cof(3, {index})"
                self.assertEqual(
                    half["pinned"],
                    {
                        "Slot": f"dind({slot})" if duality == "dual" else slot,
                        "Node": f"{detail['node']} · Stored tensor {name}",
                        "Pair": f"h{other['detail']['half-edge']}",
                    },
                )
                # The tooltip names the half-edge in one line.
                title = (
                    f"Half-edge {detail['half-edge']} · {name} · {detail['flow']}"
                    f" · slot 0 · {index} · {representation} · {duality}"
                )
                self.assertEqual(half["titles"], {title})
            self.assertEqual(
                slots["ket"]["detail"]["chip"], slots["bra"]["detail"]["chip"]
            )
            self.assertEqual(
                {slots[name]["detail"]["flow"] for name in slots}, {"source", "sink"}
            )
            # Expression dependencies name their role and nothing else.
            for half in halves.values():
                if "Slot" not in half["pinned"]:
                    role = {"source": "Output", "sink": "Input"}[half["detail"]["flow"]]
                    self.assertEqual(half["detail"]["chip"], role)
                    self.assertEqual((half["rows"], half["pinned"]), ({}, {}))

    def test_stored_tensors_keep_the_written_slot_positions(self):
        e = Representation.euc(2)
        A = TensorName("network_written_slots::A")

        def indices(slots):
            return [int(index) for index in re.findall(r"euc\(2,\s*(\d+)\)", slots)]

        for written in ((9, 2), (2, 9), (9, 2, 5)):
            tensor = A(*(e(index) for index in written))
            stored = Tensor.dense(tensor, [1.0] * 2 ** len(written))
            # Stored data and the parsed expression number the slots as they were
            # written. Algebra orders the axes of its named result itself, here
            # those that a zero only declares.
            for name, network, expected in (
                ("dense", TensorNetwork(stored), written),
                ("sparse", TensorNetwork(Tensor.sparse(tensor, float)), written),
                ("symbolic", tensor.to_network(), written),
                ("zero", (tensor * 0).to_network(), sorted(written)),
            ):
                with self.subTest(written=written, network=name):
                    svg = external_metrics_snapshot(network.render()).to_svg()
                    slots = {}
                    for half in half_edges(svg).values():
                        place = re.fullmatch(
                            r"(?:A|Stored tensor) · slot (\d+)",
                            half["detail"]["context"],
                        )
                        if place:
                            slots[int(place[1])] = half["pinned"]["Slot"]
                    self.assertEqual(sorted(slots), list(range(len(written))))
                    self.assertEqual(
                        [index for at in sorted(slots) for index in indices(slots[at])],
                        list(expected),
                    )
                    listed = [
                        dict(
                            json.loads(node.attrib["data-linnet-detail"])[
                                "expanded-properties"
                            ]
                        )
                        for node in ET.fromstring(svg).iter()
                        if node.attrib.get("data-linnet-kind") == "node"
                    ]
                    listed = {rows["Slots"] for rows in listed if "Slots" in rows}
                    self.assertEqual(len(listed), 1)
                    self.assertEqual(indices(listed.pop()), list(expected))

    def test_computed_results_report_storage_axes(self):
        rep = Representation.euc(2)
        A, B = (TensorName(f"network_computed_axes::{name}")(rep, rep) for name in "AB")
        values = [1.0, 2.0, 3.0, 4.0]
        network = Tensor.dense(A, values)(1, 2) * Tensor.dense(B, values)(2, 3)

        def places(value):
            """The place and the exact slot of every half-edge of a tensor."""
            svg = external_metrics_snapshot(value.render()).to_svg()
            return sorted(
                (half["detail"]["context"], half["pinned"]["Slot"])
                for half in half_edges(svg).values()
                if "Slot" in half["pinned"]
            )

        written = [
            ("A · slot 0", "euc(2, 1)"),
            ("A · slot 1", "euc(2, 2)"),
            ("B · slot 0", "euc(2, 2)"),
            ("B · slot 1", "euc(2, 3)"),
        ]
        self.assertEqual(places(network), written)
        # Written slots give way to the storage axes of the computed result.
        stepped = network.step()
        network.execute()
        # The product is not symmetric, so its components tell the axes apart.
        result = network.result_tensor()
        self.assertEqual(
            [[result[row, column] for column in range(2)] for row in range(2)],
            [[7.0, 10.0], [15.0, 22.0]],
        )
        for computed in (stepped, network):
            self.assertEqual(
                places(computed),
                [("Result · axis 0", "euc(2, 1)"), ("Result · axis 1", "euc(2, 3)")],
            )

    def test_settings_apply_to_every_network_label(self):
        rep = Representation.mink(4)
        p = TensorName("network_settings::p")(rep)
        q = TensorName("network_settings::q")(rep)
        index = E("gammalooprs::hedge(2,1)")
        network = (p(index) * q(index)).to_network()

        def shown(**kwargs):
            """All labels, the edge label, and the index each half-edge reports."""
            svg = external_metrics_snapshot(network.render(**kwargs)).to_svg()
            (midpoint,) = edge_labels(svg).values()
            slots = [
                half for half in half_edges(svg).values() if "Slot" in half["pinned"]
            ]
            self.assertEqual(len(slots), 2)
            (reported,) = {half["detail"]["chip"] for half in slots}
            for half in slots:
                # The exact slot keeps the source index, whatever its label is.
                self.assertEqual(half["pinned"]["Slot"], "mink(4, hedge(2, 1))")
                for title in half["titles"]:
                    self.assertIn(f" · slot 0 · {reported} · mink(4) · ", title)
            return label_sources(network, **kwargs), midpoint, reported

        default = shown()
        self.assertEqual(shown(settings=DisplaySettings()), default)
        labels, midpoint, reported = default
        self.assertIn("<mi>ρ</mi>", midpoint)
        self.assertEqual(reported, "ρ")
        self.assertNotIn("mink", "".join(labels))
        for ids in (False, True):
            # Edges and half-edges take the same symbol from one alias pool. The
            # nodes keep their names, since the edges show their indices.
            labels, midpoint, reported = shown(
                settings=DisplaySettings(index_style="graph"),
                show_half_edge_index=ids,
            )
            self.assertNotRegex("".join(labels), "[ρ𝜌]")
            self.assertRegex(midpoint, r"<msub>.*2")
            self.assertEqual(reported, "μ₂")
            for name in ("p", "q"):
                self.assertIn(f"<mrow><mi>{name}</mi></mrow>", labels)
            labels, midpoint, reported = shown(
                settings=DisplaySettings(show_dimensions=True),
                show_half_edge_index=ids,
            )
            self.assertIn("mink", midpoint)
            self.assertRegex(midpoint, "[ρ𝜌]")
            self.assertEqual(reported, "ρ")

    def test_half_edge_modes_reach_every_export(self):
        network = quark_contraction()
        options = {
            "settings": DisplaySettings(show_dimensions=True),
            "show_half_edge_index": True,
        }
        html = network.to_html(**options)
        self.assertIn('class="linnet-half-edge-label"', html)
        self.assertIn('data-linnet-kind="halfedge"', html)
        self.assertNotIn('class="linnet-half-edge-label"', network.to_html())
        source = fixture_linnest(network, **options)
        self.assertIn("linnet-half-edge-label", source)
        self.assertNotIn("linnet-half-edge-label", fixture_linnest(network))
        for method in (network.render, network.to_html, network.to_linnest):
            with self.assertRaisesRegex(ValueError, "index_style must be"):
                method(settings=DisplaySettings(index_style="greek"))
            with self.assertRaises(TypeError):
                method(settings={"index_style": "graph"})
            with self.assertRaises(TypeError):
                method(None, True)
            # A slot edge is one tensor index, which labels the edge itself.
            with self.assertRaisesRegex(TypeError, "show_tensor_indices"):
                method(show_tensor_indices=True)

    def test_half_edge_labels_follow_the_theme(self):
        svg = external_metrics_snapshot(
            quark_contraction().render(show_half_edge_index=True)
        ).to_svg()
        root = ET.fromstring(svg)
        self.assertIn('class="linnet-half-edge-leader"', svg)
        styles = "".join(root.itertext())
        self.assertRegex(
            styles,
            r"\.linnet-half-edge-label \.linnet-math-label\{color:light-dark\(",
        )
        paints = set()
        for node in root.iter():
            for paint in ("fill", "stroke"):
                color = node.get(paint, "")
                if color.startswith("#"):
                    paints.add(color)
                    self.assertIn(f'[{paint}="{color}"]{{{paint}:light-dark(', styles)
        self.assertIn("#6d597a", paints)

    def test_native_svg_keeps_the_expression_hierarchy(self):
        rep = Representation.euc(2)
        A = TensorName("network_layout_tests::A")(rep, rep, rep)
        p = TensorName.vector("network_layout_tests::p")(rep)
        q = TensorName.vector("network_layout_tests::q")(rep)
        network = (A("i", "j", "k") * p("i") * q("j") / (p * p)).to_network()
        before = network.to_dot()
        root = ET.fromstring(external_metrics_snapshot(network.render()).to_svg())
        centers, edges = {}, {}
        for element in root.iter():
            kind = element.attrib.get("data-linnet-kind")
            if kind not in {"node", "edge"}:
                continue
            detail = json.loads(element.attrib["data-linnet-detail"])
            if kind == "edge":
                edges[detail["edge"]] = detail
                continue
            transform = re.fullmatch(
                r"translate\(([-\d.]+) ([-\d.]+)\)",
                element.attrib.get("transform", ""),
            )
            rect = element.find("{http://www.w3.org/2000/svg}rect")
            if transform and rect is not None:
                centers[detail["node"]] = (
                    float(transform[1]) + float(rect.attrib["width"]) / 2,
                    float(transform[2]) + float(rect.attrib["height"]) / 2,
                )
        dependencies = [
            edge for edge in edges.values() if edge["title"] == "Expression dependency"
        ]
        self.assertTrue(dependencies)
        for edge in dependencies:
            # SVG y increases downward: every input belongs below its operator.
            self.assertGreater(centers[edge["source"]][1], centers[edge["sink"]][1])
        # A contraction must not turn siblings into successive dependency ranks.
        children = {}
        for edge in dependencies:
            children.setdefault(edge["sink"], []).append(edge["source"])
        for siblings in children.values():
            for sibling in siblings[1:]:
                self.assertAlmostEqual(
                    centers[sibling][1], centers[siblings[0]][1], delta=0.001
                )
        self.assertEqual(network.to_dot(), before)

    def test_execution_summary_tracks_remaining_work_without_executing(self):
        rep = Representation.euc(2)
        tensor = Tensor.dense(
            TensorName("network_status_tests::A")(rep, rep), [1.0, 2.0, 3.0, 4.0]
        )
        network = tensor("i", "j") * tensor("j", "k") * tensor("k", "l")

        def summary(value):
            before = value.to_dot()
            status = value.status
            html = external_metrics_snapshot(value.render()).to_html()
            self.assertEqual(value.to_dot(), before)
            text = re.search(r'class="spenso-network-status".*?</div>', html).group()
            self.assertIn(f'data-complete="{str(status.complete).lower()}"', text)
            for count, noun in (
                (status.nodes, "node"),
                (status.operations, "operation"),
                (status.contractions, "contraction"),
            ):
                self.assertIn(f"{count} {noun}" + ("" if count == 1 else "s"), text)
            self.assertIn("Graph reduced" if status.complete else "Pending", text)
            return status

        initial = summary(network)
        stepped = network.step()
        partial = summary(stepped)
        self.assertLess(partial.contractions, initial.contractions)
        self.assertFalse(partial.complete)
        stepped.execute()
        self.assertTrue(summary(stepped).complete)
        self.assertFalse(summary(network).complete)
        # A single stored tensor can still have a pending self-contraction.
        self.assertFalse(summary(tensor.reindex("i", "i")).complete)
        # A library leaf is structurally reduced without being materialized by display.
        self.assertTrue(summary(TensorExpression.dirac_gamma(4).to_network()).complete)

    def test_edge_slots_use_representation_alphabets(self):
        gamma = TensorExpression.dirac_gamma(4)(1, 2, 1).to_network()
        labels = graph_labels(gamma)
        # label-typst is a complete content expression, including math delimiters.
        self.assertCountEqual(labels, ["$a$", "$b$", "$mu$", "$γ$"])
        ET.fromstring(external_metrics_snapshot(gamma.render()).to_svg())

        # Primary half-edges hedge(0..7, 1) take the eight Minkowski letters
        # without subscripts.
        rep = Representation.mink(4)
        p = TensorName("network_slot_labels::p")(rep)
        q = TensorName("network_slot_labels::q")(rep)
        network = (
            p(E("gammalooprs::hedge(2,1)")) * q(E("gammalooprs::hedge(3,1)"))
        ).to_network()
        labels = graph_labels(network)
        self.assertIn("$rho$", labels)
        self.assertIn("$sigma$", labels)
        ET.fromstring(external_metrics_snapshot(network.render()).to_svg())

    def test_registered_names_and_typed_inspection(self):
        spinor = Representation.bis(4)
        jbar = TensorName("network_details::Jbar", print={"typst": "macron(J)"})(spinor)
        gamma = TensorExpression.dirac_gamma(4)
        network = (jbar(1) * gamma(1, 2, 1)).to_network()
        self.assertIn("$macron(J)$", graph_labels(network))
        root = ET.fromstring(external_metrics_snapshot(network.render()).to_svg())
        details = [
            json.loads(node.attrib["data-linnet-detail"])
            for node in root.iter()
            if "data-linnet-detail" in node.attrib
        ]
        titles = {detail.get("title") for detail in details}
        self.assertTrue(
            {
                "Product",
                "Stored tensor",
                "Library tensor",
                "Tensor contraction",
                "Free tensor slot",
                "Expression dependency",
                "Network output",
            }
            <= titles
        )
        tensor = next(
            detail
            for detail in details
            if dict(detail.get("expanded-properties", [])).get("Tensor name")
            == "network_details::Jbar"
        )
        self.assertEqual((tensor["chip"], tensor["badge"]), ("Jbar", "rank 1"))
        self.assertRegex(
            tensor["context"], r"^Stored tensor · \w+ Symbolic \(\d+\) · 4$"
        )
        self.assertEqual(tensor["properties"], [])
        self.assertEqual(tensor["summary"], f"Jbar · rank 1 · {tensor['context']}")
        pinned = dict(tensor["expanded-properties"])
        self.assertRegex(pinned["Storage"], r"^\w+ · Symbolic · \d+ components$")
        self.assertEqual(pinned["Slots"], "bis(4, 1)")
        contraction = next(
            detail for detail in details if detail.get("title") == "Tensor contraction"
        )
        # The viewer names the half-edges of an edge, which therefore has one row.
        self.assertEqual(contraction["badge"], "bis(4)")
        self.assertEqual(
            contraction["properties"], [["Duality", "self-dual · (+, +, +, +)"]]
        )
        self.assertTrue(
            any(
                "Stored tensor" in (node.text or "")
                for node in root.iter("{http://www.w3.org/2000/svg}title")
            )
        )

    def test_brackets_protect_open_occurrences_and_disappear_after_indexing(self):
        rep = Representation.mink(4)
        p = TensorName("bracket_slots::p")(rep)
        q = TensorName("bracket_slots::q")(rep)
        dyad = p.outer(p)
        self.assertEqual(dyad.rank, 2)
        self.assertIn("bracket(", str(dyad.to_expression()))
        indexed = dyad("mu", "nu")
        self.assertEqual(indexed.rank, 2)
        self.assertEqual(
            indexed.to_expression(), p("mu").to_expression() * p("nu").to_expression()
        )
        for left, right in [(p, q), (q, p)]:
            product = left.outer(right)
            self.assertEqual(
                product("mu", "nu").to_expression(),
                left("mu").to_expression() * right("nu").to_expression(),
            )
        imported = TensorExpression(
            TensorNetwork.bracket()(p("mu").to_expression(), q("nu").to_expression())
        )
        self.assertEqual(
            imported.to_expression(), p("mu").to_expression() * q("nu").to_expression()
        )
        summed = (p("mu") + q("mu")).outer(p("nu"))
        self.assertEqual(
            summed.to_expression(),
            (p("mu").to_expression() + q("mu").to_expression())
            * p("nu").to_expression(),
        )

    def test_graph_tracks_execution_while_source_expression_is_preserved(self):
        rep = Representation.euc(2)
        tensor = Tensor.dense(
            TensorName("network_display_tests::A")(rep, rep), [1.0, 2.0, 3.0, 4.0]
        )
        network = tensor("i", "j") * tensor("j", "k")
        expression = network.expression().to_expression()
        before = network.to_dot()
        html = external_metrics_snapshot(network.render()).to_html()
        self.assertRegex(before, r'tree = "[0-9A-Za-z]+"')
        # Numeric-leading tree IDs must not become extra DOT nodes.
        node_ids = set(
            re.findall(r'data-linnet-kind="node" data-linnet-id="(\d+)"', html)
        )
        self.assertEqual(node_ids, {"0", "1", "2"})
        self.assertIn("TensorNetwork", html)
        self.assertIn('data-linnet-kind="node"', html)
        self.assertIn('data-linnet-kind="edge"', html)
        self.assertEqual(network.to_dot(), before)
        network.execute()
        self.assertNotEqual(network.to_dot(), before)
        self.assertIn("<svg", external_metrics_snapshot(network.render()).to_html())
        self.assertTrue(callable(network._mime_))
        self.assertTrue(callable(network._repr_mimebundle_))
        self.assertEqual(network.expression().to_expression(), expression)
        self.assertEqual(list(network.result_tensor()), [7.0, 10.0, 15.0, 22.0])

    def test_scalar_sum_and_library_nodes_render(self):
        rep = Representation.mink(4)
        p, q = (
            TensorName(f"network_display_tests::{name}")(rep) for name in ("p", "q")
        )
        for network in (
            TensorNetwork(E("2")),
            (p("mu") + q("mu")).to_network(),
            (p("mu") * q("mu")).to_network(),
            TensorExpression.dirac_gamma(4)("a", "b", "mu").to_network(),
        ):
            with self.subTest(network=repr(network)):
                svg = external_metrics_snapshot(network.render()).to_svg()
                self.assertIn("data-linnet-interactive", svg)
                self.assertIn("spenso-network-svg", svg)
                self.assertIn("light-dark", svg)
                # Every emitted default paint must participate in theme switching,
                # including operator backgrounds and Linnest's arrowheads.
                root = ET.fromstring(svg)
                styles = "".join(root.itertext())
                for node in root.iter():
                    for paint in ("fill", "stroke"):
                        color = node.get(paint, "")
                        if color.startswith("#"):
                            self.assertIn(
                                f'[{paint}="{color}"]{{{paint}:light-dark(', styles
                            )

    def test_configured_snapshot_has_rich_display_and_is_stable(self):
        network = TensorNetwork(E("2 + x"))
        config = RenderSettings(
            title="Configured graph",
            layouts=LayoutSettings(algorithm=LayoutAlgorithm.Dot),
            drawing=DrawOptions(
                edge_stroke=Stroke(paint=Color("#123456"), thickness=2)
            ),
        )
        view = network.render(config=config)
        self.assertIsInstance(view, DiagramView)
        drawing = external_metrics_snapshot(view)
        self.assertIsInstance(drawing, DiagramRender)
        svg, html = drawing.to_svg(), drawing.to_html()
        self.assertIn("#123456", svg)
        self.assertIn("spenso-network", html)
        self.assertEqual(drawing._repr_svg_(), svg)
        self.assertEqual(drawing._repr_html_(), html)
        self.assertEqual(drawing._mime_(), ("text/html", html))
        with self.assertRaisesRegex(ValueError, "outlined labels"):
            drawing.to_linnest()
        network.execute()
        self.assertEqual(drawing.to_html(), html)
        self.assertEqual(drawing.to_svg(), svg)
        self.assertEqual(view.measured().to_svg(), svg)
        self.assertEqual(config.layouts.pass_count, 1)
        config.title = "changed"
        self.assertEqual(drawing.to_svg(), svg)
        with self.assertRaises(ValueError):
            DrawOptions(node_radius=-1)
        with self.assertRaises(TypeError):
            external_metrics_snapshot(network.render(config={"title": "obsolete"}))

    def test_linnet_configuration_and_portable_source(self):
        network = TensorExpression.dirac_gamma(4)("a", "b", "mu").to_network()
        config = RenderSettings(title="Network preview")
        source = fixture_linnest(network, config=config)
        self.assertIn("#image(bytes(", source)
        self.assertNotIn("@preview", source)
        self.assertNotIn("digraph", source)
        self.assertNotIn("network-dot", source)
        # The source embeds the complete SVG with the fixture compiler's vector labels.
        self.assertIn("<svg", source)
        self.assertIn(
            "<svg", external_metrics_snapshot(network.render(config=config)).to_svg()
        )
        self.assertIn("<math", network.expression().to_html())


if __name__ == "__main__":
    unittest.main()
