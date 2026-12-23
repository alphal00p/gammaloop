"""All Community graph owners honor the same advanced rendering settings."""

import json
import unittest
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path
from tempfile import TemporaryDirectory

from rendering_metrics import external_metrics_snapshot
from symbolica import E
from symbolica.community import graph, hepkit, tensor


class NativeSvgPages(HTMLParser):
    def __init__(self, source):
        super().__init__()
        self.pages = []
        self.feed(source)

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "svg" and attrs.get("data-linnet-renderer") == "native":
            self.pages.append(attrs)


class CommunityRenderingTests(unittest.TestCase):
    def test_advanced_styles_and_snapshots_across_owners(self):
        diagram = (
            hepkit.Model.phi3()
            .process(["phi"], ["phi", "phi"])
            .amplitude(loops=hepkit.diagram.Loops.total(0))
            .generate()
            .build()
            .diagrams[0]
        )
        network = tensor.TensorNetwork(E("x+2"))
        for owner in (diagram, network):
            with self.subTest(owner=type(owner).__name__):
                settings = graph.RenderSettings(
                    layouts=graph.LayoutSettings(impred_steps=1).then(impred_steps=1),
                    drawing=graph.DrawOptions(
                        node_fill=graph.Color("#123456"),
                        edge_stroke=graph.Stroke(
                            paint=graph.Color("#246813"), thickness=graph.Length.pt(2)
                        ),
                    ),
                )
                view = owner.render(config=settings)
                self.assertIs(type(view), graph.DiagramView)
                result = external_metrics_snapshot(view)
                self.assertIs(type(result), graph.DiagramRender)
                settings.drawing = graph.DrawOptions(node_fill=graph.Color("#abcdef"))
                svg = result.to_svg()
                self.assertIn("#123456", svg)
                self.assertIn("#246813", svg)
                self.assertNotIn("#abcdef", svg)
                self.assertIn(
                    "prefers-color-scheme:dark"
                    if owner is diagram
                    else "color-scheme:light dark",
                    svg,
                )
                self.assertEqual(result.to_svg(), svg)
                details = [
                    json.loads(element.attrib["data-linnet-detail"])
                    for element in ET.fromstring(svg).iter()
                    if element.get("data-linnet-kind") == "edge"
                ]
                self.assertTrue(details)
                if owner is diagram:
                    self.assertTrue(
                        any(item.get("particle") == "phi" for item in details)
                    )

    def test_all_owners_preserve_native_snapshots_and_exports(self):
        diagrams = (
            hepkit.Model.phi3()
            .process(["phi", "phi"], ["phi", "phi"])
            .amplitude(loops=hepkit.diagram.Loops.total(0))
            .generate()
            .build()
            .diagrams
        )
        diagram = diagrams[0]
        generic = diagram.to_graph()
        owners = (
            (generic, 1),
            (generic.full_subgraph(), 1),
            (diagram, 1),
            (tensor.TensorNetwork(E("x+2")), 1),
            (hepkit.Amplitude([diagrams[0], diagrams[1]]), 2),
        )
        self.assertFalse(hasattr(hepkit, "AmplitudeRender"))
        with TemporaryDirectory() as directory:
            root = Path(directory)
            settings = graph.RenderSettings(
                layouts=graph.LayoutSettings(impred_steps=1).then(impred_steps=1)
            )
            results = [
                (external_metrics_snapshot(owner.render(config=settings)), pages)
                for owner, pages in owners
            ]
            for index, (result, count) in enumerate(results):
                with self.subTest(owner=type(owners[index][0]).__name__):
                    self.assertIs(type(result), graph.DiagramRender)
                    pages = result.to_svg_pages()
                    self.assertEqual(len(pages), count)
                    # Script comments can contain "<svg". Match the ordered native
                    # roots and their viewport attributes to the standalone pages.
                    html_pages = NativeSvgPages(result.to_html()).pages
                    self.assertEqual(len(html_pages), count)
                    self.assertEqual(
                        html_pages,
                        [
                            attrs
                            for page in pages
                            for attrs in NativeSvgPages(page).pages
                        ],
                    )
                    if count == 1:
                        self.assertIn("<svg", result._repr_svg_())
                    else:
                        self.assertIsNone(result._repr_svg_())
                    self.assertEqual(result._mime_(), ("text/html", result.to_html()))
                    if count > 1:
                        with self.assertRaisesRegex(ValueError, f"{count} pages"):
                            result.to_svg()
                    output = root / str(index)
                    self.assertEqual(
                        len(result.save_pages(output, format="svg")), count
                    )
                    with self.assertRaisesRegex(RuntimeError, "outlined labels"):
                        result.save(output / "all.pdf")
                    with self.assertRaisesRegex(RuntimeError, "outlined labels"):
                        result.save_pages(output, format="png")
            self.assertEqual(len(results[-1][0].diagrams), 2)
            self.assertTrue(
                all(
                    type(child) is graph.DiagramRender
                    for child in results[-1][0].diagrams
                )
            )

    def test_advanced_momentum_arrows_and_live_selector_views(self):
        diagram = (
            hepkit.Model.phi3()
            .process(["phi"], ["phi", "phi"])
            .amplitude(loops=hepkit.diagram.Loops.total(0))
            .generate()
            .build()
            .diagrams[0]
        )
        seen = []

        def select(edge):
            self.assertIs(type(edge), graph.Edge)
            self.assertIn("particle", edge.data)
            seen.append(edge.index)
            return graph.EdgeDrawing(
                style={"stroke": graph.Stroke(paint=graph.Color("#123456"))}
            )

        result = diagram.render(
            config=graph.RenderSettings(
                layouts=graph.LayoutSettings(impred_steps=1).then(impred_steps=1),
                selectors=graph.DrawingSelectors(edge=select),
            ),
            style=hepkit.diagram.DiagramStyle(show_momentum=True, momentum_arrows=True),
        )
        self.assertEqual(len(seen), len(diagram.edges))
        result = external_metrics_snapshot(result)
        self.assertIn("#123456", result.to_svg())
        result.to_svg()
        self.assertEqual(len(seen), len(diagram.edges))


if __name__ == "__main__":
    unittest.main()
