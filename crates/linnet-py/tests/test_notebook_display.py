"""Structural results display natively in notebooks, without manual drawing selectors."""

import re
import unittest
from html.parser import HTMLParser

from rendering_metrics import external_metrics_snapshot
from symbolica.community import graph as g

SOURCE_PAINT = "#2563eb"
TARGET_PAINT = "#0f766e"
CUT_PAINT = "#dc2626"
VOID_ELEMENTS = {"br", "hr", "img", "input", "meta", "link", "col", "wbr"}
EMBEDDED_ASSETS = re.compile(r"<(style|script)\b[^>]*>.*?</\1>", re.DOTALL)


class _BalancedHtml(HTMLParser):
    """Record unbalanced tags; a well-formed card closes every element it opens."""

    def __init__(self):
        super().__init__()
        self.stack = []
        self.errors = []
        self.text = []

    def handle_starttag(self, tag, attrs):
        if tag not in VOID_ELEMENTS:
            self.stack.append(tag)

    def handle_endtag(self, tag):
        if not self.stack or self.stack.pop() != tag:
            self.errors.append(tag)

    def handle_data(self, data):
        self.text.append(data)


def svg(view):
    """Return the drawn markup without the embedded stylesheets and interaction script.

    The interaction assets name the palette's cut and selection colors, so paint
    checks only inspect drawn elements.
    """
    return EMBEDDED_ASSETS.sub("", external_metrics_snapshot(view).to_svg())


class NotebookDisplayTests(unittest.TestCase):
    def setUp(self):
        self.graph = g.build(
            *map(g.node, "sabt"),
            g.edge(g.source("s"), "sa", g.sink("a")),
            g.edge(g.source("a"), "at", g.sink("t")),
            g.edge(g.source("s"), "sb", g.sink("b")),
            g.edge(g.source("b"), "bt", g.sink("t")),
        )
        gluon = g.EdgeSignature("g")
        self.plan = g.Theory([[gluon] * 3]).query(
            g.Legs([(1, gluon), (2, gluon)]), loops=range(3)
        )

    def assert_well_formed(self, html):
        parser = _BalancedHtml()
        parser.feed(html)
        parser.close()
        self.assertEqual(parser.errors, [])
        self.assertEqual(parser.stack, [])
        return "".join(parser.text)

    def assert_theme_neutral(self, html):
        self.assertIn("border-collapse:collapse", html)
        self.assertIn("color:inherit", html)
        self.assertIn("opacity:", html)
        self.assertNotIn("#", html, "summaries inherit their colors from the theme")
        self.assertNotIn("<script", html)

    def assert_graph_display(self, value):
        self.assertFalse(hasattr(value, "_repr_html_"))
        self.assertFalse(hasattr(value, "_repr_svg_"))
        self.assertTrue(callable(value._mime_))
        bundle = value._repr_mimebundle_(include=["text/plain"])
        self.assertEqual(set(bundle), {"text/plain"})
        self.assertIn("DiagramView", bundle["text/plain"])

    def test_cut_partition_draws_its_sides_and_dashed_cutset(self):
        cuts = self.graph.all_cuts(["s"], ["t"])
        cut = next(cut for cut in cuts if {e.name for e in cut.edges} == {"sa", "sb"})
        self.assert_graph_display(cut)
        drawing = svg(cut.render())
        for paint in (SOURCE_PAINT, TARGET_PAINT, CUT_PAINT):
            self.assertIn(paint, drawing)
        self.assertIn("stroke-dasharray", drawing)
        self.assertIn("<mtext>sa</mtext>", drawing)
        self.assertIn("<mtext>sb</mtext>", drawing)
        self.assertNotIn("<mtext>at</mtext>", drawing)
        self.assertIn("Cut (2 edges): sa, sb", drawing)

        # The caller's title wins, and selectors still fill fields the cut leaves unset.
        labelled = svg(
            cut.render(
                config=g.RenderSettings(
                    title="Chosen cut",
                    selectors=g.DrawingSelectors(
                        edge=lambda edge: g.EdgeDrawing(
                            label=g.TextLabel("x" + edge.name)
                        )
                    ),
                )
            )
        )
        self.assertIn("Chosen cut", labelled)
        self.assertNotIn("Cut (2 edges)", labelled)
        self.assertIn("<mtext>xat</mtext>", labelled)
        self.assertIn("<mtext>sa</mtext>", labelled)

        # Rendering never mutates the owner graph's drawing records.
        self.assertNotIn(CUT_PAINT, svg(self.graph.render()))

    def test_cycle_highlights_its_filter_with_a_default_title(self):
        cycles, _ = self.graph.cycle_basis()
        cycle = cycles[0]
        self.assert_graph_display(cycle)
        drawing = svg(cycle.render())
        self.assertIn('class="linnet-subgraph"', drawing)
        self.assertIn("Cycle (4 edges)", drawing)
        self.assertIn("Loop", svg(cycle.render(config=g.RenderSettings(title="Loop"))))
        untitled = svg(cycle.render(config=g.RenderSettings(title=None)))
        self.assertNotIn("Cycle (4 edges)", untitled)

    def test_diagram_labels_edges_by_field(self):
        diagram = next(d for d in self.plan.diagrams() if d.loops == 1)
        self.assert_graph_display(diagram)
        drawing = svg(diagram.render())
        self.assertIn("<mtext>g</mtext>", drawing)
        self.assertIn(
            f"1 loop · |Aut| = {diagram.symmetry_factor()}",
            drawing.replace("&#183;", "·"),
        )
        self.assertIn(
            "Mine", svg(diagram.render(config=g.RenderSettings(title="Mine")))
        )

    def test_counts_summarize_totals_and_loop_orders(self):
        counts = self.plan.count()
        html = counts._repr_html_()
        text = self.assert_well_formed(html)
        self.assert_theme_neutral(html)
        self.assertIn("completed" if counts.complete else "incomplete", text)
        self.assertIn("Total", text)
        self.assertIn("∑ 1/|Aut(D)|", text)
        self.assertEqual(sorted(counts.per_loop), [1, 2])
        for loops, per_loop in counts.per_loop.items():
            self.assertIn(f'<th scope="row">{loops}</th>', html)
            self.assertIn(f"<td>{per_loop.diagrams}</td>", html)
        self.assertIn(f"<td>{counts.sum_inv_aut}</td>", html)
        self.assertEqual(repr(counts).split("(")[0], "Counts")

        loop = counts.per_loop[1]
        loop_html = loop._repr_html_()
        loop_text = self.assert_well_formed(loop_html)
        self.assert_theme_neutral(loop_html)
        for label in ("Skeletons", "Diagrams", "∑ 1/|Aut(D)|"):
            self.assertIn(label, loop_text)
        self.assertIn(f"<td>{loop.sum_inv_aut}</td>", loop_html)

        class Printer:
            def text(self, value):
                self.value = value

        for value in (counts, loop):
            printer = Printer()
            value._repr_pretty_(printer, False)
            self.assertEqual(printer.value, repr(value))

    def test_incomplete_counts_are_marked(self):
        counts = self.plan.count(run=g.Run(progress=lambda _: False))
        if counts.complete:
            self.skipTest("the query completed before its first progress report")
        self.assertIn("incomplete", counts._repr_html_())

    def test_isomorphism_and_automorphism_cards(self):
        square = g.build(
            *map(g.node, "abcd"),
            g.edge(g.source("a"), "ab", g.sink("b")),
            g.edge(g.source("b"), "bc", g.sink("c")),
            g.edge(g.source("c"), "cd", g.sink("d")),
            g.edge(g.source("d"), "da", g.sink("a")),
        )
        iso = square.isomorphism_to(square)
        html = iso._repr_html_()
        text = self.assert_well_formed(html)
        self.assert_theme_neutral(html)
        for kind in ("Nodes", "Edges", "Half-edges"):
            self.assertIn(kind, text)
        self.assertIn(", ".join(f"{i}→{j}" for i, j in enumerate(iso.half_edges)), text)

        rotation = square.automorphism_generators()[0]
        html = rotation._repr_html_()
        text = self.assert_well_formed(html)
        self.assert_theme_neutral(html)
        self.assertIn("order 4", text)
        self.assertRegex(text, r"\(\d+ \d+ \d+ \d+\)")


if __name__ == "__main__":
    unittest.main()
