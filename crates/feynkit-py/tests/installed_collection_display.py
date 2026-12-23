"""Collection displays retain real diagrams and their aligned tensor terms."""

from html.parser import HTMLParser
from pathlib import Path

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


class Collection(HTMLParser):
    def __init__(self, source):
        super().__init__()
        self.templates = 0
        self.rows = 0
        self.buttons = 0
        self.feed(source)

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        self.templates += tag == "template"
        self.rows += tag == "details" and attrs.get("class") == "fk-row"
        self.buttons += tag == "button" and "aria-pressed" in attrs


model = fk.Model(Path(__file__).parent / "fixtures/scalars_2p_3p.json")
process = model.process(["scalar_0"], ["scalar_0", "scalar_0"])
amplitude = process.generate_diagrams(
    loops=fk.diagram.Loops.total(0),
    restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
    topology=fk.diagram.TopologyRules(max_vertices=1),
    name_prefix="D",
).to_amplitude()
before = amplitude.expression()
# The eager Process.amplitude() sums the same diagrams as FeynmanDiagramSet.to_amplitude().
eager = process.amplitude(
    loops=fk.diagram.Loops.total(0),
    restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
    topology=fk.diagram.TopologyRules(max_vertices=1),
    name_prefix="D",
)
assert isinstance(eager, fk.Amplitude)
assert [d.id for d in eager.diagrams] == [d.id for d in amplitude.diagrams]
assert eager.expression() == before
view = amplitude.render()
html = external_metrics_snapshot(view).to_html()
parsed = Collection(html)
assert parsed.rows == parsed.templates == len(amplitude.diagrams) == 1
assert parsed.buttons == 0
assert amplitude.terms[0]._repr_html_() in html
assert amplitude.expression() == before
assert (
    "Conjugate amplitude"
    in external_metrics_snapshot(amplitude.conjugate().render()).to_html()
)

large = fk.Amplitude(amplitude.diagrams * 7)
large_view = large.render()
assert len(large_view.diagrams) == 6
large_html = external_metrics_snapshot(large_view).to_html()
assert Collection(large_html).rows == 6
assert "Showing 6 of 7 diagrams" in large_html

cross_section = process.cross_section(
    loops=fk.diagram.Loops.forward(1),
    restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
    topology=fk.diagram.TopologyRules(
        max_vertices=2,
        self_loops=True,
        self_energies=fk.diagram.Veto.all(),
        tadpoles=fk.diagram.Veto.all(),
        snails=fk.diagram.Veto.massless(),
    ),
    cuts=fk.diagram.Cuts(
        blobs=fk.diagram.Range.exact(1), spectators=fk.diagram.Range.exact(0)
    ),
    name_prefix="D",
)
assert isinstance(cross_section, fk.diagram.FeynmanDiagramSet)
assert repr(cross_section).startswith("FeynmanDiagramSet(")
snapshots = [diagram.to_json() for diagram in cross_section.diagrams]
view = cross_section.render()
html = external_metrics_snapshot(view).to_html()
parsed = Collection(html)
assert parsed.buttons == parsed.templates == len(cross_section.diagrams) > 0
assert parsed.rows == 0
assert "<strong>Feynman diagrams</strong>" in html
assert all(diagram.cuts for diagram in cross_section.diagrams)
assert [diagram.to_json() for diagram in cross_section.diagrams] == snapshots

empty = process.generate_diagrams(
    loops=fk.diagram.Loops.total(0),
    restrict=fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"]),
    topology=fk.diagram.TopologyRules(max_vertices=1),
    prune_skeletons=lambda view: False,
    name_prefix="D",
)
view = empty.render()
html = external_metrics_snapshot(view).to_html()
assert Collection(html).templates == 0
assert "No diagrams retained." in html
assert "<strong>Feynman diagrams</strong>" in html
print(
    "Collection displays: terms, conjugation, preview bounds, cuts, empty results passed"
)
