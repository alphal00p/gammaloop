"""Render one graph that is not in the cache through the installed HepKIT renderer.

The site build takes most SVGs from its cache, so a change of the renderer's Python API shows only when a graph is
drawn afresh. This test draws the first graph of the class ``G G`` without a cache and checks that the result is a
cleaned SVG. It needs the Community wheel (``symbolica.community.hepkit``) and the package ``hepkit_renorm`` on the
path; it is skipped without them. Run from ``gamma5_docs/tools``:

    PYTHONPATH=../../python/hepkit_renorm python -m pytest tests/test_render.py
"""

from __future__ import annotations

import os
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parent.parent
SITE = Path(os.environ.get("GDOCS_SITE", TOOLS.parent / "site"))
sys.path.insert(0, str(TOOLS))

pytest.importorskip("symbolica.community.hepkit")
pytest.importorskip("hepkit_renorm")

from gdocs import graphs  # noqa: E402

SVG_NS = "http://www.w3.org/2000/svg"


def test_one_graph_renders_without_the_cache():
    model, _store, computer = graphs._load(SITE)
    model_json = graphs.display_model(model, computer.families)
    fields = ("G", "G")
    enum, records = computer.records(fields)
    assert enum.topologies
    _meta, spec = graphs._graph_data(model, computer.families, enum.topologies[0], records[0], "render-probe-001")
    svg = graphs.render_graph(model_json, spec, cache=None)
    root = ET.fromstring(svg)
    assert root.tag == f"{{{SVG_NS}}}svg"
    assert len(root.attrib["viewBox"].split()) == 4
    assert any(el.tag == f"{{{SVG_NS}}}path" for el in root.iter())
