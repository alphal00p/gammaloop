"""Model files in the native FeynKit format version 2 (``WriterOptions(schema="v2")``) and the generator route
without workarounds.

Default: the native fields of the tree model and of a toy counterterm (no HepKIT needed); the v1 files written
from the stored stage-A order store are byte-identical to stage A; the driver's ``--schema v2`` file of chiral QED
carries the operator coefficients. With a HepKIT wheel that reads format version 2 (built from this branch;
skipped with a message on the PyPI release): loading and the canonical round trip, the reverse map from the
extension block, the generator route on a selection of classes covering every sector (diagram sets, every
component diagram's Wick sign against the package's, symmetry factors by orbit-stabilizer), a negative control
(a wrong ``grassmann_order``), and the split-mode lowering of a sample of vertices (breaking, sources, SU(2)
components, ``gamma5``, the epsilon tensor) against ``i V`` on explicit components.

Slow (``--runslow``): every vertex group of the renormalised one-family model against ``i V`` of the stored order
store (independent reader of the round-tripped file) and every split-mode vertex numerator; the one-loop closure at
ghost number 0 from the written model (HepKIT generates with total loop order 1, loop poles from the package's
back-end, counterterm vertices from the file); the generator route on every class of ghost number 0 and 1.
Readers and checks: ``written_model_support.py``.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import written_model_support as wms
from symbolica import Expression

from hepkit_renorm import tensors as tn
from hepkit_renorm.brst import BRST
from hepkit_renorm.classes import leg_classes
from hepkit_renorm.diagrams import graph_propagators, store_families
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.hepkit_graphs import generation_options
from hepkit_renorm.orders import counterterm_model, feynman_gauge
from hepkit_renorm.output import ReverseMap, WriterOptions, WrittenModel, tree_model, write_model
from hepkit_renorm.store import OrderStore, Role, StoreEntry, tree_store

DATA = Path(__file__).parent / "data"
PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4"))
NEEDS_V2 = (
    "needs a HepKIT wheel with the model format version 2 reader and generator (built from this branch: "
    "nix develop -c just python-develop community); the installed wheel cannot read version 2"
)
pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")

SELECTION = {  # sorted fields of classes covering every sector, ghost numbers 0 and 1
    ("G", "G"),
    ("W", "W"),
    ("B", "B"),
    ("Q", "Qbar"),
    ("H", "Hdag"),
    ("W", "W", "W"),
    ("H", "Hdag", "W"),
    ("D", "H", "Qbar"),
    ("gh_G", "src_G"),
    ("W", "gh_W", "src_W"),
    ("Hdag", "gh_W", "src_Hdag"),
    ("G", "gh_G"),
    ("Q", "Qbar", "gh_G"),
    ("Q", "Qbar", "gh_W"),
    ("Q", "Qbar", "gh_B"),
    ("Q", "gh_G", "gh_G", "src_Q"),
    ("H", "Hdag", "W", "gh_W"),
    ("gh_B",),
    ("gh_G", "gh_G", "src_gh_G"),
    ("E", "Ebar", "gh_B"),
}
ONLY_ENUMERATED = {("H", "W", "Hdag"): 1, ("gh_B",): 5}  # the group-theoretical zero and the scaleless tadpoles


# ---------------------------------------------------------------------------------------------- fixtures
@pytest.fixture(scope="module")
def brst(sm):
    return BRST(sm)


@pytest.fixture(scope="module")
def tree2(sm, brst):
    return tree_model(sm, WriterOptions(schema="v2", substitutions=feynman_gauge(sm)), brst=brst)


@pytest.fixture(scope="module")
def graphs_setup(sm, brst):
    store = tree_store(sm, brst)
    return store, store_families(sm, store, 1), graph_propagators(sm, store)


@pytest.fixture(scope="module")
def hk2(tree2):
    from symbolica.community import hepkit

    model = hepkit.Model.from_json(tree2.json_string(None))
    if getattr(model, "schema_version", 1) != 2:
        pytest.skip(NEEDS_V2)
    try:
        model.process(["G"], ["G"]).generate_diagrams(loops=0, total_loop_order=0, progress=None)
    except TypeError:
        pytest.skip(NEEDS_V2)
    return hepkit


def toy_entry(sm) -> StoreEntry:
    """A singular counterterm with an explicit gamma5 (full and hatted) and the epsilon tensor."""
    t = sm.fields
    m, n, r, s = (tn.lor(k) for k in (1, 2, 3, 4))
    a, b, c = (tn.spin(k) for k in (1, 2, 3))
    density = (
        Density.monomial(
            t,
            tn.gamma(m, a, c) * tn.gamma5(c, b),
            Occurrence("Ebar", (a,)),
            Occurrence("E", (b,)),
            Occurrence("B", (m,)),
        )
        + Density.monomial(
            t,
            Expression.num(3) * tn.gammahat(m, a, c) * tn.gamma5(c, b),
            Occurrence("Ebar", (a,)),
            Occurrence("E", (b,)),
            Occurrence("B", (m,)),
        )
        + Density.monomial(
            t,
            Expression.num(5) * tn.eps(m, n, r, s) * tn.gamma(m, a, b),
            Occurrence("Ebar", (a,)),
            Occurrence("E", (b,), (n,)),
            Occurrence("B", (s,), (r,)),
        )
    )
    return StoreEntry(
        "Toy1",
        1,
        Role.CT_SINGULAR,
        {-1: LocalFunctional.integrate(density.scale(sm.coupling("B") ** 3 / 7))},
        "toy entry",
    )


@pytest.fixture(scope="module")
def toy(sm, brst):
    store = tree_store(sm, brst)
    store.add(toy_entry(sm))
    options = WriterOptions(
        schema="v2", substitutions=feynman_gauge(sm), operators={"Toy1": {"definition": "toy", "coefficient": "g'^3/7"}}
    )
    return store, write_model(sm, store, options)


@pytest.fixture(scope="module")
def renormalised(sm, brst):
    """The renormalised one-family model in format version 2 from the stored stage-A order store."""
    tree_model(sm, brst=brst)
    store = OrderStore.from_json(sm, gzip.decompress((DATA / "sm_one_family_store.json.gz").read_bytes()).decode())
    return store, counterterm_model(sm, store, WriterOptions(schema="v2", substitutions=feynman_gauge(sm)))


def _particles(data) -> dict:
    return {p["name"]: p for p in data["particles"]}


# ---------------------------------------------------------------------------------------------- the document
def test_native_fields(sm, tree2):
    d = tree2.data
    assert next(iter(d)) == "schema_version" and d["schema_version"] == 2
    assert "hepkit_renorm" not in d and set(d["extensions"]) == {"hepkit_renorm"}
    ext = d["extensions"]["hepkit_renorm"]
    assert ReverseMap.from_document(d).to_dict() == tree2.reverse_map.to_dict()
    assert d["regularization"] == {
        "scheme": "BMHV",
        "epsilon": "eps",
        "evanescent_tag": "eta",
        "dimension": "d",
        "hat_dimension": "dh",
        "renormalization_scale": "mu",
        "renormalization_scheme": "MSbar",
    }
    assert ext["regularization"] == {"sterile_partners": True}
    p = _particles(d)
    # hypercharge in FeynKit's convention Q = T3 + Y/2 on the physical chirality, 0 on the sterile partner
    assert (p["Q1"]["y_charge"], p["Q1"]["y_charge_right"]) == ("1/3", "0")
    assert (p["U"]["y_charge"], p["U"]["y_charge_right"]) == ("0", "4/3")
    assert (p["E~"]["y_charge"], p["E~"]["y_charge_right"]) == ("0", "2")
    assert p["H1"]["y_charge"] == "1" and "y_charge_right" not in p["H1"] and p["G"]["y_charge"] == "0"
    assert (p["gh_G"]["statistics"], p["gh_G"]["ghost_number"], p["gh_G~"]["field_kind"]) == (
        "fermionic",
        1,
        "antighost",
    )
    src = p["src_Qbar1"]  # R_Q: the commuting spinor source of Psibar
    assert (src["spin"], src["statistics"], src["field_kind"], src["propagating"], src["source_of"]) == (
        2,
        "bosonic",
        "brst_source",
        False,
        "Q1~",
    )
    assert p["src_G"]["statistics"] == "fermionic" and p["src_gh_G"]["ghost_number"] == -2
    for v in d["vertex_rules"]:
        assert {"loop_order", "role", "operator", "grassmann_order"} <= set(v) and "evanescent" not in v
        rec = tree2.reverse_map.vertex(v["name"])
        assert v["grassmann_order"] == [k for k, f in enumerate(rec.fields) if sm.fields[f].odd]
    assert {v["role"] for v in d["vertex_rules"]} == {"tree", "source", "breaking"}
    assert [(o["name"], o["role"], "definition" in o) for o in d["operators"]] == [
        ("S0", "tree", False),
        ("Delta1", "breaking", False),
    ]
    assert ext["operators"] == {"S0": {"laurent_powers": [0]}, "Delta1": {"laurent_powers": [0]}}
    structures = " ".join(x["structure"] for x in d["lorentz_structures"])
    assert "bmhv::" not in structures and "Hat(" in structures and "Bar(" in structures


def test_counterterm_entry_native(sm, toy):
    store, written = toy
    d = written.data
    rules = [v for v in d["vertex_rules"] if v["operator"] == "Toy1"]
    assert [v["particles"] for v in rules] == [["B", "E", "E~"]] and rules[0]["role"] == "ct_singular"
    lorentz = {x["name"]: x["structure"] for x in d["lorentz_structures"]}
    structures = [lorentz[n] for n in rules[0]["lorentz_structures"]]
    eps = [s for s in structures if "Epsilon" in s]
    # the four Epsilon indices are barred, and so is every index contracted with them (two momenta, the gamma)
    assert len(eps) == 1 and eps[0].count("Bar(") == 7 and eps[0].startswith("Epsilon(Bar(")
    assert any("Gamma5" in s and "Hat(" in s for s in structures)
    couplings = {c["name"]: c for c in d["couplings"]}
    for name in rules[0]["couplings"][0]:
        assert couplings[name]["laurent"]["variable"] == "eps" and set(couplings[name]["laurent"]["terms"]) == {"-1"}
    op = next(o for o in d["operators"] if o["name"] == "Toy1")
    assert op["definition"] == "toy" and op["loop_order"] == 1 and op["role"] == "ct_singular"
    assert d["extensions"]["hepkit_renorm"]["operators"]["Toy1"] == {"laurent_powers": [-1], "coefficient": "g'^3/7"}
    with pytest.raises(KeyError, match="not written"):
        write_model(sm, store, WriterOptions(schema="v2", substitutions=feynman_gauge(sm), operators={"X": {}}))


_REGRESSION = """
import gzip, hashlib, json, sys
from hepkit_renorm import builtin_model
from hepkit_renorm.brst import BRST
from hepkit_renorm.orders import counterterm_model
from hepkit_renorm.output import tree_model
from hepkit_renorm.store import OrderStore
sm = builtin_model("sm_one_family")
tree = tree_model(sm, brst=BRST(sm))
store = OrderStore.from_json(sm, gzip.open(sys.argv[1]).read().decode())
ren = counterterm_model(sm, store)
print(json.dumps({k: hashlib.sha256(w.json_string().encode()).hexdigest() for k, w in
                  (("sm_one_family_tree.json", tree), ("sm_one_family_renormalised.json", ren))}))
"""


@pytest.mark.requires_licence
def test_v1_files_are_identical_to_stage_a():
    """v1 stays unchanged: in a fresh process (the driver's symbol order), the tree file from the specification and
    the renormalised file from the stored order store have the sha256 of the stage-A run."""
    golden = json.loads((DATA / "stage_a_one_family_outputs.json").read_text())["files"]
    package = Path(__file__).parent.parent
    out = subprocess.run(
        [sys.executable, "-c", _REGRESSION, str(DATA / "sm_one_family_store.json.gz")],
        cwd=package,
        env=dict(os.environ, PYTHONPATH=str(package)),
        capture_output=True,
        text=True,
        check=True,
    )
    digests = json.loads(out.stdout.strip().splitlines()[-1])
    assert digests == {k: golden[k]["sha256"] for k in digests}


# ---------------------------------------------------------------------------------------------- with a v2 reader
def test_loads_and_round_trips(tree2, hk2):
    d = tree2.data
    model = hk2.Model.from_json(tree2.json_string(None))
    assert model.schema_version == 2 and len(model.vertex_rules) == len(d["vertex_rules"])
    canonical = model.to_json()
    assert hk2.Model.from_json(canonical).to_json() == canonical
    back = json.loads(canonical)
    assert back["extensions"] == d["extensions"]
    assert ReverseMap.from_document(back).to_dict() == tree2.reverse_map.to_dict()
    assert back["regularization"] == {k: v for k, v in d["regularization"].items() if k != "renormalization_scheme"}

    def present(g):
        return {k: v for k, v in g.items() if v is not None}

    assert [present(g) for g in back["gauge_groups"]] == [present(g) for g in d["gauge_groups"]]
    bp = _particles(back)
    for name, p in _particles(d).items():
        for key in (
            "statistics",
            "field_kind",
            "ghost_number",
            "propagating",
            "source_of",
            "representations",
            "multiplet",
            "y_charge",
            "y_charge_right",
        ):
            default = {} if key == "representations" else None  # empty representations are omitted
            assert bp[name].get(key, default) == p.get(key, default), (name, key)
    bv = {v["name"]: v for v in back["vertex_rules"]}
    for v in d["vertex_rules"]:
        w = bv[v["name"]]
        assert (w.get("loop_order", 0), w.get("role", "tree"), w["operator"], w["grassmann_order"]) == (
            v["loop_order"],
            v["role"],
            v["operator"],
            v["grassmann_order"],
        )
    assert [(o["name"], o["vertex_rules"]) for o in back["operators"]] == [
        (o["name"], o["vertex_rules"]) for o in d["operators"]
    ]


def test_reverse_map_after_a_round_trip_reads_the_file(sm, tree2, hk2):
    canonical = hk2.Model.from_json(tree2.json_string(None)).to_json()
    again = WrittenModel.from_json(canonical, sm)
    assert again.options.schema == "v2" and again.reverse_map.to_dict() == tree2.reverse_map.to_dict()
    assert len(again.load().vertex_rules) == len(tree2.data["vertex_rules"])


def test_generator_route_without_workarounds(sm, tree2, graphs_setup, hk2):
    """HepKIT on the native file (declared semantics only) against the package's enumeration on a selection of
    classes: the same graphs up to the known zeros, every component diagram's Wick sign equal to the package's, the
    symmetry factors by orbit-stabilizer."""
    _, fams, props = graphs_setup
    options = generation_options(tree2, sm, ("gh_G", "Q", "Qbar"), insertions=1)
    assert not {"coupling_orders", "max_vertices", "filter"} & set(options)
    assert options["role_counts"] == {"breaking": (1, 1)} and options["total_loop_order"] == 1
    classes = [(c.fields, g) for g in (0, 1) for c in leg_classes(sm, g) if tuple(sorted(c.fields)) in SELECTION]
    assert len(classes) == len(SELECTION)
    counts, failures, only = wms.generator_check(sm, tree2, fams, props, classes)
    assert not failures and not counts.get("undetermined")
    missing = {}
    for fields, _ in only:
        missing[tuple(sorted(fields))] = missing.get(tuple(sorted(fields)), 0) + 1
    assert missing == {tuple(sorted(k)): v for k, v in ONLY_ENUMERATED.items()}
    assert counts["component_diagrams"] > 3 * counts["graphs_generated"]


def test_a_wrong_grassmann_order_is_detected(sm, tree2, graphs_setup, hk2):
    """Negative control: the breaking vertices declared with their first two odd legs exchanged give the opposite
    Wick sign in the generator, which the comparison with the package detects."""
    _, fams, props = graphs_setup
    data = json.loads(json.dumps(tree2.data))
    for v in data["vertex_rules"]:
        if v["role"] == "breaking":
            v["grassmann_order"][:2] = v["grassmann_order"][1::-1]
    wrong = WrittenModel(data, tree2.reverse_map, sm, tree2.store, tree2.options)
    fields = next(c.fields for c in leg_classes(sm, 1) if sorted(c.fields) == ["Q", "Qbar", "gh_G"])
    _, failures, _ = wms.generator_check(sm, wrong, fams, props, [(fields, 1)])
    kinds = {f[0] for f in failures}
    assert kinds == {"sign vs rule", "sign vs enumeration"}


def test_lowered_vertices_equal_package_vertices(sm, toy, hk2, monkeypatch):
    """Split-mode numerators of a sample (hatted breaking vertices with SU(2) components, a source vertex, the
    toy counterterm with gamma5 and the epsilon tensor) equal i V on explicit D = 6 components; Idenso's epsilon
    read with the opposite sign makes the epsilon vertex fail (the writer's Epsilon sign is HepKIT's)."""
    store, written = toy
    groups = [
        ("Delta1", ("gh_G", "Q1", "Q1~")),
        ("Delta1", ("gh_W1", "Q1", "Q2~")),
        ("Delta1", ("gh_B", "L2", "L2~")),
        ("S0", ("gh_W1", "Q1", "src_Qbar2~")),
        ("S0", ("W1", "W2", "W3")),
        ("S0", ("Q1", "U~", "H2")),
        ("Toy1", ("B", "E", "E~")),
    ]
    counts, failures = wms.lowered_vertex_check(sm, store, written, groups)
    assert not failures and counts["rules_generated"] == counts["rules"] and counts["nonzero"] >= len(groups)
    monkeypatch.setattr(wms, "IDENSO_EPSILON", -wms.IDENSO_EPSILON)
    _, failures = wms.lowered_vertex_check(sm, store, written, [("Toy1", ("B", "E", "E~"))])
    assert failures == [("Toy1", ("B", "E", "E~"), -1)]


def test_driver_writes_native_v2(tmp_path, hk2):
    """``renormalise(..., schema="v2")``: the renormalised file of chiral QED carries the operator coefficients
    (renormalisation constants of deltaS1, r_alpha of DeltaS1) and loads in a version-2 reader."""
    from test_loopdata import QED

    from hepkit_renorm import model_from_dict
    from hepkit_renorm.driver import RunOptions, renormalise

    res = renormalise(
        model_from_dict(QED), RunOptions(output=tmp_path, processes=PROCESSES, pole_identity=False, schema="v2")
    )
    assert res.report.passed
    data = json.loads((tmp_path / "chiral_qed_renormalised.json").read_text())
    assert data["schema_version"] == 2
    ops = data["extensions"]["hepkit_renorm"]["operators"]
    results = res.report.results["1"]
    assert ops["deltaS1"]["renormalisation_constants"] == results["constants"]
    assert ops["deltaS1"]["units"] == "(1/(16 pi^2))^1 / eps"
    assert ops["DeltaS1"]["coefficients"] == results["restoring"] and ops["DeltaS1"]["coefficients"]
    assert all(o.get("definition") for o in data["operators"])
    model = hk2.Model.from_json(json.dumps(data))
    assert {(v.role, v.loop_order) for v in model.vertex_rules} >= {("ct_singular", 1), ("ct_finite", 1)}


# ---------------------------------------------------------------------------------------------- slow
@pytest.mark.slow
def test_renormalised_model_vertex_groups(sm, renormalised, hk2):
    """Every vertex group of the renormalised one-family model (95 counterterm groups among 297, SU(2) components
    included), read back from HepKIT's canonical JSON with the independent reader, equals i V of the stored order
    store at every component choice; every split-mode numerator equals it too."""
    store, written = renormalised
    doc = json.loads(hk2.Model.from_json(written.json_string(None)).to_json())
    counts, failures = wms.vertex_group_check(sm, store, doc, ReverseMap.from_document(doc))
    assert not failures
    assert {k.split(":")[0]: v for k, v in counts.items() if k.endswith(":groups")} == {
        "S0": 59,
        "Delta1": 77,
        "deltaS1": 57,
        "DeltaS1": 38,
        "bd_deltaS1": 12,
        "bd_DeltaS1": 54,
    }
    counts, failures = wms.lowered_vertex_check(sm, store, written)
    assert not failures and counts["rules_generated"] == counts["rules"] == len(written.data["vertex_rules"])


@pytest.mark.slow
def test_one_loop_closure_from_the_written_model(sm, renormalised, graphs_setup, hk2):
    """Ghost number 0, every class, one component tuple each (with counterterm vertices where there are any):
    the loop poles of HepKIT's one-loop graphs on the written file plus its counterterm vertices cancel."""
    _, written = renormalised
    _, fams, props = graphs_setup
    from_file = WrittenModel.from_json(written.json_string(), sm)
    classes = [c.fields for c in leg_classes(sm, 0)]
    counts, failures = wms.closure_check(sm, from_file, fams, props, classes, processes=PROCESSES)
    assert not failures and counts["tuples"] == len(classes) and counts["nonzero_poles"] > 40


@pytest.mark.slow
def test_generator_route_on_every_class(sm, tree2, graphs_setup, hk2):
    """All 253 classes of ghost number 0 and 1 (2873 graphs): only the six known graphs are missing in HepKIT;
    every sign and symmetry factor agrees (about 4 min)."""
    _, fams, props = graphs_setup
    classes = [(c.fields, g) for g in (0, 1) for c in leg_classes(sm, g)]
    counts, failures, only = wms.generator_check(sm, tree2, fams, props, classes)
    assert not failures and not counts.get("undetermined")
    assert counts["graphs"] == 2873 and len(only) == 6


def test_stored_order_store_matches_stage_a():
    golden = json.loads((DATA / "stage_a_one_family_outputs.json").read_text())["files"]
    stored = hashlib.sha256(gzip.decompress((DATA / "sm_one_family_store.json.gz").read_bytes())).hexdigest()
    assert stored == golden["sm_one_family_store.json"]["sha256"]


_SHIPPED = """
import gzip, json, sys
from hepkit_renorm import builtin_model
from hepkit_renorm.brst import BRST
from hepkit_renorm.orders import counterterm_model, feynman_gauge
from hepkit_renorm.output import WriterOptions, tree_model
from hepkit_renorm.store import OrderStore
sm = builtin_model("sm_one_family")
tree_model(sm, brst=BRST(sm))
store = OrderStore.from_json(sm, gzip.open(sys.argv[1]).read().decode())
written = counterterm_model(sm, store, WriterOptions(schema="v2", substitutions=feynman_gauge(sm)))
open(sys.argv[2], "w").write(json.dumps(written.data))
"""


@pytest.mark.slow
@pytest.mark.requires_licence
def test_shipped_model_is_current(tmp_path):
    """The shipped ``assets/models/json/sm_one_family_bmhv/sm_one_family_bmhv.json`` (the driver's ``--schema v2``
    file, README "The shipped model") equals the writer's output from the stored order store, up to the operator
    definitions and coefficients that only a run provides; regenerate it when this fails. The writer runs in a fresh
    process: the factor order of the printed expressions follows Symbolica's symbol order, which depends on what the
    process wrote before (the version-2 tree model of the other tests reorders them)."""
    shipped = Path(__file__).parents[3] / "assets/models/json/sm_one_family_bmhv/sm_one_family_bmhv.json"
    if not shipped.exists():
        pytest.skip("the shipped model is outside this checkout")
    data = json.loads(shipped.read_text())
    package = Path(__file__).parent.parent
    output = tmp_path / "renormalised_v2.json"
    subprocess.run(
        [sys.executable, "-c", _SHIPPED, str(DATA / "sm_one_family_store.json.gz"), str(output)],
        cwd=package,
        env=dict(os.environ, PYTHONPATH=str(package)),
        check=True,
    )
    written = json.loads(output.read_text())
    assert {k: v for k, v in data.items() if k not in ("operators", "extensions")} == {
        k: v for k, v in written.items() if k not in ("operators", "extensions")
    }
    assert [{k: v for k, v in o.items() if k != "definition"} for o in data["operators"]] == written["operators"]
    ext, ours = data["extensions"]["hepkit_renorm"], written["extensions"]["hepkit_renorm"]
    assert {k: v for k, v in ext.items() if k != "operators"} == {k: v for k, v in ours.items() if k != "operators"}
    assert ext["operators"]["deltaS1"]["renormalisation_constants"]["Z[G]"] == "11/3*g_s^2"
