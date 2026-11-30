"""The loop-back-end options of the driver (``RunOptions.loop_backend``, ``RunOptions.gammaloop``, ``--loop-backend``,
``--gammaloop``; hepkit_renorm.driver, module docstring 'Loop back-ends') and the generator's thread count
(hepkit_renorm.hepkit_graphs.generation_options).

The refusals happen before any computation (no output directory is created). The end-to-end cases run chiral QED
without the pole identity (about half a minute each with 4 worker processes; ``HEPKIT_RENORM_PROCESSES`` to change):
``--loop-backend python`` writes the same bytes as no option, and a back-end registered under ``gammaloop`` is the
one the driver builds and names in the run report."""

from __future__ import annotations

import json
import os
from types import SimpleNamespace

import pytest
from test_driver import SPEC

from hepkit_renorm import builtin_model
from hepkit_renorm.__main__ import main
from hepkit_renorm.driver import (
    LOOP_BACKEND_NAMES,
    LOOP_BACKENDS,
    RunOptions,
    RunOptionsError,
    loop_backend_factory,
    register_loop_backend,
    renormalise,
)
from hepkit_renorm.hepkit_graphs import generation_options
from hepkit_renorm.loops import OneLoopBackend

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")
PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4"))
OUTPUTS = (
    "chiral_qed_tree.json",
    "chiral_qed_renormalised.json",
    "chiral_qed_store.json",
    "chiral_qed_order_data.json",
)


def _spec(tmp_path):
    spec = tmp_path / "chiral_qed.toml"
    spec.write_text(SPEC)
    return spec


def _results(out):
    """The ``results`` section of the run report without the run cost (as the byte gates of stage E compare it)."""
    results = json.loads((out / "run_report.json").read_text())["results"]
    for res in results.values():
        stats = res.pop("loop_statistics")
        res["graph_values"] = stats["evaluations"] + stats["cached"]
    return results


# ---------------------------------------------------------------------------------------------- options and refusals
def test_the_default_back_end_is_the_python_one():
    options = RunOptions()
    assert options.loop_backend == "python" and options.gammaloop is None
    assert LOOP_BACKEND_NAMES == ("python", "gammaloop")
    assert sorted(LOOP_BACKENDS) == ["python"]
    backend = loop_backend_factory(options)(builtin_model("sm_one_family"), None, 1, options)
    assert type(backend) is OneLoopBackend and backend.cache_id == "OneLoopBackend"


def test_gammaloop_without_a_registered_back_end_is_refused_by_name(tmp_path, capsys):
    with pytest.raises(RunOptionsError, match="'gammaloop' is not available: no back-end is registered"):
        loop_backend_factory(RunOptions(loop_backend="gammaloop"))
    out = tmp_path / "out"
    status = main([str(_spec(tmp_path)), "-o", str(out), "--loop-backend", "gammaloop", "--gammaloop", "gammaloop"])
    assert status == 2
    err = capsys.readouterr().err
    assert "the loop back-end 'gammaloop' is not available" in err and "registered: ['python']" in err
    assert not out.exists()  # refused before any computation


def test_a_gammaloop_binary_with_another_back_end_is_refused(tmp_path, capsys):
    with pytest.raises(RunOptionsError, match="applies to the back-end 'gammaloop' only"):
        loop_backend_factory(RunOptions(gammaloop="/some/gammaloop"))
    out = tmp_path / "out"
    assert main([str(_spec(tmp_path)), "-o", str(out), "--gammaloop", "/some/gammaloop"]) == 2
    assert "GammaLoop binary (/some/gammaloop)" in capsys.readouterr().err
    assert not out.exists()


def test_unknown_names_are_refused(tmp_path):
    with pytest.raises(RunOptionsError, match="unknown loop back-end 'extraction'"):
        loop_backend_factory(RunOptions(loop_backend="extraction"))
    with pytest.raises(SystemExit) as exc:  # argparse: not among the choices
        main([str(_spec(tmp_path)), "--loop-backend", "extraction"])
    assert exc.value.code == 2


def test_registration_takes_known_names_once():
    with pytest.raises(ValueError, match="unknown loop back-end name 'extraction'"):
        register_loop_backend("extraction", lambda *_: OneLoopBackend())
    with pytest.raises(ValueError, match="already registered under 'python'"):
        register_loop_backend("python", lambda *_: OneLoopBackend())
    assert sorted(LOOP_BACKENDS) == ["python"]


def test_the_generator_runs_one_thread_per_call():
    v2 = SimpleNamespace(data={"schema_version": 2})
    assert generation_options(v2, None, ("A", "A"))["threads"] == 1
    orders = SimpleNamespace(breaking="DELTA", source="SRC", loop="CT")
    v1 = SimpleNamespace(data={}, options=SimpleNamespace(orders=orders), reverse_map=SimpleNamespace(orders=()))
    model = SimpleNamespace(fields={"A": SimpleNamespace(is_source=False)})
    assert generation_options(v1, model, ("A", "A"))["threads"] == 1


# ---------------------------------------------------------------------------------------------- end to end
def test_python_by_name_writes_the_bytes_of_the_default(tmp_path):
    spec = _spec(tmp_path)
    runs = {}
    for name, extra in (("default", []), ("python", ["--loop-backend", "python"])):
        out = tmp_path / name
        args = [str(spec), "-o", str(out), "-j", str(PROCESSES), "--no-pole-identity", "--no-cache", "-q"]
        assert main(args + extra) == 0
        runs[name] = out
    for f in OUTPUTS:
        assert (runs["default"] / f).read_bytes() == (runs["python"] / f).read_bytes(), f
    assert _results(runs["default"]) == _results(runs["python"])
    for out in runs.values():
        report = json.loads((out / "run_report.json").read_text())
        assert report["options"]["loop_backend"] == "python" and report["options"]["gammaloop"] == "None"
        graphs = next(s for s in report["steps"] if s["name"] == "graphs")
        assert graphs["summary"]["loop_backend"] == "python" and graphs["summary"]["cache_id"] == "OneLoopBackend"


def test_a_registered_gammaloop_back_end_is_built_and_named(tmp_path, monkeypatch):
    """A stand-in registered under ``gammaloop`` (the package's back-end under another cache identity): the driver
    builds it per order from the model, the store of the lower orders and the options, and names it in the report."""

    class StandIn(OneLoopBackend):
        cache_id = "stand-in"

    calls = []

    def factory(model, store, order, options):
        calls.append((model.name, store.loop_orders(), order, options.gammaloop))
        return StandIn()

    monkeypatch.setitem(LOOP_BACKENDS, "gammaloop", factory)
    options = RunOptions(
        output=tmp_path / "out",
        processes=PROCESSES,
        pole_identity=False,
        cache=False,
        loop_backend="gammaloop",
        gammaloop="/some/gammaloop",
    )
    res = renormalise(_spec(tmp_path), options)
    assert res.report.passed
    assert calls == [("chiral_qed", [0], 1, "/some/gammaloop")]
    graphs = next(s for s in res.report.steps if s.name == "graphs")
    assert graphs.summary["loop_backend"] == "gammaloop" and graphs.summary["cache_id"] == "stand-in"
    assert res.report.options["loop_backend"] == "gammaloop"
