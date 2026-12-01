"""The loop-back-end options of the driver (``RunOptions.loop_backend``, ``RunOptions.gammaloop``, ``--loop-backend``,
``--gammaloop``; hepkit_renorm.driver, module docstring 'Loop back-ends') and the generator's thread count
(hepkit_renorm.hepkit_graphs.generation_options).

The refusals happen before any computation (no output directory is created). Every test sees a fresh registry with
``python`` only (fixture ``registry``), so a module ``hepkit_renorm.gammaloop_backend`` written later changes none of
them; the refusal of ``gammaloop`` points its module at a name that does not exist. The end-to-end cases run chiral
QED without the pole identity (about half a minute each with 4 worker processes; ``HEPKIT_RENORM_PROCESSES`` to
change): ``--loop-backend python`` writes the same bytes as no option, and a stand-in module that registers itself
under ``gammaloop`` on import is pulled in by the command line, built once per order, evaluates the graphs and is
named in the run report. The generator's thread count is measured in a fresh interpreter (``/proc/self/task``)."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from test_driver import SPEC

import hepkit_renorm
from hepkit_renorm import builtin_model, driver
from hepkit_renorm.__main__ import main
from hepkit_renorm.driver import (
    LOOP_BACKEND_MODULES,
    LOOP_BACKEND_NAMES,
    RunOptions,
    RunOptionsError,
    loop_backend_factory,
    register_loop_backend,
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


MISSING = "hepkit_renorm._no_loop_backend_module_here"


@pytest.fixture(autouse=True)
def registry(monkeypatch):
    """A fresh registry with ``python`` only and a copy of the module table, for every test."""
    monkeypatch.setattr(driver, "LOOP_BACKENDS", {"python": driver._python_backend})
    monkeypatch.setattr(driver, "LOOP_BACKEND_MODULES", dict(LOOP_BACKEND_MODULES))
    return driver


def _module(tmp_path, monkeypatch, name, body):
    """A module ``name`` in ``tmp_path`` on ``sys.path``, removed from ``sys.modules`` after the test."""
    (tmp_path / f"{name}.py").write_text(body)
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.delitem(sys.modules, name, raising=False)
    monkeypatch.setitem(driver.LOOP_BACKEND_MODULES, "gammaloop", name)
    return name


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
    assert LOOP_BACKEND_MODULES == {"python": None, "gammaloop": "hepkit_renorm.gammaloop_backend"}
    backend = loop_backend_factory(options)(builtin_model("sm_one_family"), None, 1, options)
    assert type(backend) is OneLoopBackend and backend.cache_id == "OneLoopBackend:alpha"


def test_gammaloop_without_a_registered_back_end_is_refused_by_name(tmp_path, capsys, monkeypatch):
    monkeypatch.setitem(driver.LOOP_BACKEND_MODULES, "gammaloop", MISSING)
    with pytest.raises(RunOptionsError, match="'gammaloop' is not available: no back-end is registered"):
        loop_backend_factory(RunOptions(loop_backend="gammaloop"))
    out = tmp_path / "out"
    status = main([str(_spec(tmp_path)), "-o", str(out), "--loop-backend", "gammaloop", "--gammaloop", "gammaloop"])
    assert status == 2
    err = capsys.readouterr().err
    assert "the loop back-end 'gammaloop' is not available" in err and "registered: ['python']" in err
    assert f"module {MISSING} not found" in err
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
    assert sorted(driver.LOOP_BACKENDS) == ["python"]


def test_a_module_that_registers_nothing_is_refused(tmp_path, monkeypatch):
    name = _module(tmp_path, monkeypatch, "_hepkit_renorm_silent_backend", "IMPORTED = True\n")
    with pytest.raises(RunOptionsError, match=f"its module {name} registered no back-end under that name"):
        loop_backend_factory(RunOptions(loop_backend="gammaloop"))
    assert sys.modules[name].IMPORTED  # the driver did import it


def test_an_error_inside_the_module_is_not_masked(tmp_path, monkeypatch):
    _module(tmp_path, monkeypatch, "_hepkit_renorm_broken_backend", "raise ImportError('broken back-end')\n")
    with pytest.raises(ImportError, match="broken back-end"):
        loop_backend_factory(RunOptions(loop_backend="gammaloop"))


def test_the_generator_runs_one_thread_per_call():
    v2 = SimpleNamespace(data={"schema_version": 2})
    assert generation_options(v2, None, ("A", "A"))["threads"] == 1
    orders = SimpleNamespace(breaking="DELTA", source="SRC", loop="CT")
    v1 = SimpleNamespace(data={}, options=SimpleNamespace(orders=orders), reverse_map=SimpleNamespace(orders=()))
    model = SimpleNamespace(fields={"A": SimpleNamespace(is_source=False)})
    assert generation_options(v1, model, ("A", "A"))["threads"] == 1


_THREADS = """
import json, os, sys, threading, time
from hepkit_renorm import builtin_model
from hepkit_renorm.brst import BRST
from hepkit_renorm.diagrams import graph_propagators, store_families
from hepkit_renorm.hepkit_graphs import generated_keys
from hepkit_renorm.output import tree_model
from hepkit_renorm.store import tree_store

sm = builtin_model("sm_one_family")
brst = BRST(sm)
store = tree_store(sm, brst)
fams, props, written = store_families(sm, store, 1), graph_propagators(sm, store), tree_model(sm, brst=brst)
count = lambda: len(os.listdir("/proc/self/task"))
base = count()
peak, stop = [base], threading.Event()
def watch():
    while not stop.is_set():
        peak[0] = max(peak[0], count())
        time.sleep(0.001)
t = threading.Thread(target=watch)
t.start()
graphs = sum(len(generated_keys(written, sm, ("W", "Q", "Qbar"), fams, props)) for _ in range(3))
stop.set()
t.join()
print(json.dumps({"base": base, "peak": peak[0], "graphs": graphs}))
"""


@pytest.mark.skipif(not Path("/proc/self/task").is_dir(), reason="needs /proc/self/task")
def test_the_generator_starts_no_thread_pool():
    """``threads=1`` reaches the generator: generating a class adds at most a few threads to the process (the watcher
    and the generator's own), not a pool of every logical CPU (several hundred on the stage-E host). A fresh
    interpreter, so that no pool of an earlier test is reused."""
    env = dict(os.environ, PYTHONPATH=str(Path(hepkit_renorm.__file__).resolve().parents[1]))
    run = subprocess.run([sys.executable, "-c", _THREADS], env=env, capture_output=True, text=True, timeout=600)
    assert run.returncode == 0, run.stderr[-2000:]
    res = json.loads(run.stdout.strip().splitlines()[-1])
    assert res["graphs"] > 0
    assert res["peak"] - res["base"] <= 4, res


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
        assert graphs["summary"]["loop_backend"] == "python" and graphs["summary"]["cache_id"] == "OneLoopBackend:alpha"


_STAND_IN = """
from hepkit_renorm.driver import register_loop_backend
from hepkit_renorm.loops import OneLoopBackend

CALLS, PREPARED = [], []


class StandIn(OneLoopBackend):
    cache_id = "stand-in"

    def prepare_many(self, graphs, *args, **kwargs):  # runs in the driver's process
        PREPARED.append(len(graphs))
        return super().prepare_many(graphs, *args, **kwargs)


def factory(model, store, order, options):
    CALLS.append((model.name, store.loop_orders(), order, str(options.gammaloop)))
    return StandIn()


register_loop_backend("gammaloop", factory)
"""


def test_a_registered_gammaloop_back_end_is_built_and_named(tmp_path, monkeypatch):
    """A stand-in module (the package's back-end under another cache identity) that registers itself under
    ``gammaloop`` when imported: the command line pulls it in by name, the driver builds its back-end once per order
    from the model, the store of the lower orders and the options, evaluates every graph with it (its
    ``prepare_many`` is called) and names it in the report."""
    name = _module(tmp_path, monkeypatch, "_hepkit_renorm_stand_in_backend", _STAND_IN)
    out = tmp_path / "out"
    args = [str(_spec(tmp_path)), "-o", str(out), "-j", str(PROCESSES), "--no-pole-identity", "--no-cache", "-q"]
    assert main(args + ["--loop-backend", "gammaloop", "--gammaloop", "/some/gammaloop"]) == 0
    stand_in = sys.modules[name]
    assert stand_in.CALLS == [("chiral_qed", [0], 1, "/some/gammaloop")]
    assert stand_in.PREPARED and sum(stand_in.PREPARED) > 0  # the registered back-end is the one that evaluates
    report = json.loads((out / "run_report.json").read_text())
    graphs = next(s for s in report["steps"] if s["name"] == "graphs")
    assert graphs["summary"]["loop_backend"] == "gammaloop" and graphs["summary"]["cache_id"] == "stand-in"
    assert report["options"]["loop_backend"] == "gammaloop" and report["options"]["gammaloop"] == "/some/gammaloop"
    assert sum(r["loop_statistics"]["evaluations"] for r in report["results"].values()) > 0
