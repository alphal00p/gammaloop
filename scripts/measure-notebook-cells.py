"""Time one native execution of every enabled cell in an example Marimo notebook."""

import argparse
import ast
import hashlib
import importlib.util
import json
import sys
import threading
from collections import Counter
from contextlib import ExitStack, contextmanager
from pathlib import Path
from time import perf_counter_ns
from unittest.mock import patch

from marimo._ast.app import AppScriptRunner
from marimo._ast.names import SETUP_CELL_NAME, is_internal_cell_name

FOUR_LOOP_NOTEBOOK = "examples/notebooks/feynkit/05_four_loop_numerator_marimo.py"
# Generator-order-independent four-loop gluon propagator equivalence classes
# (internal particle content, symmetry factor, vertex interaction counts,
# exact multiplicity). Summing every graph in these six classes covers pure
# 3-gluon, mixed 3g/4g, quark-loop, ghost-loop, and mixed quark+ghost+4g
# topologies without depending on diagram numbering or emission order.
FOUR_LOOP_REPRESENTATIVES = (
    ({"g": 11}, 8, {"V_36": 8}, 6),
    ({"g": 10}, 16, {"V_36": 6, "V_37": 1}, 2),
    ({"g": 9}, 6, {"V_36": 4, "V_37": 2}, 4),
    ({"d": 2, "g": 6}, 4, {"V_37": 3, "V_74": 2}, 1),
    ({"d": 2, "g": 5, "ghG": 2}, 1, {"V_35": 2, "V_37": 2, "V_74": 2}, 1),
    ({"g": 5, "ghG": 4}, 1, {"V_35": 4, "V_37": 2}, 1),
)


def _diagram_signature(diagram):
    content = tuple(
        sorted(Counter(edge.particle_name for edge in diagram.internal_edges).items())
    )
    interactions = tuple(
        sorted(Counter(vertex.interaction for vertex in diagram.vertices).items())
    )
    return content, int(diagram.symmetry_factor), interactions


def select_four_loop_representatives(diagrams):
    buckets = {}
    for index, diagram in enumerate(diagrams):
        buckets.setdefault(_diagram_signature(diagram), []).append(index)
    selected = []
    descriptors = []
    for (
        content,
        symmetry_factor,
        interactions,
        expected_count,
    ) in FOUR_LOOP_REPRESENTATIVES:
        signature = (
            tuple(sorted(content.items())),
            symmetry_factor,
            tuple(sorted(interactions.items())),
        )
        matches = buckets.get(signature, [])
        if len(matches) != expected_count:
            raise RuntimeError(
                f"Expected {expected_count} four-loop diagrams matching "
                f"content={content}, symmetry_factor={symmetry_factor}, "
                f"interactions={interactions}; found {len(matches)}"
            )
        selected.extend(matches)
        descriptors.append(
            {
                "content": dict(sorted(content.items())),
                "symmetry_factor": symmetry_factor,
                "interactions": dict(sorted(interactions.items())),
                "count": expected_count,
            }
        )
    return selected, descriptors


def _select_four_loop(widget, control, index, diagrams, label_by_index):
    if control == "topology_choice":
        if index not in label_by_index:
            raise RuntimeError(
                f"Selected four-loop diagram index {index} missing from topology_choice"
            )
        widget._update([label_by_index[index]])
        if widget.value != index:
            raise RuntimeError(
                f"topology_choice did not select representative index {index}"
            )
        return
    if hasattr(widget, "_update") and hasattr(widget, "widget"):
        widget._update({"selected_index": index})
    else:
        widget.selected_index = index
    selected = widget.value
    if selected is None or selected.name != diagrams[index].name:
        raise RuntimeError(f"explorer did not select representative index {index}")


def downstream_cells(enabled, symbol):
    frontier = {symbol}
    reached = set()
    changed = True
    while changed:
        changed = False
        for entry in enabled:
            if entry.cell_id in reached:
                continue
            if entry.cell.refs & frontier:
                reached.add(entry.cell_id)
                frontier.update(entry.cell.defs)
                changed = True
    return reached


def load_notebook(path, setup_seconds):
    # app.run() schedules normal cells, but Python executes the setup cell
    # during import. Add a timer inside its with statement, keeping the original
    # filename/line numbers for Marimo's inspect-based cell registration.
    tree = ast.parse(path.read_bytes(), filename=str(path))
    for statement in tree.body:
        if not isinstance(statement, ast.With):
            continue
        for item in statement.items:
            expr = item.context_expr
            target = expr.func if isinstance(expr, ast.Call) else expr
            if ast.unparse(target) == "app.setup":
                timer = ast.parse("with __measure_setup__(): pass").body[0].items[0]
                statement.items.append(timer)
                break

    @contextmanager
    def time_setup():
        start = perf_counter_ns()
        yield
        setup_seconds[SETUP_CELL_NAME] = (perf_counter_ns() - start) / 1e9

    spec = importlib.util.spec_from_file_location("__timed_notebook__", path)
    module = importlib.util.module_from_spec(spec)
    module.__measure_setup__ = time_setup
    sys.modules[spec.name] = module
    code = compile(ast.fix_missing_locations(tree), str(path), "exec")
    exec(code, module.__dict__)  # noqa: S102 - execute the instrumented notebook module
    return module.app


def cell_identities(cells):
    # Marimo's generated four-letter IDs depend on registration order.
    # Named cells and unique definitions survive implementation edits. For
    # displays with the same inputs, compare the same normalized expression.
    definitions = {name for entry in cells for name in entry.cell.defs}
    definitions = {name for name in definitions if not name.startswith("_")}
    keys = {}
    labels = {}
    for entry in cells:
        outputs = sorted(entry.cell.defs & definitions)
        inputs = sorted(entry.cell.refs & definitions)
        if entry.cell_id == SETUP_CELL_NAME:
            key, label = "setup", "Notebook setup"
        elif not is_internal_cell_name(entry.name):
            key, label = "named." + entry.name, entry.name
        elif outputs:
            key, label = "defines." + "+".join(outputs), ", ".join(outputs)
        else:
            key = "uses." + "+".join(inputs) if inputs else "display"
            label = (
                entry.code.strip().splitlines()[0][:100]
                if entry.code.strip()
                else "Empty cell"
            )
        keys[entry.cell_id] = key
        labels[entry.cell_id] = label
    repeats = Counter(keys.values())
    for entry in cells:
        key = keys[entry.cell_id]
        if repeats[key] > 1:
            syntax = ast.dump(ast.parse(entry.code))
            keys[entry.cell_id] = (
                key + "." + hashlib.sha256(syntax.encode()).hexdigest()[:16]
            )
    if len(set(keys.values())) != len(cells):
        raise ValueError(
            "Ambiguous identical cells; give these cells distinct Marimo names"
        )
    return keys, {key: labels[cid] for cid, key in keys.items()}


def measure(path):
    path = path.resolve()
    sys.path.insert(0, str(path.parent))
    seconds = {}
    app = load_notebook(path, seconds)
    app._maybe_initialize()
    enabled = [
        entry
        for entry in app._cell_manager.cell_data()
        if not app._graph.is_disabled(entry.cell_id)
    ]
    if not enabled:
        raise ValueError(f"No enabled cells in {path}")
    keys, labels = cell_identities(enabled)
    defined_symbols = {name for entry in enabled for name in entry.cell.defs}
    rel_path = "/".join(path.parts[-4:])
    if rel_path == FOUR_LOOP_NOTEBOOK:
        scenario = "four-loop-representatives"
        control = "explorer" if "explorer" in defined_symbols else "topology_choice"
    elif rel_path == "examples/notebooks/feynkit/08_numerical_cff_ltd_marimo.py":
        scenario = "submit-integration-defaults"
        control = (
            "run_integration"
            if "run_integration" in defined_symbols
            else "integration_settings"
        )
    else:
        scenario, control = {
            "crates/linnet-py/examples/physics_render_settings.py": (
                "export-vector-svg",
                "vector_export",
            ),
            "crates/linnet-py/examples/rendering_api.py": (
                "capture-chromium-svg",
                "snapshot_request",
            ),
        }.get(rel_path, ("default", None))
    submitted = {}
    layout_stream = path.parts[-4:] == (
        "crates",
        "linnet-py",
        "examples",
        "layout_stream.py",
    )
    widgets = []
    thread_errors = []
    run_counts = {cid: 1 for cid in seconds}
    selected_indices = []
    label_by_index = {}
    replay_cells = None
    downstream = (
        downstream_cells(enabled, control)
        if scenario == "four-loop-representatives"
        else set()
    )

    class Timer:
        name = "notebook-cell-timing"

        def setup(self, cell, glbls):
            if not submitted and control in glbls:
                # This is the next cell's context: Marimo rejects reading
                # a widget in the cell that defines it. Submit before timing.
                widget = glbls[control]
                if control == "run_integration":
                    widget._update(1)
                    if "batch_size" in glbls:
                        submitted.update(
                            {
                                "batch_size": glbls["batch_size"].value,
                                "batches": glbls["batches"].value,
                                "scale": glbls["map_scale"].value,
                                "alpha": glbls["channel_alpha"].value,
                                "seed": glbls["random_seed"].value,
                            }
                        )
                    else:
                        submitted[control] = widget.value
                elif control == "integration_settings":
                    widget._update(widget.element._initial_value_frontend)
                    submitted.update(widget.value)
                elif scenario == "four-loop-representatives":
                    if "generation_result" not in glbls:
                        raise RuntimeError(
                            "Scenario four-loop-representatives requires generation_result"
                        )
                    diagrams = glbls["generation_result"].diagrams
                    indices, descriptors = select_four_loop_representatives(diagrams)
                    if control == "topology_choice":
                        label_by_index.update(
                            {value: label for label, value in widget.options.items()}
                        )
                    _select_four_loop(
                        widget, control, indices[0], diagrams, label_by_index
                    )
                    selected_indices.extend(indices)
                    submitted["representatives"] = descriptors
                    submitted["graph_count"] = len(indices)
                else:
                    if control == "snapshot_request":
                        # The real widget receives its font metrics before the
                        # user can capture its SVG. Populate the cache via the
                        # view's native headless Chromium implementation.
                        glbls["view"].measured(browser="chromium")
                    widget._update(1)
                    submitted[control] = widget.value
            self.start = perf_counter_ns()

        def teardown(self, cell, glbls, run_result):
            elapsed = perf_counter_ns() - self.start
            if run_result.exception is not None:
                # Marimo normally allows mo.stop(). It is not a completed
                # workload; even a stopped leaf must fail the coverage check.
                return
            cid = cell.cell_id
            if elapsed <= 0:
                raise RuntimeError(
                    f"Invalid execution count or duration for {keys[cid]}"
                )
            if replay_cells is None:
                if cid in seconds:
                    raise RuntimeError(
                        f"Invalid execution count or duration for {keys[cid]}"
                    )
                seconds[cid] = elapsed / 1e9
                run_counts[cid] = 1
            else:
                if cid not in replay_cells or cid not in seconds:
                    raise RuntimeError(f"Invalid replay execution for {keys[cid]}")
                seconds[cid] += elapsed / 1e9
                run_counts[cid] += 1
            if layout_stream and "LayoutView" in cell.refs:
                # Keep the actual Marimo cell context alive for its worker.
                # This cell times dispatch; joining/verification is outside
                # the interval and checks the terminal output of the animation.
                for thread in threading.enumerate():
                    if isinstance(thread, glbls["mo"].Thread):
                        thread.join()
                if thread_errors:
                    raise RuntimeError(
                        "Layout animation thread failed"
                    ) from thread_errors[0].exc_value
                frames = [
                    w.frame for w in widgets if isinstance(w, glbls["LayoutView"])
                ]
                if len(frames) != 1 or not frames[0].get("done"):
                    raise RuntimeError(
                        "Layout animation did not produce its final frame"
                    )
                submitted["final_frame"] = True

    class TimedRunner(AppScriptRunner):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            if replay_cells is not None:
                self._scheduler.requeue(
                    [cid for cid in self._scheduler.cells_to_run if cid in replay_cells]
                )
            self._evaluator.lifecycles.append(Timer())

    # The pinned evaluator calls its lifecycles around both sync and awaited
    # cell bodies. Leave scheduling, output evaluation and errors to Marimo.
    with ExitStack() as stack:
        stack.enter_context(patch("marimo._ast.app.AppScriptRunner", TimedRunner))
        if layout_stream:
            from ipywidgets import Widget

            stack.enter_context(
                patch.object(threading, "excepthook", thread_errors.append)
            )
            Widget.on_widget_constructed(widgets.append)
            stack.callback(Widget.on_widget_constructed, None)
        _, definitions = app.run()
        if scenario == "four-loop-representatives" and selected_indices:
            if not downstream:
                raise RuntimeError(
                    f"Scenario four-loop-representatives requires cells downstream of {control}"
                )
            setup_names = set(app._setup._glbls) if app._setup is not None else set()
            upstream_defs = {
                name: definitions[name]
                for entry in enabled
                if entry.cell_id not in downstream and entry.cell_id != SETUP_CELL_NAME
                for name in entry.cell.defs
                if name in definitions and name not in setup_names
            }
            widget = definitions[control]
            diagrams = definitions["generation_result"].diagrams
            replay_cells = downstream
            for index in selected_indices[1:]:
                _select_four_loop(widget, control, index, diagrams, label_by_index)
                app.run(defs=upstream_defs)
    missing = keys.keys() - seconds.keys()
    if missing:
        raise RuntimeError(
            f"Enabled cells did not finish in {path}: {[keys[c] for c in sorted(missing)]}"
        )
    if (
        control in {"run_integration", "integration_settings"}
        and "named.oneloop_c0_reference" in keys.values()
        and definitions.get("reference") is None
    ):
        raise RuntimeError("Native notebook timing requires the OneLOop C0 reference")
    if control and not submitted:
        raise RuntimeError(f"Scenario {scenario} never activated {control}")
    if scenario == "four-loop-representatives":
        incomplete = [
            keys[cid]
            for cid in sorted(keys)
            if run_counts.get(cid)
            != (len(selected_indices) if cid in downstream else 1)
        ]
        if incomplete:
            raise RuntimeError(
                f"Enabled cells did not finish all representatives in {path}: {incomplete}"
            )
    if layout_stream and not submitted:
        raise RuntimeError("Missing layout animation cell")
    return {
        "cells": {key: seconds[cid] for cid, key in keys.items()},
        "labels": labels,
        "scenario": "dispatch-layout-animation" if layout_stream else scenario,
        "settings": submitted,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--notebook", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = measure(args.notebook)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
