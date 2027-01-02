import contextlib
import copy
import errno
import hashlib
import io
import json
import math
import os
import shlex
import shutil
import signal
import sys
import tempfile
import time
import unittest
from argparse import Namespace
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_performance as producer


class ProducerTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.hyperfine_read = patch(
            "gammabench.hyperfine.read_measurement",
            return_value={"process_wall_ns": 10_000_000_000, "returncode": 0},
        )
        self.hyperfine_read.start()
        self.addCleanup(self.hyperfine_read.stop)
        self.hyperfine_peak_ram = patch.object(
            producer,
            "read_hyperfine_peak_ram_bytes",
            return_value=200 * 1024**2,
        )
        self.hyperfine_peak_ram.start()
        self.addCleanup(self.hyperfine_peak_ram.stop)
        self.hyperfine_resolve = patch(
            "gammabench.hyperfine.resolve",
            return_value={
                "path": sys.executable,
                "sha256": producer.hashlib.sha256(
                    Path(sys.executable).read_bytes()
                ).hexdigest(),
                "version": "2.0.0",
            },
        )
        self.hyperfine_resolve.start()
        self.addCleanup(self.hyperfine_resolve.stop)
        self.repository = Path(__file__).resolve().parents[2]
        self.suite = producer.tomllib.loads(
            (self.repository / "benchmarks/performance/suite.toml").read_text()
        )
        self.fixture = producer.Fixture.from_suite(self.suite, "gl15", self.repository)
        self.value = {
            "process_id": 0,
            "integrand_name": "1L",
            "point": self.fixture.corpus["points"][0],
            "discrete_dim": [0, 0, 0],
            "target_seconds": self.fixture.config["bench_duration_seconds"],
            "warmup_samples": 10,
            "warmup_seconds": 0.01,
            "minimal_integrand": False,
            "momentum_space": False,
            "n_batches": 10,
            "total_samples": 50,
            "displayed_result": {"re": 1.0, "im": 0.5},
            "batches": [{"total": 0.001}] * 10,
            "summary": [{"category": "Total", "mean_seconds_per_sample": 0.001}],
        }
        self.generation_summary = {
            "peak_ram_bytes": 128 * 1024**2,
            "reports": [
                {
                    "graph_name": "GL15",
                    "stats": {
                        "evaluator_count": 4,
                        "total_time": {"secs": 1, "nanos": 0},
                        "evaluator_spenso_time": {"secs": 0, "nanos": 1},
                        "evaluator_symbolica_time": {"secs": 0, "nanos": 1},
                        "evaluator_compile_time": {"secs": 0, "nanos": 0},
                    },
                }
            ],
        }
        self.all_methods = producer.Fixture(
            self.fixture.card.replace(
                'orientations = "monte_carlo"', 'orientations = "summed"'
            ),
            self.fixture.corpus | {"discrete_dim": [0, 0]},
            self.fixture.config
            | {
                "evaluator_methods": list(producer.EVALUATOR_METHODS),
                "reference_method": "SingleParametric",
                "required_metrics": [
                    "generation_seconds",
                    "warm_runtime_seconds_per_sample",
                    "evaluator_build_seconds",
                    "generation_peak_ram_bytes",
                ],
            },
            self.repository,
        )
        self.construction_events = [
            {
                "stage": "evaluator_stack_new_start",
                "orientation_count": 6,
                "iterative_orientation_optimization": True,
                "summed": True,
                "summed_function_map": True,
            },
            {
                "stage": "evaluator_stack_new_iterative_done",
                "orientation_count": 6,
                "elapsed_ms": 2000,
            },
            {
                "stage": "evaluator_stack_new_summed_function_map_done",
                "orientation_count": 6,
                "elapsed_ms": 7000,
            },
            {
                "stage": "evaluator_stack_new_summed_done",
                "orientation_count": 6,
                "elapsed_ms": 5000,
            },
            {
                "stage": "evaluator_stack_new_single_parametric_done",
                "orientation_count": 6,
                "elapsed_ms": 3000,
            },
            {"stage": "evaluator_stack_new_done", "orientation_count": 6},
        ]

    IDENSO_CASE = "bmhv-settled-summands"

    # The operations which each registered `idenso_sample.rs` case times.
    IDENSO_OPERATIONS = {
        "bmhv-settled-summands": ("simplify", "projection"),
        "colour-first-scheduling": ("colour_zero", "fierz_trace", "bmhv_spectator"),
    }

    IDENSO_SLOTS = ("PRIVATE-SLOT-mu", "PRIVATE-SLOT-nu")

    def synthetic_idenso_producer(
        self,
        name,
        commit,
        digest="canonical",
        seconds=0.05,
        slots=IDENSO_SLOTS,
        case=IDENSO_CASE,
    ):
        """An executable with the report contract of idenso_sample.rs.

        It answers every registered case and returns the report of `case`.
        """
        reports = {
            registered: self.synthetic_idenso_report(
                registered, commit, digest, seconds, slots
            )
            for registered in self.IDENSO_OPERATIONS
        }
        iterations = self.suite["idenso"]["iterations"]
        path = self.directory / name
        path.write_text(
            f"#!{sys.executable}\n"
            "import json, sys\n"
            "from pathlib import Path\n"
            f"reports = json.loads({json.dumps(reports)!r})\n"
            f"assert sys.argv[2] == {str(iterations)!r}\n"
            "Path(sys.argv[3]).write_text(json.dumps(reports[sys.argv[1]]))\n"
        )
        path.chmod(0o755)
        return path, reports[case]

    def synthetic_idenso_report(self, case, commit, digest, seconds, slots):
        iterations = self.suite["idenso"]["iterations"]
        encoded = b"".join(
            len(slot).to_bytes(8, "big") + slot.encode() for slot in slots
        )
        slots_digest = producer.hashlib.sha256(encoded).hexdigest()
        operations = []
        for operation in self.IDENSO_OPERATIONS[case]:
            sha256 = producer.hashlib.sha256(f"{operation}:{digest}".encode())
            words = [int(sha256.hexdigest()[i : i + 8], 16) for i in range(0, 64, 8)]
            operations.append(
                {
                    "name": operation,
                    "seconds_per_sample": seconds,
                    "admit_seconds_per_sample": 0.01,
                    "sample_seconds": [seconds] * iterations,
                    "warmup_agrees": True,
                    "canonical_sha256_words": words,
                    "canonical_terms": 324,
                    "slot_count": len(slots),
                    "canonical_sha256": sha256.hexdigest(),
                    "canonical_slots_sha256_words": [
                        int(slots_digest[i : i + 8], 16) for i in range(0, 64, 8)
                    ],
                    "canonical_slots": list(slots),
                }
            )
        return {
            "commit": commit,
            "case": case,
            "warmup_iterations": 1,
            "timed_iterations": iterations,
            "operations": operations,
        }

    def run_idenso_case(self, name, baseline, candidate, build=None, case=IDENSO_CASE):
        args = Namespace(
            baseline_commit="a" * 40,
            candidate_commit="b" * 40,
            baseline_binary=None,
            candidate_binary=None,
            baseline_idenso_producer=baseline,
            candidate_idenso_producer=candidate,
            input_root=self.repository,
            work_dir=self.directory / f"{name}-private",
            output_dir=self.directory / f"{name}-public",
            build=build or {},
        )
        return producer.run_case(args, self.suite, case), args.output_dir

    def read_result(self, value):
        path = self.directory / "bench.json"
        path.write_text(json.dumps(value))
        return producer.benchmark_result(path, self.fixture, 0)

    def test_production_sample_timing_is_not_cli_or_batch_wall_time(self):
        self.assertEqual(self.read_result(self.value), (0.001, [1.0, 0.5], 50))

    def test_rejects_incomplete_or_changed_benchmark_work(self):
        changes = [
            ("process_id", 1),
            ("integrand_name", "other"),
            ("point", [0.1, 0.2, 0.3]),
            ("discrete_dim", [1, 0, 0]),
            ("target_seconds", 0.1),
            ("warmup_samples", 0),
            ("minimal_integrand", True),
            ("momentum_space", True),
            ("n_batches", 1),
            ("total_samples", 0),
            ("batches", []),
            ("summary", [{"category": "Total", "mean_seconds_per_sample": 0.01}]),
            ("displayed_result", {"re": 0.0, "im": 0.0}),
            ("displayed_result", {"re": math.inf, "im": 0.0}),
        ]
        for key, replacement in changes:
            with self.subTest(key=key, replacement=replacement):
                value = copy.deepcopy(self.value)
                value[key] = replacement
                with self.assertRaises(ValueError):
                    self.read_result(value)

    def test_expired_shared_budget_never_starts_another_cli(self):
        with patch.object(producer.subprocess, "Popen") as start:
            with self.assertRaises(ValueError):
                producer.run_cli(
                    ["unused"],
                    self.directory,
                    self.directory / "log",
                    time.monotonic() - 1,
                )
            start.assert_not_called()

    def test_cli_completion_keeps_output_and_reaps_the_process(self):
        start = producer.subprocess.Popen
        processes = []

        def record(*args, **kwargs):
            process = start(*args, **kwargs)
            processes.append(process)
            return process

        log = self.directory / "cli.log"
        with patch.object(producer.subprocess, "Popen", side_effect=record):
            producer.run_cli(
                [sys.executable, "-c", "print('finished')"],
                self.directory,
                log,
                time.monotonic() + 10,
            )
        self.assertEqual(log.read_text().strip(), "finished")
        self.assertEqual(processes[0].returncode, 0)
        with self.assertRaises(ProcessLookupError):
            os.kill(processes[0].pid, 0)

    def test_cli_nonzero_exit_retains_private_log_error(self):
        log = self.directory / "failed.log"
        with self.assertRaisesRegex(ValueError, "CLI exited with status 7"):
            producer.run_cli(
                [sys.executable, "-c", "raise SystemExit(7)"],
                self.directory,
                log,
                time.monotonic() + 10,
            )

    def test_cli_deadline_escalates_and_reaps_a_term_resistant_process(self):
        start = producer.subprocess.Popen
        processes = []

        def record(*args, **kwargs):
            process = start(*args, **kwargs)
            processes.append(process)
            return process

        log = self.directory / "timeout.log"
        command = (
            "import signal,time; signal.signal(signal.SIGTERM, signal.SIG_IGN); "
            "print('ready', flush=True); time.sleep(60)"
        )
        with (
            patch.object(producer.subprocess, "Popen", side_effect=record),
            patch.object(producer.os, "killpg", wraps=os.killpg) as terminate,
            self.assertRaisesRegex(ValueError, "declared budget"),
        ):
            producer.run_cli(
                [sys.executable, "-c", command],
                self.directory,
                log,
                time.monotonic() + 1,
            )
        self.assertEqual(log.read_text().strip(), "ready")
        self.assertEqual(processes[0].returncode, -signal.SIGKILL)
        self.assertEqual(
            [call.args[1] for call in terminate.call_args_list][:2],
            [signal.SIGTERM, signal.SIGKILL],
        )
        with self.assertRaises(ProcessLookupError):
            os.kill(processes[0].pid, 0)

    def test_native_stage_durations_allow_zero_and_reject_malformed_before_bench(self):
        for index, duration in enumerate(
            [
                {"secs": 0, "nanos": 0},
                {"secs": -1, "nanos": 0},
                {"secs": True, "nanos": 0},
                {"secs": 2**64, "nanos": 0},
                {"secs": 0, "nanos": 10**9},
                {"secs": 0, "nanos": 0.5},
            ]
        ):
            with self.subTest(duration=duration):
                directory = self.directory / str(index)

                def generate(*_, directory=directory, duration=duration, **_kwargs):
                    summary = directory / "state" / "generation_summary.json"
                    summary.parent.mkdir(exist_ok=True)
                    contents = copy.deepcopy(self.generation_summary)
                    contents["reports"][0]["stats"]["evaluator_compile_time"] = duration
                    producer.write_json(
                        summary,
                        contents,
                    )

                with (
                    patch.object(producer, "run_cli", side_effect=generate) as run,
                    patch.object(
                        producer,
                        "benchmark_result",
                        return_value=(0.001, [1.0, 0.5], 50),
                    ),
                ):
                    arguments = (
                        sys.executable,
                        self.repository,
                        directory,
                        self.fixture,
                        time.monotonic() + 10,
                    )
                    if index == 0:
                        _, _, metadata = producer.measure(*arguments)
                        self.assertEqual(
                            metadata["generation_evaluator_compile_seconds"], 0
                        )
                        self.assertEqual(run.call_count, 2)
                    else:
                        with self.assertRaises(ValueError):
                            producer.measure(*arguments)
                        self.assertEqual(run.call_count, 1)

    def test_fixed_corpus_cannot_silently_enable_point_cache(self):
        with self.assertRaises(ValueError):
            producer.Fixture(
                self.fixture.card.replace(
                    "enable_cache = false", "enable_cache = true"
                ),
                self.fixture.corpus,
                self.fixture.config,
                self.repository,
            )

    def test_one_fresh_generation_serves_all_methods_with_distinct_runtime_metrics(
        self,
    ):
        directory = self.directory / "all-methods"
        calls = []

        def run(command, repository, log, deadline, **kwargs):
            if "--export-json" in command:
                command = shlex.split(command[-1])
            calls.append(command)
            if "--clean-state" in command:
                producer.write_json(
                    directory / "state" / "generation_summary.json",
                    self.generation_summary,
                )
                logfile = directory / "state" / "logs" / "gammalog-generation.jsonl"
                logfile.parent.mkdir()
                logfile.write_text(
                    "".join(
                        json.dumps(event) + "\n" for event in self.construction_events
                    )
                )
                self.assertIn("#summary", kwargs["logfile_filter"])
                return
            self.assertIn("--read-only-state", command)
            self.assertIn("-n", command)
            commands = producer.tomllib.loads(Path(command[-1]).read_text())["commands"]
            self.assertEqual(commands[-1], "quit --no-save-state")
            method = None
            seen = []
            for text in commands[:-1]:
                tokens = shlex.split(text)
                if tokens[0] == "set":
                    method = tokens[-1].split("=")[1]
                    seen.append(method)
                    continue
                self.assertEqual(tokens[0], "bench")
                index = sum(1 for path in directory.glob(f"bench-{method}-*.json"))
                value = copy.deepcopy(self.value)
                value["point"] = self.all_methods.corpus["points"][index]
                value["discrete_dim"] = self.all_methods.corpus["discrete_dim"]
                timing = (producer.EVALUATOR_METHODS.index(method) + 1) * 0.001
                value["batches"] = [{"total": timing}] * 10
                value["summary"] = [
                    {"category": "Total", "mean_seconds_per_sample": timing}
                ]
                producer.write_json(
                    Path(tokens[tokens.index("--json-output") + 1]), value
                )
            self.assertEqual(seen, list(producer.EVALUATOR_METHODS))

        with patch.object(producer, "run_cli", side_effect=run):
            metrics, outputs, metadata = producer.measure(
                sys.executable,
                self.repository,
                directory,
                self.all_methods,
                time.monotonic() + 10,
            )
        self.assertEqual(len(calls), 2)
        self.assertEqual(sum("--clean-state" in command for command in calls), 1)
        self.assertEqual(metrics["generation_peak_ram_bytes"], 200 * 1024**2)
        self.assertEqual(metadata["generation_peak_ram_bytes"], 200 * 1024**2)
        self.assertEqual(metadata["generation_sampled_peak_ram_bytes"], 128 * 1024**2)
        for index, method in enumerate(producer.EVALUATOR_METHODS):
            self.assertAlmostEqual(
                metrics[f"warm_runtime_seconds_per_sample.{method}"],
                (index + 1) * 0.001,
            )
            self.assertEqual(outputs[method], [1.0, 0.5] * 4)
            self.assertEqual(metadata["evaluator_build_counts"][method], 1)
        self.assertEqual(metrics["evaluator_build_seconds.Iterative"], 2.0)
        self.assertEqual(metrics["evaluator_build_seconds.SummedFunctionMap"], 7.0)

    def test_construction_timings_sum_complete_distinct_stacks(self):
        state = self.directory / "state"
        logs = state / "logs"
        logs.mkdir(parents=True)
        (logs / "gammalog-generation.jsonl").write_text(
            "".join(json.dumps(event) + "\n" for event in self.construction_events * 2)
        )
        metrics, metadata = self.all_methods.construction_metrics(
            state, time.monotonic() + 10
        )
        self.assertEqual(
            metrics,
            {
                "evaluator_build_seconds.Iterative": 4.0,
                "evaluator_build_seconds.SingleParametric": 6.0,
                "evaluator_build_seconds.Summed": 10.0,
                "evaluator_build_seconds.SummedFunctionMap": 14.0,
            },
        )
        self.assertEqual(metadata["construction_orientation_counts"], [6, 6])
        self.assertEqual(
            metadata["evaluator_build_counts"],
            dict.fromkeys(producer.EVALUATOR_METHODS, 2),
        )

    def test_missing_duplicate_or_incomplete_construction_is_rejected(self):
        changes = (
            lambda events: events.clear(),
            lambda events: events.pop(2),
            lambda events: events.insert(2, events[1]),
            lambda events: events.pop(),
            lambda events: events.pop(0),
            lambda events: events.insert(2, events[0]),
            lambda events: events[1].update(elapsed_ms=math.inf),
            lambda events: events[1].update(orientation_count=True),
            lambda events: events.insert(0, []),
        )
        for index, change in enumerate(changes):
            with self.subTest(change=index):
                events = copy.deepcopy(self.construction_events)
                change(events)
                state = self.directory / str(index)
                logs = state / "logs"
                logs.mkdir(parents=True)
                (logs / "gammalog-generation.jsonl").write_text(
                    "".join(json.dumps(event) + "\n" for event in events)
                )
                with self.assertRaises((TypeError, ValueError)):
                    self.all_methods.construction_metrics(state, time.monotonic() + 10)

    def test_invalid_peak_ram_stops_before_runtime(self):
        for index, peak in enumerate((0, -1, True, 0.5, 2**64)):
            with self.subTest(peak=peak):
                directory = self.directory / str(index)
                summary = self.generation_summary | {"peak_ram_bytes": peak}

                def generate(*_args, directory=directory, summary=summary, **_kwargs):
                    producer.write_json(
                        directory / "state" / "generation_summary.json", summary
                    )

                with (
                    patch.object(producer, "run_cli", side_effect=generate) as run,
                    self.assertRaisesRegex(ValueError, "peak RAM"),
                ):
                    producer.measure(
                        sys.executable,
                        self.repository,
                        directory,
                        self.fixture,
                        time.monotonic() + 10,
                    )
                self.assertEqual(run.call_count, 1)

    def test_read_hyperfine_peak_ram_bytes_validates_export(self):
        self.hyperfine_peak_ram.stop()
        export = self.directory / "generation-hyperfine.json"
        producer.write_json(
            export,
            {
                "results": [
                    {
                        "measurements": [
                            {
                                "memory_peak_resident": {
                                    "value": 212074496.0,
                                    "unit": "byte",
                                }
                            }
                        ]
                    }
                ]
            },
        )
        self.assertEqual(producer.read_hyperfine_peak_ram_bytes(export), 212074496)

        invalid_entries = (
            {},
            {"memory_peak_resident": {"value": 1024, "unit": "kibibyte"}},
            {"memory_peak_resident": {"value": 0, "unit": "byte"}},
            {"memory_peak_resident": {"value": -1, "unit": "byte"}},
            {"memory_peak_resident": {"value": True, "unit": "byte"}},
            {"memory_peak_resident": {"value": 0.5, "unit": "byte"}},
            {"memory_peak_resident": {"value": 2**64, "unit": "byte"}},
        )
        for index, measurement in enumerate(invalid_entries):
            with self.subTest(index=index, measurement=measurement):
                bad = self.directory / f"bad-{index}.json"
                producer.write_json(bad, {"results": [{"measurements": [measurement]}]})
                with self.assertRaisesRegex(
                    ValueError, "peak RAM|memory_peak_resident"
                ):
                    producer.read_hyperfine_peak_ram_bytes(bad)

        directory = self.directory / "bad-hyperfine-ram-run"

        def write_bad_export(*_args, **_kwargs):
            producer.write_json(
                directory / "generation-hyperfine.json",
                {"results": [{"measurements": [{}]}]},
            )
            producer.write_json(
                directory / "state" / "generation_summary.json",
                self.generation_summary,
            )

        with (
            patch.object(producer, "run_cli", side_effect=write_bad_export) as run,
            self.assertRaisesRegex(ValueError, "memory_peak_resident"),
        ):
            producer.measure(
                sys.executable,
                self.repository,
                directory,
                self.fixture,
                time.monotonic() + 10,
            )
        self.assertEqual(run.call_count, 1)

    def test_prepared_case_hands_pins_and_original_budget_to_gammabench(self):
        args = SimpleNamespace(
            baseline_commit="a" * 40,
            candidate_commit="b" * 40,
            baseline_binary=Path(sys.executable),
            candidate_binary=Path(sys.executable),
            input_root=self.repository,
            work_dir=self.directory / "private",
            output_dir=self.directory / "public",
        )
        with patch("gammabench.gate.run", return_value=2) as gate:
            self.assertEqual(producer.run_case(args, self.suite, "gl15"), 2)
        prepared = json.loads(gate.call_args.args[0].read_text())
        policy = json.loads(gate.call_args.kwargs["policy_path"].read_text())
        self.assertEqual(policy["budget_seconds"], 240)
        self.assertEqual(policy["pairs"], 5)
        self.assertEqual(policy["thresholds"]["generation_seconds"], [0.20, 0.5])
        self.assertEqual(prepared["gate"]["baseline"]["commit"], "a" * 40)
        self.assertEqual(prepared["gate"]["candidate"]["commit"], "b" * 40)
        self.assertEqual(prepared["tasks"][0]["inputs"], prepared["tasks"][1]["inputs"])
        self.assertEqual(
            prepared["tasks"][0]["process_measurements"]["generation"]["metric"],
            "generation_seconds",
        )

    def test_summed_scalar_corpus_has_nine_coordinates_without_discrete_selectors(self):
        scalar = producer.Fixture.from_suite(
            self.suite, "gl04-q1-squared-orientation-3d", self.repository
        )
        card = scalar.benchmark_card(self.directory)
        commands = producer.tomllib.loads(card.read_text())["commands"]
        for command in commands:
            tokens = shlex.split(command)
            if tokens[0] != "bench":
                continue
            self.assertNotIn("-d", tokens)
            self.assertEqual(tokens.index("--duration") - tokens.index("-x") - 1, 9)

    def test_graph_assets_are_part_of_the_shared_fixture_identity(self):
        corpus = self.fixture.corpus | {"inputs": ["graph.dot"]}
        asset = self.directory / "graph.dot"
        asset.write_text("first input")
        first = producer.Fixture(
            self.fixture.card, corpus, self.fixture.config, self.directory
        )
        asset.write_text("changed numerator")
        second = producer.Fixture(
            self.fixture.card, corpus, self.fixture.config, self.directory
        )
        self.assertNotEqual(
            first.hashes["fixture_sha256"], second.hashes["fixture_sha256"]
        )

    def test_scalar_corpus_rejects_malformed_dimensions_and_external_assets(self):
        for field, value in [
            ("continuous_dimension", 0),
            ("continuous_dimension", 4),
            ("continuous_dimension", 9),
            ("discrete_dim", [-1]),
            ("inputs", ["../graph.dot"]),
            ("inputs", ["/graph.dot"]),
        ]:
            with self.subTest(field=field, value=value):
                corpus = copy.deepcopy(self.fixture.corpus)
                corpus[field] = value
                with self.assertRaises(ValueError):
                    producer.Fixture(
                        self.fixture.card,
                        corpus,
                        self.fixture.config,
                        self.fixture.input_root,
                    )

    def test_registered_corpus_covers_three_nonzero_scalar_probes_in_all_routes(self):
        cases = producer.Fixture.cases(self.suite)
        expected = {"gl15"} | {
            f"{probe}-{route}"
            for probe in (
                "gl04-q1-squared",
                "gl16-q7-squared",
                "gl02-energy-quartic",
                "scalar-3l-corpus",
            )
            for route in ("orientation-3d", "explicit-3d", "projected-4d")
        }
        self.assertEqual(
            cases.keys(),
            expected
            | {
                "gl16-evaluator-aliases",
                "gl1-evaluator-guards",
                "gl1-thermal",
                "gl1-thermal-tensors",
                "gamma-star-ddbar-top-bubble",
                "gl638-overlap-subspace",
                "sm-gl1-state-io",
                "ghg-3l-uv",
                "gl297-nnlo-thresholds",
                "paper-massless-soft-cff4d-arb",
                "bmhv-settled-summands",
                "colour-first-scheduling",
                "gl04-q1-squared-ltd-vs-cff-4d",
                "ew-diagram-grouping",
            },
        )
        for name in expected:
            with self.subTest(case=name):
                fixture = producer.Fixture.from_suite(self.suite, name, self.repository)
                self.assertEqual(len(fixture.corpus["points"]), 4)
                if name != "gl15":
                    self.assertEqual(fixture.corpus["continuous_dimension"], 9)
                    self.assertEqual(fixture.corpus["discrete_dim"], [])
                    self.assertEqual(
                        fixture.config["correctness_tolerance"]["absolute"], 0
                    )

    def test_registered_evaluator_probes_build_all_methods_from_hashed_graphs(self):
        for name, dimension, absolute, graph in (
            ("gl16-evaluator-aliases", 9, 0.0, "scalar-3l-gl16-q7-squared.dot"),
            ("gl1-evaluator-guards", 6, 1e-14, "gluon-self-energy-gl1.dot"),
        ):
            with self.subTest(case=name):
                fixture = producer.Fixture.from_suite(self.suite, name, self.repository)
                self.assertEqual(len(fixture.corpus["points"]), 2)
                self.assertEqual(fixture.corpus["continuous_dimension"], dimension)
                self.assertEqual(fixture.corpus["discrete_dim"], [0, 0])
                self.assertEqual(
                    fixture.config["correctness_tolerance"]["absolute"], absolute
                )
                self.assertEqual(set(fixture.methods), set(producer.EVALUATOR_METHODS))
                self.assertEqual(fixture.config["reference_method"], "SingleParametric")
                self.assertEqual(
                    set(fixture.metrics),
                    {
                        "generation_seconds",
                        "generation_peak_ram_bytes",
                        *{
                            f"{metric}.{method}"
                            for metric in producer.MODE_METRICS
                            for method in producer.EVALUATOR_METHODS
                        },
                    },
                )
                card = producer.tomllib.loads(fixture.card)
                runtime = card["default_runtime_settings"]
                self.assertEqual(runtime["sampling"]["orientations"], "summed")
                self.assertEqual(
                    runtime["general"]["evaluator_method"], "SingleParametric"
                )
                evaluator = (
                    card["cli_settings"]["global"]
                    .get("generation", {})
                    .get("evaluator", {})
                    .copy()
                )
                # Cards can set generation options in TOML or via their ordered CLI commands.
                prefix = "global.generation.evaluator."
                for command in card["commands"]:
                    tokens = shlex.split(command)
                    if tokens[:3] == ["set", "global", "kv"]:
                        for setting in tokens[3:]:
                            key, _, value = setting.partition("=")
                            if key.startswith(prefix):
                                evaluator[key.removeprefix(prefix)] = (
                                    producer.tomllib.loads("value=" + value)["value"]
                                )
                for flag in (
                    "iterative_orientation_optimization",
                    "summed",
                    "summed_function_map",
                ):
                    self.assertIs(evaluator[flag], True)
                self.assertIs(evaluator["compile"], False)
                self.assertIs(evaluator["store_atom"], False)
                graph_input = "benchmarks/performance/" + graph
                self.assertIn(graph_input, fixture.corpus["inputs"])
                self.assertTrue(
                    any(
                        shlex.split(command)[:3] == ["import", "graphs", graph_input]
                        for command in card["commands"]
                    )
                )
                graph_path = self.repository / graph_input
                read_bytes = Path.read_bytes

                def changed_graph(path, graph_path=graph_path, read_bytes=read_bytes):
                    contents = read_bytes(path)
                    return contents + b"\n" if path == graph_path else contents

                with patch.object(Path, "read_bytes", changed_graph):
                    changed = producer.Fixture.from_suite(
                        self.suite, name, self.repository
                    )
                self.assertNotEqual(
                    fixture.hashes["fixture_sha256"], changed.hashes["fixture_sha256"]
                )

    def test_thermal_probe_keeps_nested_qcd_uv_forests(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "gl1-thermal", self.repository
        )
        card = producer.tomllib.loads(fixture.card)
        generation = card["cli_settings"]["global"]["generation"]
        # Vacuum subtraction would drop the two-loop forest nesting both
        # one-loop counterterms of this QCD graph.
        self.assertEqual(
            generation["medium"],
            {"mode": "thermodynamic_equilibrium", "vacuum_subtraction": False},
        )
        self.assertIs(generation["uv"]["subtract_uv"], True)
        self.assertGreater(
            card["default_runtime_settings"]["general"]["inverse_temperature"], 0
        )
        self.assertIn(
            "benchmarks/performance/gluon-self-energy-gl1.dot", fixture.corpus["inputs"]
        )
        self.assertEqual(fixture.methods, ["SingleParametric", "SummedFunctionMap"])
        self.assertEqual(fixture.config["reference_method"], "SingleParametric")

    def test_thermal_tensor_probe_only_leaves_the_tensor_algebra_to_generation(self):
        thermal = producer.Fixture.from_suite(
            self.suite, "gl1-thermal", self.repository
        )
        fixture = producer.Fixture.from_suite(
            self.suite, "gl1-thermal-tensors", self.repository
        )
        self.assertEqual(fixture.methods, ["SingleParametric"])
        self.assertEqual(fixture.corpus, thermal.corpus)
        expected = producer.tomllib.loads(thermal.card)
        generation = expected["cli_settings"]["global"]["generation"]
        self.assertIs(generation["evaluator"]["do_algebra"], True)
        generation["evaluator"] |= {"do_algebra": False, "summed_function_map": False}
        generation["orientation_pattern"] = {"pat": "(0,0,+,x_,y_,z_,w_)"}
        # The baseline of the pull request adding this case lacks this setting.
        self.assertNotIn("numerator_family_split", generation["evaluator"])
        self.assertEqual(producer.tomllib.loads(fixture.card), expected)

    def test_tensor_reduction_probe_keeps_nested_integrated_uv(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "gamma-star-ddbar-top-bubble", self.repository
        )
        card = producer.tomllib.loads(fixture.card)
        generation = card["cli_settings"]["global"]["generation"]
        # Without integrated counterterms most of the tensor reduction disappears.
        self.assertIs(generation["uv"]["subtract_uv"], True)
        self.assertIs(generation["uv"]["generate_integrated"], True)
        # Compilation or extra evaluators would dilute the symbolic work.
        for flag in (
            "compile",
            "store_atom",
            "summed",
            "summed_function_map",
            "iterative_orientation_optimization",
        ):
            self.assertIs(generation["evaluator"][flag], False)
        graph = "benchmarks/performance/gamma-star-ddbar-top-bubble.dot"
        self.assertEqual(fixture.corpus["inputs"], [graph])
        self.assertTrue(
            any(
                shlex.split(command)[:3] == ["import", "graphs", graph]
                for command in card["commands"]
            )
        )
        self.assertEqual(
            fixture.metrics,
            [
                "generation_seconds",
                "warm_runtime_seconds_per_sample.SingleParametric",
                "generation_peak_ram_bytes",
            ],
        )
        self.assertEqual(fixture.corpus["continuous_dimension"], 6)
        self.assertEqual(len(fixture.corpus["points"]), 2)

    def test_threshold_probe_keeps_overlapping_cross_section_counterterms(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "gl638-overlap-subspace", self.repository
        )
        card = producer.tomllib.loads(fixture.card)
        generation = card["cli_settings"]["global"]["generation"]
        runtime = card["default_runtime_settings"]
        self.assertEqual(
            generation["threshold_subtraction"],
            {"enable_thresholds": True, "check_esurface_at_generation": True},
        )
        self.assertEqual(
            generation["orientation_pattern"],
            {"pat": "(+,+,+,-,-,-,-,+,-,0,+,0,+,+,+)"},
        )
        # An overriding center setting would bypass the overlap SOCPs.
        self.assertEqual(
            runtime["subtraction"], {"disable_threshold_subtraction": False}
        )
        # The guarded canonical pass serves only the default first Double level.
        self.assertEqual(runtime["stability"], {"rotation_axis": []})
        self.assertEqual(
            fixture.corpus["inputs"], ["benchmarks/performance/epem-ttxh-gl638.dot"]
        )
        # The embedded two-loop subspace groups several threshold surfaces.
        graph = (self.repository / fixture.corpus["inputs"][0]).read_text()
        self.assertIn("subspace = [3, 7]", graph)
        self.assertEqual(fixture.corpus["continuous_dimension"], 12)
        self.assertEqual(fixture.corpus["discrete_dim"], [0, 1])
        self.assertEqual(len(fixture.corpus["points"]), 4)
        self.assertEqual(fixture.methods, ["SingleParametric"])

    def test_three_loop_probe_builds_qcd_uv_forests_from_hashed_graphs(self):
        name = "ghg-3l-uv"
        fixture = producer.Fixture.from_suite(self.suite, name, self.repository)
        self.assertFalse(fixture.precise)
        self.assertEqual(fixture.corpus["continuous_dimension"], 9)
        self.assertEqual(fixture.corpus["discrete_dim"], [])
        self.assertEqual(len(fixture.corpus["points"]), 2)
        self.assertEqual(
            fixture.metrics,
            [
                "generation_seconds",
                "warm_runtime_seconds_per_sample.SingleParametric",
                "generation_peak_ram_bytes",
            ],
        )
        card = producer.tomllib.loads(fixture.card)
        # Disabling subtraction would skip the forests and every power count;
        # integrated counterterms stay off so local UV generation stays within budget.
        uv = card["cli_settings"]["global"]["generation"]["uv"]
        self.assertIs(uv["subtract_uv"], True)
        self.assertIs(uv["generate_integrated"], False)
        sampling = card["default_runtime_settings"]["sampling"]
        self.assertEqual(sampling["graphs"], "summed")
        self.assertEqual(sampling["orientations"], "summed")
        self.assertIs(sampling["lmb_multichanneling"], False)
        imports = [
            command
            for command in card["commands"]
            if command.startswith("import graphs ")
        ]
        self.assertEqual(len(imports), 1)
        self.assertEqual(shlex.split(imports[0])[2], "corpus-graphs.dot")
        read_bytes = Path.read_bytes
        for graph in ("d2", "d9"):
            with self.subTest(graph=graph):
                self.assertIn(f"digraph {graph} ", fixture.combined_dot)
                graph_input = f"benchmarks/performance/ghost-self-energy-3l-{graph}.dot"
                self.assertIn(graph_input, fixture.corpus["inputs"])
                graph_path = self.repository / graph_input
                graph_text = graph_path.read_text()
                for lmb_id in (0, 1, 2):
                    self.assertIn(f"[lmb_id={lmb_id} ", graph_text)

                def changed_graph(path, graph_path=graph_path):
                    contents = read_bytes(path)
                    return contents + b"\n" if path == graph_path else contents

                with patch.object(Path, "read_bytes", changed_graph):
                    changed = producer.Fixture.from_suite(
                        self.suite, name, self.repository
                    )
                self.assertNotEqual(
                    fixture.hashes["fixture_sha256"], changed.hashes["fixture_sha256"]
                )

    @staticmethod
    def write_groups(directory, groups):
        """Write one DOT file per group, given the ratio of each source diagram."""
        directory.mkdir(parents=True)
        for index, (members, factor) in enumerate(groups):
            head = "feynkit_generator_factor::{}::"
            weight = f"({head}AutG(1))^(-1)*{head}InternalFermionLoopSign(-1)"
            terms = [
                f"{head}NumeratorDependentGrouping({source},{ratio},{weight})"
                for source, ratio in members.items()
            ]
            name = f"GL{min(members):02}"
            (directory / f"{name}.dot").write_text(
                f"digraph {name} {{\n"
                f'    group_id = "{index}";\n'
                '    is_group_master = "true";\n'
                f'    overall_factor = "{"+".join(terms) if terms[1:] else weight}";\n'
                f'    overall_factor_evaluated = "{factor}";\n\n'
                "\tv0 [id=0];\n"
                "\texte0\t [style=invis];\n"
                '\texte0\t-> v0:0\t [id=0 dir=none  name="e0" particle="a"];\n'
                '\tv0:1\t-> v0:2\t [id=1  lmb_rep="K(0,a___)" particle="u"];\n'
                "}\n"
            )

    def grouping_inventory(self, groups):
        fixture = producer.Fixture.from_suite(
            self.suite, "ew-diagram-grouping", self.repository
        )
        with tempfile.TemporaryDirectory(dir=self.directory) as temporary:
            directory = Path(temporary) / "graphs"
            self.write_groups(directory, groups)
            return fixture.inventory(fixture.groups(directory))

    def test_grouping_card_keeps_electroweak_parameters_symbolic(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "ew-diagram-grouping", self.repository
        )
        self.assertEqual(fixture.timeout, 240)
        self.assertEqual(
            fixture.metrics, ["generation_seconds", "generation_peak_ram_bytes"]
        )
        self.assertNotIn("evaluator_methods", fixture.config)
        commands = [
            shlex.split(command)
            for command in producer.tomllib.loads(fixture.card)["commands"]
        ]
        generated = []
        for tokens in commands:
            if tokens[0] != "generate":
                continue
            kind = {"xs": "cross_sections", "amp": "amplitudes"}[tokens[1]]
            process, integrand = (
                tokens[tokens.index(flag) + 1] for flag in ("-p", "-i")
            )
            generated.append(f"{kind}/{process}/{integrand}")
            self.assertIn("--only-diagrams", tokens)
            # Numerical parameters would bypass the exact shared-field scalars.
            self.assertIn(
                "--fully-numerical-substitution-when-comparing-numerators=false",
                tokens,
            )
            self.assertEqual(
                tokens[tokens.index("--numerator-grouping") + 1],
                "group_identical_graphs_up_to_scalar_rescaling",
            )
            particles = tokens[tokens.index("|") + 1 : tokens.index("--only-diagrams")]
            self.assertLessEqual({"d", "t", "a", "z"}, set(particles))
        self.assertEqual(generated, fixture.integrands)

    def test_grouping_inventory_is_exact_and_independent_of_file_order(self):
        groups = [
            ({0: 1}, "-1"),
            ({1: 1}, "2/4"),
            ({2: 1, 3: 1, 4: 16, 10: "-32/2"}, "-34"),
        ]
        inventory = self.grouping_inventory(groups)
        self.assertEqual(self.grouping_inventory(groups[::-1]), inventory)
        head = "feynkit_generator_factor::{}::"
        weight = f"({head}AutG(1))^(-1)*{head}InternalFermionLoopSign(-1)"
        edges = [["exte0", "v0", "a"], ["v0", "v0", "u"]]
        members = [[2, "1/1"], [3, "1/1"], [4, "16/1"], [10, "-16/1"]]
        records = [
            [1, 0, "-1/1", [[0, "1/1", weight]], edges],
            [1, 1, "1/2", [[1, "1/1", weight]], edges],
            [4, 2, "-34/1", [[*member, weight] for member in members], edges],
        ]
        digest = hashlib.sha256(
            json.dumps(records, separators=(",", ":")).encode()
        ).hexdigest()
        self.assertEqual(inventory[:2], [3, 6])
        self.assertEqual(inventory[2::2], [1] * 8)
        self.assertEqual(
            "".join(f"{value - 1:08x}" for value in inventory[3::2]), digest
        )
        # The comparator reads doubles: every value must survive the conversion.
        self.assertTrue(all(type(value) is int for value in inventory))
        self.assertEqual([int(float(value)) for value in inventory], inventory)

    def test_grouping_digest_words_are_exact_nonzero_pairs(self):
        for digest in (bytes(32), b"\xff" * 32):
            sha256 = SimpleNamespace(digest=lambda digest=digest: digest)
            with patch.object(producer.hashlib, "sha256", return_value=sha256):
                inventory = producer.GroupingFixture.inventory([(1, "1/1", [], [])])
            self.assertEqual(
                inventory, [1, 1] + [1, int.from_bytes(digest[:4], "big") + 1] * 8
            )

    def test_grouping_changes_are_correctness_mismatches(self):
        from gammabench.gate_policy import PairedGate

        merged = ({3: 1, 4: 1, 5: 16, 6: 16}, "-34")
        pairs = [({7: 1, 8: 1}, "-2"), ({9: 1, 10: 1}, "-2")]
        reference = [({0: 1}, "-1"), ({2: 1}, "1/2"), merged, *pairs]
        singles, others = reference[:2], [*reference[:2], *pairs]
        shifted = str(-34 + Fraction(1, 10**18))
        self.assertEqual(float(Fraction(shifted)), -34.0)
        changes = {
            "factor within double rounding": [*others, (merged[0], shifted)],
            "ratios with an equal sum": [*others, ({3: 1, 4: 1, 5: 15, 6: 17}, "-34")],
            "ratios of other members": [*others, ({3: 1, 4: 16, 5: 1, 6: 16}, "-34")],
            "ratio within double rounding": [
                *others,
                ({3: 1, 4: 1, 5: 16, 6: 16 + Fraction(1, 10**18)}, "-34"),
            ],
            "regrouped members": [
                *singles,
                merged,
                ({7: 1, 9: 1}, "-2"),
                ({8: 1, 10: 1}, "-2"),
            ],
            "another unmerged diagram": [({1: 1}, "-1"), *reference[1:]],
            "exchanged unmerged factors": [
                ({0: 1}, "1/2"),
                ({2: 1}, "-1"),
                *reference[2:],
            ],
            "lost sign": [({0: 1}, "1"), *reference[1:]],
            "lost group": reference[1:],
            "missed merge": [*others, ({3: 1, 4: 1}, "-2"), ({5: 1, 6: 1}, "-32")],
            "wrong merge": [({0: 1, 2: 1}, "-1/2"), *reference[2:]],
        }
        identity = {
            key: "c" * 64
            for key in ("fixture_sha256", "corpus_sha256", "config_sha256")
        }
        gate = PairedGate(
            "a" * 40, "b" * 40, {"generation_seconds": [0.2, 0.5]}, ["Grouping"]
        )

        def status(candidate):
            before, after = map(self.grouping_inventory, (reference, candidate))
            self.assertEqual(before == after, candidate is reference)
            report = gate.analyze(
                {
                    "schema_version": 2,
                    "baseline": identity | {"commit": "a" * 40},
                    "candidate": identity | {"commit": "b" * 40},
                    "required_metrics": ["generation_seconds"],
                    "output_groups": ["Grouping"],
                    "reference_group": "Grouping",
                    "correctness_tolerance": {"absolute": 0.0, "relative": 0.0},
                    "discovery": {
                        "run_id": 1,
                        "pairs": [
                            {
                                "order": "AB" if index % 2 == 0 else "BA",
                                "baseline": {"generation_seconds": 2.0},
                                "candidate": {"generation_seconds": 1.0},
                                "baseline_output": {"Grouping": before},
                                "candidate_output": {"Grouping": after},
                            }
                            for index in range(5)
                        ],
                    },
                }
            )
            self.assertEqual(report["invalid_input"], 0)
            return report["status"]

        self.assertEqual(status(reference), 0)
        for change, candidate in changes.items():
            with self.subTest(change=change):
                self.assertEqual(status(candidate), 1)

    def test_grouping_rejects_unusable_evidence(self):
        for groups in (
            [],
            [({0: 1, 1: 1}, "cw^2/sw^2")],
            [({0: 1, 1: "cw^2/sw^2"}, "2")],
            [({0: 1, 1: 0}, "1")],
            [({0: 1, 1: -1}, "0")],
            [({0: 1}, "1/0")],
            [({0: 1}, "0.5")],
            [({0: 1, 2: 1}, "2"), ({1: 1, 2: 1}, "2")],
        ):
            with self.subTest(groups=groups), self.assertRaises(ValueError):
                self.grouping_inventory(groups)

    def test_grouping_binds_the_diagram_of_every_master(self):
        directory = self.directory / "graphs"
        self.write_groups(directory, [({0: 1}, "1")])
        path = directory / "GL00.dot"
        record = producer.GroupingFixture.group(path)
        text = path.read_text()
        path.write_text(text.replace('particle="u"', 'particle="d"'))
        self.assertNotEqual(producer.GroupingFixture.group(path), record)
        # The group number and the momentum routing do not describe the group.
        path.write_text(text.replace("K(0,", "K(1,").replace('id = "0"', 'id = "5"'))
        self.assertEqual(producer.GroupingFixture.group(path), record)

    def test_grouping_accepts_one_complete_graph_per_file(self):
        directory = self.directory / "graphs"
        self.write_groups(directory, [({0: 1, 1: 1}, "2")])
        path = directory / "GL00.dot"
        text = path.read_text()
        producer.GroupingFixture.group(path)
        statements = [line for line in text.splitlines(True) if " = " in line]
        self.assertEqual(len(statements), 4)
        master, factor, evaluated = statements[1:]
        broken = {
            "empty file": "",
            "second graph": text + text,
            "second graph with another name": text + text.replace("GL00", "GL01"),
            "nested graph": text.replace("\tv0 [id=0];\n", text),
            "graph on one line": text.replace("}\n", "} digraph GL01 {}\n"),
            "another graph": text.replace("GL00", "GL01"),
            "truncated graph": text.removesuffix("}\n"),
            "not a master": text.replace('"true"', '"false"'),
            "missing master flag": text.replace(master, ""),
            "missing factor": text.replace(factor, ""),
            "missing evaluated factor": text.replace(evaluated, ""),
            "conflicting factor": text.replace(
                evaluated, evaluated + evaluated.replace('"2"', '"3"')
            ),
            "edge without a particle": text.replace(' particle="u"', ""),
            "scaled member": text.replace('factor = "', 'factor = "2*'),
            "product of members": text.replace("+feynkit", "*feynkit"),
            "foreign master": text.replace("Grouping(0,", "Grouping(2,"),
            "empty factor": text.replace(factor, '\toverall_factor = "";\n'),
            "trailing statement on edge": text.replace(
                'particle="u"];\n',
                'particle="u"]; } digraph GL01 { v1 [id=1];\n',
            ),
            "extra edge on edge line": text.replace(
                'particle="u"];\n',
                'particle="u"]; v0 -> v1 [id=9 particle="a"];\n',
            ),
        } | {
            f"duplicate {line.split()[0]}": text.replace(line, line * 2)
            for line in statements
        }
        for name, content in broken.items():
            self.assertNotEqual(content, text)
            path.write_text(content)
            with self.subTest(case=name), self.assertRaises(ValueError):
                producer.GroupingFixture.group(path)
        path.write_text(text)
        # Renaming a merged group's master to a non-unit-ratio member fails,
        # and renaming even a unit-ratio master changes the group record.
        scaled_path = directory / "GL01.dot"
        scaled_text = text.replace("digraph GL00", "digraph GL01").replace(
            "Grouping(1,1,", "Grouping(1,16,"
        )
        scaled_path.write_text(scaled_text)
        with self.assertRaises(ValueError):
            producer.GroupingFixture.group(scaled_path)
        scaled_path.write_text(text.replace("digraph GL00", "digraph GL01"))
        self.assertNotEqual(
            producer.GroupingFixture.group(scaled_path),
            producer.GroupingFixture.group(path),
        )
        scaled_path.unlink()
        (directory / "extra.txt").touch()
        with self.assertRaises(ValueError):
            producer.Fixture.from_suite(
                self.suite, "ew-diagram-grouping", self.repository
            ).groups(directory)

    def test_grouping_requires_the_kind_of_every_integrand(self):
        name = "ew-diagram-grouping"
        workload = self.suite["workloads"][name]
        path = "cross_sections/epem_ttx/NNLO"
        for integrands in ([], ["epem_ttx/NNLO"], ["other/epem_ttx/NNLO"], [path] * 2):
            with (
                self.subTest(integrands=integrands),
                patch.dict(workload, integrands=integrands),
                self.assertRaises(ValueError),
            ):
                producer.Fixture.from_suite(self.suite, name, self.repository)

    def test_grouping_measures_generation_and_exports_the_saved_groups(self):
        from gammabench.gate import numeric_tree

        fixture = producer.Fixture.from_suite(
            self.suite, "ew-diagram-grouping", self.repository
        )
        saved = {
            "cross_sections/epem_ttx/NNLO": [({0: 1}, "1"), ({1: 1, 2: 1}, "2")],
            "amplitudes/photon_self_energy/EW": [({0: 1, 1: 1, 3: 16, 4: 16}, "-34")],
        }
        cases = (
            ("complete", saved, True),
            ("missing", dict(list(saved.items())[:1]), False),
            ("extra", saved | {"amplitudes/other/EW": [({0: 1}, "1")]}, False),
            # The same process and integrand names under the other kind.
            (
                "other kind",
                {"amplitudes/epem_ttx/NNLO": [({0: 1}, "1")]} | saved,
                False,
            ),
            (
                "wrong kind",
                {
                    path.replace("cross_sections", "amplitudes"): saved[path]
                    for path in saved
                },
                False,
            ),
            ("empty extra", saved | {"amplitudes/epem_ttx/NNLO": []}, False),
            ("nested", saved | {"amplitudes/photon_self_energy/EW/GL9.dot": []}, False),
        )
        for name, graphs, accepted in cases:
            directory = self.directory / name
            calls = []

            def run(command, *_, calls=calls, graphs=graphs, directory=directory, **__):
                calls.append(command)
                if "--read-only-state" in command:
                    for path, groups in graphs.items():
                        self.write_groups(directory / "dots/processes" / path, groups)

            arguments = (
                sys.executable,
                self.repository,
                directory,
                fixture,
                time.monotonic() + 10,
            )
            with (
                self.subTest(case=name),
                patch.object(producer, "run_cli", side_effect=run),
            ):
                if not accepted:
                    with self.assertRaises(ValueError):
                        producer.measure(*arguments)
                    continue
                metrics, outputs, metadata = producer.measure(*arguments)
                self.assertEqual(
                    metrics,
                    {
                        "generation_seconds": 10.0,
                        "generation_peak_ram_bytes": 200 * 1024**2,
                    },
                )
                # One timed generation, then the export outside Hyperfine.
                self.assertIn("--export-json", calls[0])
                self.assertNotIn("--export-json", calls[1])
                self.assertEqual(len(calls), 2)
                # The amplitude precedes the cross section, with 18 values each.
                inventory = outputs["Grouping"]
                self.assertEqual(len(inventory), 36)
                self.assertEqual(inventory[:2], [1, 4])
                self.assertEqual(inventory[18:20], [2, 3])
                self.assertTrue(numeric_tree([metrics, outputs, metadata]))
                self.assertEqual(
                    metadata["grouping"],
                    {
                        "amplitudes.photon_self_energy.EW": {"groups": 1, "members": 4},
                        "cross_sections.epem_ttx.NNLO": {"groups": 2, "members": 3},
                    },
                )

    @staticmethod
    def mount(path, kind=b"tmpfs"):
        return b"%b %b %b rw 0 0\n" % (kind, producer.mount_table_path(path), kind)

    @staticmethod
    def room(free_bytes=1024**3, free_inodes=100_000, inodes=200_000):
        """Free space for unprivileged users; root may also use a reserve."""
        return SimpleNamespace(
            f_frsize=4096,
            f_bsize=1024**2,
            f_bavail=free_bytes // 4096,
            f_bfree=1024**3,
            f_files=inodes,
            f_favail=free_inodes,
            f_ffree=100_000,
        )

    def shared_memory(self, name="shm"):
        """Replace `/dev/shm` and its state, so no test depends on the host."""
        shared = self.directory / name
        shared.mkdir()
        mounts = self.directory / "mounts"
        mounts.write_bytes(self.mount("/proc", b"proc") + self.mount(shared))
        for replacement in (
            patch.object(producer, "SHARED_MEMORY", shared),
            patch.object(producer, "MOUNT_TABLE", mounts),
            patch.object(producer.os, "statvfs", return_value=self.room()),
        ):
            replacement.start()
            self.addCleanup(replacement.stop)
        return shared

    def failed_scratch(self, shared, code):
        """Let only the creation of a temporary folder in `shared` fail."""
        create = tempfile.mkdtemp

        def mkdtemp(suffix=None, prefix=None, dir=None):
            if dir is not None and Path(dir) == shared:
                raise OSError(code, os.strerror(code), str(dir))
            return create(suffix, prefix, dir)

        return patch.object(tempfile, "mkdtemp", side_effect=mkdtemp)

    @staticmethod
    def failed_removal(*paths):
        """Let only the removal of these folders fail."""
        remove = os.rmdir

        def rmdir(path, *, dir_fd=None):
            # The runner names a child only relative to its open folder.
            status = os.stat(path, dir_fd=dir_fd, follow_symlinks=False)
            if any(
                os.path.samestat(status, kept.lstat())
                for kept in paths
                if kept.exists()
            ):
                raise OSError(errno.EROFS, os.strerror(errno.EROFS), str(path))
            return remove(path, dir_fd=dir_fd)

        return patch.object(os, "rmdir", side_effect=rmdir)

    @staticmethod
    def identity(path):
        status = path.lstat()
        return status.st_dev, status.st_ino

    def state_io_run(
        self, name, change=lambda process, export, state: None, task=None, suite=None
    ):
        """Measure the state I/O case with a fake CLI and genuine export parsing.

        Given a `task` of the prepared `suite`, run its adapter command instead of
        measuring directly.
        """
        fixture = producer.Fixture.from_suite(
            self.suite, "sm-gl1-state-io", self.repository
        )
        directory = self.directory / name / "trial"
        calls = []

        def save(target):
            target.mkdir()
            (target / "state_manifest.toml").write_text("version = 1")
            (target / "symbolica_state.bin").write_bytes(b"archive")

        def run(command, repository, log, deadline, **_kwargs):
            timed = "--export-json" in command
            process = log.stem
            target = shlex.split(command[-1]) if timed else command
            state = Path(target[target.index("-s") + 1])
            commands = producer.tomllib.loads(Path(target[-1]).read_text())["commands"]
            calls.append((process, state.name, target, commands))
            if process == "generation":
                save(state)
                summary = copy.deepcopy(self.generation_summary)
                summary["reports"][0]["graph_name"] = "GL1"
                producer.write_json(state / "generation_summary.json", summary)
            elif process == "state_save":
                for text in commands[:-1]:
                    tokens = shlex.split(text)
                    self.assertEqual(tokens[:3], ["save", "state", "-p"])
                    save(Path(tokens[3]))
            elif process == "benchmark":
                for index, point in enumerate(fixture.corpus["points"]):
                    producer.write_json(
                        directory / f"bench-SingleParametric-{index}.json",
                        self.value
                        | {
                            "integrand_name": "2L",
                            "point": point,
                            "discrete_dim": [0, 0],
                            "target_seconds": fixture.config["bench_duration_seconds"],
                        },
                    )
            if timed:
                seconds = {"generation": 6.0, "state_save": 2.0, "state_load": 1.0}
                export = {
                    "schema_version": 2,
                    "metadata": {"hyperfine_version": "2.0.0"},
                    "primary_metric": "time_wall_clock",
                    "results": [
                        {
                            "command": command[-1],
                            "measurements": [
                                {
                                    "time_wall_clock": {
                                        "value": seconds[process],
                                        "unit": "second",
                                    },
                                    "exit_code": 0,
                                }
                            ],
                        }
                    ],
                }
                change(process, export["results"][0], directory / "state")
                producer.write_json(
                    Path(command[command.index("--export-json") + 1]), export
                )

        self.hyperfine_read.stop()
        try:
            with patch.object(producer, "run_cli", side_effect=run):
                if task is None:
                    result = producer.measure(
                        sys.executable,
                        self.repository,
                        directory,
                        fixture,
                        time.monotonic() + 10,
                    )
                else:
                    result = directory.parent / "result.json"
                    context = {
                        "{suite_dir}": suite.parent,
                        "{workdir}": directory.parent,
                        "{result}": result,
                        "{deadline}": time.monotonic() + 10,
                        "{tool:python}": sys.executable,
                        "{tool:" + task["variant"] + "}": sys.executable,
                    }
                    arguments = task["argv"][1:]
                    for key, value in context.items():
                        arguments = [
                            argument.replace(key, str(value)) for argument in arguments
                        ]
                    with patch.object(sys, "argv", arguments):
                        self.assertEqual(producer.sample_main(), 0)
        finally:
            self.hyperfine_read.start()
        return directory, calls, result

    def test_state_io_times_a_save_and_a_load_then_evaluates_the_resaved_state(self):
        self.shared_memory()
        directory, calls, (metrics, outputs, metadata) = self.state_io_run("good")
        self.assertEqual(
            metrics,
            {
                "generation_seconds": 6.0,
                "state_save_seconds": 2.0,
                "state_load_seconds": 1.0,
                "warm_runtime_seconds_per_sample.SingleParametric": 0.001,
                "generation_peak_ram_bytes": 200 * 1024**2,
            },
        )
        self.assertEqual(outputs, {"SingleParametric": [1.0, 0.5] * 2})
        self.assertEqual(metadata["symbolica_state_bytes"], 7)
        self.assertEqual(metadata["resaved_symbolica_state_bytes"], [7] * 50)
        self.assertEqual(
            [(process, state) for process, state, _, _ in calls],
            [
                ("generation", "state"),
                ("state_save", "state"),
                ("state_load", "state"),
                ("benchmark", "resaved-state-49"),
            ],
        )
        for _, _, target, commands in calls[1:]:
            # These options exist on every supported baseline CLI.
            self.assertEqual(target[1:4], ["--read-only-state", "-n", "-s"])
            self.assertEqual(commands[-1], "quit --no-save-state")
        self.assertEqual(len(calls[1][3]), 51)
        self.assertEqual(calls[2][3], ["quit --no-save-state"])

        # Gammabench must be able to match every export to its registered target.
        with patch("gammabench.gate.run", return_value=0) as gate:
            producer.run_case(self.state_io_args("good"), self.suite, "sm-gl1-state-io")
        definition = json.loads(gate.call_args.args[0].read_text())
        policy = json.loads(gate.call_args.kwargs["policy_path"].read_text())
        self.assertEqual(policy["thresholds"].keys(), metrics.keys())
        for metric in producer.STATE_PROCESSES:
            self.assertEqual(
                policy["thresholds"][metric], list(producer.THRESHOLDS[metric])
            )
            self.assertEqual(definition["metrics"][metric]["unit"], "s")
        targets = {process: target for process, _, target, _ in calls}
        for task in definition["tasks"]:
            measurements = task["process_measurements"]
            self.assertEqual(
                {name: value["metric"] for name, value in measurements.items()},
                {
                    "generation": "generation_seconds",
                    "state_save": "state_save_seconds",
                    "state_load": "state_load_seconds",
                },
            )
            for name, value in measurements.items():
                expanded = [
                    argument.replace(
                        "{tool:" + task["variant"] + "}", sys.executable
                    ).replace("{workdir}", str(directory.parent))
                    for argument in value["argv"]
                ]
                self.assertEqual(expanded, targets[name])
                self.assertTrue(
                    (directory.parent / value["path"]).is_file(), value["path"]
                )

    def state_io_args(self, name):
        return SimpleNamespace(
            baseline_commit="a" * 40,
            candidate_commit="b" * 40,
            baseline_binary=Path(sys.executable),
            candidate_binary=Path(sys.executable),
            input_root=self.repository,
            work_dir=self.directory / f"{name}-private",
            output_dir=self.directory / f"{name}-public",
        )

    @staticmethod
    def saved_copies(calls):
        return [Path(shlex.split(text)[3]) for text in calls[1][3][:-1]]

    def test_state_io_stages_saves_on_tmpfs_and_keeps_the_evaluated_copy(self):
        shared = self.shared_memory()
        staged = []

        def observe(process, _export, _state):
            if process == "state_load":
                staged.extend(shared.glob("*/*/symbolica_state.bin"))

        directory, calls, _ = self.state_io_run("staged", observe)
        copies = self.saved_copies(calls)
        (scratch,) = {copy.parent for copy in copies}
        self.assertEqual(scratch.parent, shared)
        self.assertRegex(scratch.name, "^gammaloop-state-io-")
        # Every copy exists until both timed processes have finished.
        self.assertEqual({path.parent for path in staged}, set(copies))
        self.assertEqual(list(shared.iterdir()), [])
        # Only the evaluated copy reaches the trial directory, complete.
        evaluated = directory / copies[-1].name
        self.assertEqual(list(directory.glob("resaved-state-*")), [evaluated])
        self.assertEqual(
            {path.name: path.read_bytes() for path in evaluated.iterdir()},
            {"state_manifest.toml": b"version = 1", "symbolica_state.bin": b"archive"},
        )
        target = calls[-1][2]
        self.assertEqual(target[target.index("-s") + 1], str(evaluated))

    def test_mount_table_paths_are_escaped_bytes(self):
        self.assertEqual(
            producer.mount_table_path(Path("/a b\tc\nd\\e\r\udcff")),
            rb"/a\040b\011c\012d\134e" + b"\r\xff",
        )
        shared = self.shared_memory("shm with\tspaces\\")
        self.assertIn(rb"shm\040with\011spaces\134 tmpfs", self.mount(shared))
        # Mounts of other programs must neither fail the check nor hide the tmpfs.
        producer.MOUNT_TABLE.write_bytes(
            b"\n \nshort\nshort /mnt\n"
            + b"ext4 /mnt/\xff\xfe ext4 rw 0 0\n"
            + b"ext4 /mnt/\r\x0b\x0c ext4 rw 0 0\n"
            + self.mount(shared)
            + b"ext4 /mnt/\xe9 ext4 rw 0 0\n\nshort"
        )
        self.assertTrue(producer.is_usable_tmpfs(shared, 50))
        _, calls, _ = self.state_io_run("escaped")
        (scratch,) = {copy.parent for copy in self.saved_copies(calls)}
        self.assertEqual(scratch.parent, shared)

    def test_tmpfs_room_scales_with_the_saves(self):
        shared = self.shared_memory()
        mib = 1024**2
        for saves, room, usable in (
            (50, {"free_bytes": 150 * mib}, True),
            (50, {"free_bytes": 150 * mib - 4096}, False),
            (1, {"free_bytes": 64 * mib}, True),
            (1, {"free_bytes": 64 * mib - 4096}, False),
            (50, {"free_inodes": 2048}, True),
            (50, {"free_inodes": 2047}, False),
            (100, {"free_inodes": 4000}, True),
            (100, {"free_inodes": 3999}, False),
            # Without an inode limit, tmpfs reports zero for every count.
            (50, {"free_inodes": 0, "inodes": 0}, True),
        ):
            with self.subTest(saves=saves, **room):
                producer.os.statvfs.return_value = self.room(**room)
                self.assertEqual(producer.is_usable_tmpfs(shared, saves), usable)

    def test_state_io_saves_to_the_trial_directory_without_a_usable_tmpfs(self):
        shared = self.shared_memory()
        mounts = producer.MOUNT_TABLE
        tmpfs = self.mount(shared)
        other = self.mount(shared, b"ext4")
        for name, table, statvfs, writable in (
            ("other-filesystem", other, self.room(), True),
            ("not-mounted", self.mount("/proc", b"proc"), self.room(), True),
            ("hidden-tmpfs", tmpfs + other, self.room(), True),
            ("no-mount-table", None, self.room(), True),
            # Root may write to any folder, so mode bits cannot model this case.
            ("not-writable", tmpfs, self.room(), False),
            ("little-space", tmpfs, self.room(free_bytes=16 * 1024**2), True),
            ("few-inodes", tmpfs, self.room(free_inodes=1000), True),
            ("no-statistics", tmpfs, OSError(errno.EACCES, "denied"), True),
        ):
            if table is None:
                mounts.unlink()
            else:
                mounts.write_bytes(table)
            with (
                self.subTest(name),
                patch.object(producer.os, "statvfs", side_effect=[statvfs]),
                patch.object(producer.os, "access", return_value=writable),
            ):
                self.assert_saved_on_disk(shared, name)

    def assert_saved_on_disk(self, shared, name, **options):
        directory, calls, _ = self.state_io_run(name, **options)
        copies = self.saved_copies(calls)
        self.assertEqual({copy.parent for copy in copies}, {directory})
        self.assertTrue(all(copy.is_dir() for copy in copies))
        self.assertEqual(calls[-1][1], copies[-1].name)
        self.assertEqual(list(shared.iterdir()), [])

    def test_state_io_saves_to_the_trial_directory_if_no_folder_can_be_created(self):
        shared = self.shared_memory()
        for code in (errno.EACCES, errno.EROFS, errno.ENOSPC):
            name = errno.errorcode[code]
            with self.subTest(name), self.failed_scratch(shared, code) as create:
                self.assert_saved_on_disk(shared, name)
                self.assertEqual(create.call_count, 1)

    def test_state_io_case_owns_one_tmpfs_folder_for_both_revisions(self):
        from gammabench.schema import validate_suite

        shared = self.shared_memory()
        roots = []

        def killed(suite, _output, **_options):
            definition = validate_suite(json.loads(suite.read_text()))
            self.assertRegex(
                definition["metrics"]["state_save_seconds"]["scope"], " on tmpfs$"
            )
            for task in definition["tasks"]:
                root = Path(task["argv"][task["argv"].index("--state-save-root") + 1])
                self.assertEqual(root.parent, shared)
                status = root.lstat()
                self.assertEqual(
                    task["argv"][-2:],
                    ["--state-save-root-id", f"{status.st_dev}:{status.st_ino}"],
                )
                roots.append(root)
                # The tmpfs may fill up or become read-only after the comparison
                # has started, so a trial must not need another folder.
                with patch.object(
                    tempfile, "mkdtemp", side_effect=AssertionError("new folder")
                ):
                    _, calls, _ = self.state_io_run(
                        f"owned-{task['variant']}", task=task, suite=suite
                    )
                self.assertEqual(
                    {copy.parent for copy in self.saved_copies(calls)}, {root}
                )
                self.assertEqual(list(root.iterdir()), [])
                # A killed adapter cannot remove its own saves.
                leftover = root / "resaved-state-0"
                leftover.mkdir()
                (leftover / "symbolica_state.bin").write_bytes(b"partial")
            raise TimeoutError("gate budget exhausted")

        with (
            patch("gammabench.gate.run", side_effect=killed),
            self.assertRaisesRegex(TimeoutError, "gate budget exhausted"),
        ):
            producer.run_case(
                self.state_io_args("killed"), self.suite, "sm-gl1-state-io"
            )
        self.assertEqual(len(roots), 2)
        self.assertEqual(len(set(roots)), 1)
        self.assertEqual(list(shared.iterdir()), [])

    def test_trial_empties_but_keeps_the_folder_of_the_comparison(self):
        shared = self.shared_memory()
        root = shared / f"{producer.STATE_SCRATCH_PREFIX}parent"
        outside = self.directory / "outside"
        outside.mkdir()
        (outside / "kept").touch()

        def fill():
            (root / "resaved-state-0").mkdir()
            (root / "resaved-state-0" / "symbolica_state.bin").write_bytes(b"partial")
            (root / ".state-write-guard").mkdir()
            (root / "file").touch()
            (root / "link").symlink_to(outside, target_is_directory=True)

        root.mkdir()
        fill()
        with patch.object(
            tempfile, "mkdtemp", side_effect=AssertionError("new folder")
        ):
            for failure in (None, ValueError("trial failed")):
                with (
                    self.subTest(failure=failure),
                    self.assertRaisesRegex(ValueError, "trial failed")
                    if failure
                    else contextlib.nullcontext(),
                    producer.trial_save_root(self.directory, root, 50) as trial,
                ):
                    self.assertEqual(trial, root)
                    self.assertEqual(list(root.iterdir()), [])
                    fill()
                    if failure:
                        raise failure
                self.assertEqual(list(root.iterdir()), [])
                fill()
        self.assertTrue((outside / "kept").is_file())
        # Never empty a folder of the user, such as a mistyped argument.
        with (
            self.assertRaisesRegex(ValueError, "did not create"),
            producer.trial_save_root(self.directory, outside, 50),
        ):
            pass
        self.assertTrue((outside / "kept").is_file())

    def scratch_and_outside(self):
        """Create a folder for the saves and an unrelated one with a file."""
        root = self.shared_memory() / f"{producer.STATE_SCRATCH_PREFIX}parent"
        root.mkdir()
        outside = self.directory / "outside"
        outside.mkdir()
        (outside / "kept").touch()
        return root, outside

    def test_trial_never_empties_a_link_or_a_replaced_folder(self):
        root, outside = self.scratch_and_outside()
        moved = root.with_name("moved")

        def link():
            root.symlink_to(outside, target_is_directory=True)

        def other_folder():
            root.mkdir()
            (root / "kept").touch()

        def trial(replace, failure=None):
            with producer.emptied_save_root(root):
                root.rename(moved)
                replace()
                if failure:
                    raise failure

        for replace in (link, other_folder):
            for failure, message in (
                (None, "did not create"),
                # The rejection must not replace the error of the trial itself.
                (RuntimeError("trial failed"), "trial failed"),
            ):
                errors = io.StringIO()
                with (
                    self.subTest(replace=replace.__name__, failure=failure),
                    contextlib.redirect_stderr(errors),
                ):
                    with self.assertRaisesRegex(
                        type(failure) if failure else ValueError, message
                    ):
                        trial(replace, failure)
                    self.assertEqual(
                        "did not create" in errors.getvalue(), bool(failure)
                    )
                    self.assertTrue((root / "kept").is_file())
                if root.is_symlink():
                    root.unlink()
                else:
                    shutil.rmtree(root)
                moved.rename(root)

        root.rmdir()
        link()
        with (
            patch.object(os, "scandir", side_effect=AssertionError("listed")),
            self.assertRaisesRegex(ValueError, "did not create"),
            producer.emptied_save_root(root),
        ):
            self.fail("lent a link")
        self.assertTrue((outside / "kept").is_file())

    def test_trial_never_empties_a_folder_of_another_owner_or_identity(self):
        root, _ = self.scratch_and_outside()
        (root / "kept").touch()
        device, inode = self.identity(root)
        other_user = patch.object(producer.os, "geteuid", return_value=os.geteuid() + 1)
        for name, context, identity in (
            ("owner", other_user, None),
            ("owner-with-identity", other_user, (device, inode)),
            ("inode", contextlib.nullcontext(), (device, inode + 1)),
            ("device", contextlib.nullcontext(), (device + 1, inode)),
        ):
            with (
                self.subTest(name),
                context,
                self.assertRaisesRegex(ValueError, "did not create"),
                producer.emptied_save_root(root, identity),
            ):
                self.fail("lent a foreign folder")
            self.assertTrue((root / "kept").is_file())
        # Root can open any folder, so mode bits cannot model an unreadable one.
        for code, error in (
            (errno.EACCES, ValueError),
            (errno.ENOENT, FileNotFoundError),
            (errno.EMFILE, OSError),
        ):
            failure = OSError(code, os.strerror(code), str(root))
            with (
                self.subTest(errno.errorcode[code]),
                patch.object(os, "open", side_effect=failure),
                self.assertRaises(error) as raised,
                producer.emptied_save_root(root),
            ):
                self.fail("lent an unverified folder")
            self.assertEqual(
                isinstance(raised.exception, ValueError), code == errno.EACCES
            )
        self.assertTrue((root / "kept").is_file())
        with producer.emptied_save_root(root, (device, inode)):
            self.assertEqual(list(root.iterdir()), [])

    def test_comparison_never_removes_a_replaced_folder(self):
        shared = self.shared_memory()
        errors = io.StringIO()
        with (
            contextlib.redirect_stderr(errors),
            producer.state_save_root(self.directory, 50) as (root, identity),
        ):
            self.assertEqual(identity, self.identity(root))
            root.rename(shared / "moved")
            root.mkdir()
            (root / "kept").touch()
        self.assertIn(f"Warning: could not clean up {root}", errors.getvalue())
        self.assertTrue((root / "kept").is_file())

    def replace_after_first_removal(self, root, replace):
        """Move `root` away as soon as the runner has removed its first child."""
        remove = os.rmdir
        replaced = []

        def rmdir(path, *, dir_fd=None):
            remove(path, dir_fd=dir_fd)
            if not replaced:
                replaced.append(path)
                root.rename(root.with_name("moved"))
                replace()

        return patch.object(os, "rmdir", side_effect=rmdir)

    def test_cleanup_stays_in_the_validated_folder_if_its_path_is_replaced(self):
        root, outside = self.scratch_and_outside()
        moved = root.with_name("moved")
        names = ["resaved-state-0", "resaved-state-1", "resaved-state-2"]

        def fill(folder):
            for name in names:
                (folder / name).mkdir()
                (folder / name / "symbolica_state.bin").write_bytes(b"archive")

        def other_folder():
            root.mkdir()
            fill(root)

        def link():
            root.symlink_to(outside, target_is_directory=True)

        def entry():
            fill(root)
            with producer.emptied_save_root(root):
                self.assertEqual(list(moved.iterdir()), [])

        def leave():
            with producer.emptied_save_root(root):
                fill(root)

        def comparison():
            with (
                patch.object(tempfile, "mkdtemp", return_value=str(root)),
                producer.state_save_root(self.directory, 50),
            ):
                fill(root)

        fill(outside)
        for cleanup, rejected, warned in (
            # The trial saves into a replacement, so its own exit must reject it.
            (entry, True, False),
            # The replacement came after the saves were checked and copied.
            (leave, False, False),
            # The moved folder stays behind, and so does the replacement.
            (comparison, False, True),
        ):
            for replace in (other_folder, link):
                errors = io.StringIO()
                swap = self.replace_after_first_removal(root, replace)
                with (
                    self.subTest(cleanup=cleanup.__name__, replace=replace.__name__),
                    contextlib.redirect_stderr(errors),
                ):
                    swap.start()
                    try:
                        with (
                            self.assertRaisesRegex(ValueError, "did not create")
                            if rejected
                            else contextlib.nullcontext()
                        ):
                            cleanup()
                    finally:
                        swap.stop()
                    self.assertEqual(list(moved.iterdir()), [])
                    self.assertEqual("did not create" in errors.getvalue(), warned)
                    self.assertEqual(
                        sorted(
                            str(path.relative_to(root))
                            for path in root.glob("resaved-state-*/*")
                        ),
                        [f"{name}/symbolica_state.bin" for name in names],
                    )
                    self.assertTrue((outside / "kept").is_file())
                if root.is_symlink():
                    root.unlink()
                else:
                    shutil.rmtree(root)
                moved.rename(root)

    def test_comparison_never_removes_an_empty_replacement(self):
        shared = self.shared_memory()
        errors = io.StringIO()
        with (
            contextlib.redirect_stderr(errors),
            producer.state_save_root(self.directory, 50) as (root, _),
        ):
            (root / "resaved-state-0").mkdir()
            swap = self.replace_after_first_removal(root, root.mkdir)
            swap.start()
            self.addCleanup(swap.stop)
        self.assertIn("did not create", errors.getvalue())
        self.assertEqual({path.name for path in shared.iterdir()}, {root.name, "moved"})
        self.assertEqual(list((shared / "moved").iterdir()), [])

    def test_comparison_cleanup_continues_after_a_failed_child(self):
        shared = self.shared_memory()
        errors = io.StringIO()
        with (
            contextlib.redirect_stderr(errors),
            producer.state_save_root(self.directory, 50) as (root, _),
        ):
            for index in range(3):
                (root / f"resaved-state-{index}").mkdir()
            stuck = root / "resaved-state-1"
            failure = self.failed_removal(stuck)
            failure.start()
            self.addCleanup(failure.stop)
        self.assertEqual(list(shared.glob("*/*")), [stuck])
        self.assertIn(f"Warning: could not clean up {stuck}", errors.getvalue())

    def test_cleanup_never_follows_a_child_that_becomes_a_link(self):
        root, outside = self.scratch_and_outside()
        child = root / "resaved-state-0"
        child.mkdir()
        open_folder = os.open

        def replace_child(path, flags, mode=0o777, *, dir_fd=None):
            if path == child.name:
                child.rmdir()
                child.symlink_to(outside, target_is_directory=True)
            return open_folder(path, flags, mode, dir_fd=dir_fd)

        with (
            patch.object(os, "open", side_effect=replace_child),
            producer.emptied_save_root(root),
        ):
            self.assertEqual(list(root.iterdir()), [])
        self.assertTrue((outside / "kept").is_file())

    def test_state_io_case_keeps_the_identity_of_the_folder_it_created(self):
        shared = self.shared_memory()
        create = producer.state_save_root
        created = []

        @contextlib.contextmanager
        def replaced(*arguments):
            with create(*arguments) as value:
                (root,) = shared.iterdir()
                created.append(self.identity(root))
                root.rename(shared / "moved")
                root.mkdir()
                (root / "kept").touch()
                yield value

        def gate(suite, _output, **_options):
            (root,) = shared.glob(f"{producer.STATE_SCRATCH_PREFIX}*")
            (original,) = created
            self.assertNotEqual(original, self.identity(root))
            tasks = json.loads(suite.read_text())["tasks"]
            self.assertEqual(len(tasks), 2)
            for task in tasks:
                self.assertEqual(
                    task["argv"][-4:],
                    [
                        "--state-save-root",
                        str(root),
                        "--state-save-root-id",
                        "{}:{}".format(*original),
                    ],
                )
                with self.assertRaisesRegex(ValueError, "did not create"):
                    self.state_io_run(
                        f"replaced-{task['variant']}", task=task, suite=suite
                    )
                self.assertTrue((root / "kept").is_file())
            return 0

        errors = io.StringIO()
        with (
            patch.object(producer, "state_save_root", side_effect=replaced),
            patch("gammabench.gate.run", side_effect=gate) as run,
            contextlib.redirect_stderr(errors),
        ):
            producer.run_case(
                self.state_io_args("replaced"), self.suite, "sm-gl1-state-io"
            )
        self.assertEqual(run.call_count, 1)
        self.assertIn("did not create", errors.getvalue())

    def test_trial_removes_a_leftover_link_to_an_inaccessible_folder(self):
        root, outside = self.scratch_and_outside()
        link = root / "link"
        outside.chmod(0)
        self.addCleanup(outside.chmod, 0o700)
        link.symlink_to(outside / "kept")
        with producer.emptied_save_root(root):
            self.assertEqual(list(root.iterdir()), [])
        outside.chmod(0o700)
        self.assertTrue((outside / "kept").is_file())

    def test_state_io_adapter_requires_the_identity_of_the_folder(self):
        root, _ = self.scratch_and_outside()
        (root / "kept").touch()
        device, inode = self.identity(root)
        with patch("gammabench.gate.run", return_value=0) as gate:
            producer.run_case(
                self.state_io_args("identity"), self.suite, "sm-gl1-state-io"
            )
        suite = gate.call_args.args[0]
        task = json.loads(suite.read_text())["tasks"][0]
        arguments = task["argv"][: task["argv"].index("--state-save-root")]
        for index, (identity, message) in enumerate(
            (
                ([], "Missing or malformed identity"),
                (["--state-save-root-id", ""], "Missing or malformed identity"),
                (["--state-save-root-id", f"{inode}"], "Missing or malformed identity"),
                (["--state-save-root-id", f"{device}:{inode + 1}"], "did not create"),
            )
        ):
            task["argv"] = [*arguments, "--state-save-root", str(root), *identity]
            with (
                self.subTest(identity=identity),
                self.assertRaisesRegex(ValueError, message),
            ):
                self.state_io_run(f"identity-{index}", task=task, suite=suite)
            self.assertTrue((root / "kept").is_file())

    def test_failed_trial_cleanup_warns_and_keeps_the_trial(self):
        shared = self.shared_memory()
        root = shared / f"{producer.STATE_SCRATCH_PREFIX}parent"
        root.mkdir()
        stuck = root / "resaved-state-0"

        def trial(failure=None):
            with producer.trial_save_root(self.directory, root, 50):
                for index in range(3):
                    (root / f"resaved-state-{index}").mkdir()
                if failure:
                    raise failure

        errors = io.StringIO()
        with self.failed_removal(stuck), contextlib.redirect_stderr(errors):
            trial()
            self.assertEqual(list(root.iterdir()), [stuck])
            # A trial must not start with paths that it cannot save to.
            with self.assertRaises(OSError) as raised:
                trial()
            self.assertEqual(raised.exception.errno, errno.EROFS)
        self.assertEqual(errors.getvalue().count("Warning: could not clean up"), 1)
        self.assertIn(str(stuck), errors.getvalue())
        # The cleanup must not replace the error of the trial itself.
        shutil.rmtree(stuck)
        with (
            self.failed_removal(stuck),
            contextlib.redirect_stderr(io.StringIO()),
            self.assertRaisesRegex(ValueError, "trial failed"),
        ):
            trial(ValueError("trial failed"))

        unreadable = patch.object(
            os,
            "scandir",
            side_effect=[contextlib.nullcontext(()), OSError(errno.EIO, "unreadable")],
        )
        shutil.rmtree(stuck)
        errors = io.StringIO()
        with (
            contextlib.redirect_stderr(errors),
            unreadable,
            producer.trial_save_root(self.directory, root, 50),
        ):
            pass
        self.assertIn("unreadable", errors.getvalue())

    def state_io_main(self, name, binary):
        """Run the state I/O case through the command line of the runner."""
        ci = self.directory / f"{name}-ci.json"
        producer.write_json(
            ci,
            {
                "repository": "alphal00p/gammaloop",
                "repository_url": "https://github.com/alphal00p/gammaloop",
                "baseline": "a" * 40,
                "candidate": "b" * 40,
                "framework_revision": "c" * 40,
                "run_id": 1,
                "run_attempt": 1,
                "event": "push",
            },
        )
        public = self.directory / f"{name}-public"
        arguments = ["run_performance.py", "--case", "sm-gl1-state-io"]
        for option, value in {
            "input-root": self.repository,
            "baseline-binary": binary,
            "candidate-binary": binary,
            "baseline-commit": "a" * 40,
            "candidate-commit": "b" * 40,
            "work-dir": self.directory / f"{name}-private",
            "output-dir": public,
            "ci-metadata": ci,
        }.items():
            arguments += [f"--{option}", str(value)]
        errors = io.StringIO()
        with (
            patch.object(sys, "argv", arguments),
            contextlib.redirect_stderr(errors),
        ):
            return producer.main(), public, errors.getvalue()

    @contextlib.contextmanager
    def stuck_scratch(self, scratch):
        """Create the comparison's folder as `scratch` and keep it unremovable."""
        create = tempfile.mkdtemp

        def mkdtemp(suffix=None, prefix=None, dir=None):
            if dir is None or Path(dir) != scratch.parent:
                return create(suffix, prefix, dir)
            scratch.mkdir()
            return str(scratch)

        with (
            patch.object(tempfile, "mkdtemp", side_effect=mkdtemp),
            self.failed_removal(scratch),
        ):
            yield

    def test_failed_cleanup_after_the_gate_keeps_its_evidence(self):
        scratch = self.shared_memory() / f"{producer.STATE_SCRATCH_PREFIX}stuck"

        def gate(_suite, output, **_options):
            output.mkdir()
            (output / "gate.json").write_text("{}")
            return 0

        with (
            self.stuck_scratch(scratch),
            patch("gammabench.gate.run", side_effect=gate),
        ):
            status, public, errors = self.state_io_main("stuck", sys.executable)
        self.assertEqual(status, 0)
        self.assertIn(f"Warning: could not clean up {scratch}", errors)
        self.assertIn(os.strerror(errno.EROFS), errors)
        self.assertEqual(json.loads((public / "run.json").read_text())["status"], 0)
        self.assertEqual(
            [path.name for path in (public / "sm-gl1-state-io").iterdir()],
            ["gate.json"],
        )

    @unittest.skipUnless(shutil.which("hyperfine"), "requires pinned Hyperfine")
    def test_sealed_state_io_delivery_survives_a_failed_cleanup(self):
        from gammabench.ci import validate_bundle

        self.use_real_hyperfine()
        self.tolerate_host_noise()
        shared = self.shared_memory()
        scratch = shared / f"{producer.STATE_SCRATCH_PREFIX}stuck"
        for name, cleanup, left in (
            ("sealed", contextlib.nullcontext(), []),
            ("sealed-stuck", self.stuck_scratch(scratch), [scratch]),
        ):
            with self.subTest(name):
                with cleanup:
                    status, public, errors = self.state_io_main(
                        name, self.synthetic_cli()
                    )
                self.assertEqual(status, 0, errors)
                self.assertEqual("could not clean up" in errors, bool(left))
                self.assertEqual(list(shared.iterdir()), left)
                self.assertEqual(list(public.rglob("failure.json")), [])
                _, ((case, snapshots, outcome),), _ = validate_bundle(public)
                self.assertEqual((case, outcome), ("sm-gl1-state-io", 0))
                definition = json.loads((snapshots[0] / "suite.json").read_text())
                self.assertRegex(
                    definition["metrics"]["state_save_seconds"]["scope"], " on tmpfs$"
                )

    def test_state_io_case_locks_both_revisions_to_disk(self):
        shared = self.shared_memory()
        low = patch.object(
            producer.os, "statvfs", return_value=self.room(free_bytes=16 * 1024**2)
        )
        for name, unusable in (
            ("little-space", low),
            ("no-folder", self.failed_scratch(shared, errno.EROFS)),
        ):
            with (
                self.subTest(name),
                patch("gammabench.gate.run", return_value=0) as gate,
            ):
                with unusable:
                    producer.run_case(
                        self.state_io_args(name), self.suite, "sm-gl1-state-io"
                    )
                suite = gate.call_args.args[0]
                definition = json.loads(suite.read_text())
                self.assertRegex(
                    definition["metrics"]["state_save_seconds"]["scope"],
                    " next to the generated state$",
                )
                # The tmpfs is usable again, but the comparison has started.
                self.assertTrue(producer.is_usable_tmpfs(shared, 50))
                for task in definition["tasks"]:
                    self.assertEqual(
                        task["argv"][-2:], ["--state-save-root", "{workdir}/trial"]
                    )
                    self.assert_saved_on_disk(
                        shared, f"{name}-{task['variant']}", task=task, suite=suite
                    )
                task["argv"] = task["argv"][:-2]
                with self.assertRaisesRegex(ValueError, "Missing the storage"):
                    self.state_io_run(f"{name}-missing", task=task, suite=suite)

    def test_state_io_rejects_failed_mismatched_or_blank_state_processes(self):
        shared = self.shared_memory()

        def failed(process):
            def change(actual, export, _state):
                if actual == process:
                    export["measurements"][0]["exit_code"] = 1

            return change

        def mismatched(process):
            def change(actual, export, _state):
                if actual == process:
                    export["command"] += " --other"

            return change

        def unpublished(actual, _export, state):
            if actual == "generation":
                (state / "state_manifest.toml").unlink()

        def empty_archive(actual, _export, state):
            if actual == "generation":
                (state / "symbolica_state.bin").write_bytes(b"")

        def missing_copy(actual, _export, _state):
            if actual == "state_save":
                (copy,) = shared.glob("*/resaved-state-7")
                shutil.rmtree(copy)

        for index, (change, message) in enumerate(
            (
                (failed("state_save"), "Timed CLI failed"),
                (failed("state_load"), "Timed CLI failed"),
                (mismatched("state_save"), "does not match the scheduled target"),
                (mismatched("state_load"), "does not match the scheduled target"),
                (unpublished, "completely saved state"),
                (empty_archive, "empty Symbolica archive"),
                (missing_copy, "completely saved state"),
            )
        ):
            with (
                self.subTest(index=index),
                self.assertRaisesRegex(ValueError, message),
            ):
                self.state_io_run(f"bad-{index}", change)
            self.assertEqual(list(shared.iterdir()), [], "leaked a staged save")

    def test_only_the_state_io_case_times_state_processes(self):
        for name, (workload, _) in producer.Fixture.cases(self.suite).items():
            fixture = producer.Fixture.from_suite(self.suite, name, self.repository)
            self.assertEqual(fixture.state_processes, workload["family"] == "state-io")
        fixture = producer.Fixture.from_suite(
            self.suite, "sm-gl1-state-io", self.repository
        )
        for change in (
            {"state_saves_per_process": 0},
            {"state_saves_per_process": True},
            {"state_saves_per_process": None},
            {
                "required_metrics": [
                    metric
                    for metric in fixture.config["required_metrics"]
                    if metric != "state_load_seconds"
                ]
            },
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                producer.Fixture(
                    fixture.card,
                    fixture.corpus,
                    fixture.config | change,
                    self.repository,
                )
        with self.assertRaises(ValueError):
            producer.Fixture(
                self.fixture.card,
                self.fixture.corpus,
                self.fixture.config | {"state_saves_per_process": 50},
                self.repository,
            )

    def test_nnlo_probe_keeps_threshold_and_uv_counterterms(self):
        name = "gl297-nnlo-thresholds"
        fixture = producer.Fixture.from_suite(self.suite, name, self.repository)
        self.assertEqual(fixture.timeout, 360)
        self.assertEqual(fixture.corpus["continuous_dimension"], 12)
        self.assertEqual(fixture.corpus["discrete_dim"], [0, 0])
        self.assertEqual(len(fixture.corpus["points"]), 2)
        self.assertEqual(
            fixture.config["correctness_tolerance"],
            {"absolute": 0.0, "relative": 1e-9},
        )
        self.assertEqual(
            set(fixture.metrics),
            {
                "generation_seconds",
                "generation_peak_ram_bytes",
                "evaluator_build_seconds.SingleParametric",
                "warm_runtime_seconds_per_sample.SingleParametric",
            },
        )
        card = producer.tomllib.loads(fixture.card)
        commands = [shlex.split(command) for command in card["commands"]]
        # Each revision loads its own embedded model. Threshold existence is
        # decided at generation, so the masses must be set before it.
        self.assertEqual(commands[0], ["import", "model", "sm-default"])
        self.assertEqual(commands[1][:2], ["set", "model"])
        self.assertNotIn("generate", [command[0] for command in commands[:2]])
        generation = card["cli_settings"]["global"]["generation"]
        uv = {"subtract_uv": True, "generate_integrated": True, "softct": False}
        self.assertEqual({key: generation["uv"][key] for key in uv}, uv)
        thresholds = generation["threshold_subtraction"]
        self.assertIs(thresholds["enable_thresholds"], True)
        self.assertIs(thresholds["check_esurface_at_generation"], True)
        runtime = card["default_runtime_settings"]
        self.assertIs(runtime["subtraction"]["disable_threshold_subtraction"], False)
        self.assertEqual(runtime["sampling"]["orientations"], "summed")
        # The baseline of the pull request adding this case lacks this setting.
        self.assertNotIn("numerator_family_split", generation["evaluator"])
        graph_input = "benchmarks/performance/epem-tth-gl297.dot"
        self.assertEqual(fixture.corpus["inputs"], [graph_input])
        self.assertTrue(
            any(
                command[:3] == ["import", "graphs", graph_input] for command in commands
            )
        )
        graph_path = self.repository / graph_input
        self.assertIn("threshold_counterterms", graph_path.read_text())
        read_bytes = Path.read_bytes

        def changed_graph(path):
            contents = read_bytes(path)
            return contents + b"\n" if path == graph_path else contents

        with patch.object(Path, "read_bytes", changed_graph):
            changed = producer.Fixture.from_suite(self.suite, name, self.repository)
        self.assertNotEqual(
            fixture.hashes["fixture_sha256"], changed.hashes["fixture_sha256"]
        )

    def test_nnlo_probe_extends_only_its_budget(self):
        from gammabench.gate import validate_policy

        args = SimpleNamespace(
            baseline_commit="a" * 40,
            candidate_commit="b" * 40,
            baseline_binary=Path(sys.executable),
            candidate_binary=Path(sys.executable),
            input_root=self.repository,
            work_dir=self.directory / "private",
            output_dir=self.directory / "public",
        )
        with patch("gammabench.gate.run", return_value=0) as gate:
            self.assertEqual(
                producer.run_case(args, self.suite, "gl297-nnlo-thresholds"), 0
            )
        definition = json.loads(gate.call_args.args[0].read_text())
        policy = json.loads(gate.call_args.kwargs["policy_path"].read_text())
        # gammabench rejects budgets above 240 seconds outside this class.
        self.assertEqual(validate_policy(policy, definition), policy)
        self.assertEqual(
            (policy["budget_class"], policy["budget_seconds"]), ("slow", 360)
        )
        self.assertNotIn("confirm_on_correctness_failure", policy)
        nnlo = producer.Fixture.from_suite(
            self.suite, "gl297-nnlo-thresholds", self.repository
        )
        for fixture, seconds in ((self.fixture, 241), (nnlo, 361)):
            with (
                self.subTest(family=fixture.config["family"]),
                self.assertRaisesRegex(ValueError, "family's budget"),
            ):
                producer.Fixture(
                    fixture.card,
                    fixture.corpus,
                    fixture.config | {"fixture_timeout_seconds": seconds},
                    self.repository,
                )

    def use_real_hyperfine(self):
        self.hyperfine_read.stop()
        self.hyperfine_peak_ram.stop()
        self.hyperfine_resolve.stop()

    def tolerate_host_noise(self):
        """Widen the limits where only the delivery matters, not the timings."""
        tolerant = {
            metric: (relative, absolute * 1000)
            for metric, (relative, absolute) in producer.THRESHOLDS.items()
        }
        thresholds = patch.dict(producer.THRESHOLDS, tolerant)
        thresholds.start()
        self.addCleanup(thresholds.stop)

    def synthetic_cli(self):
        """Write a CLI that saves, loads and benchmarks states without physics."""
        binary = self.directory / "synthetic-cli"
        binary.write_text(
            "#!"
            + sys.executable
            + "\n"
            + r"""
import json, shlex, sys, tomllib
from fractions import Fraction
from pathlib import Path
args = sys.argv[1:]
fixture = json.loads((Path.cwd().parent / 'fixture.json').read_text())
state = Path(args[args.index('-s') + 1])
print('PRIVATE-SYNTHETIC-CLI-OUTPUT')
# Linux counts resident pages per CPU in batches of two pages per CPU of the host.
# On a large host the peak of a bare interpreter can therefore read as zero.
resident = bytearray(b'x') * (32 * 1024**2)
def save(target):
    target.mkdir()
    (target / 'state_manifest.toml').write_text('version = 1')
    (target / 'symbolica_state.bin').write_bytes(b'synthetic')
if fixture['config']['family'] == 'grouping':
    if '--clean-state' in args:
        state.mkdir()
    else:
        commands = tomllib.loads(Path(args[-1]).read_text())['commands']
        root = Path(shlex.split(commands[0])[-1]) / 'processes'
        for integrand in fixture['corpus']['integrands']:
            graphs = root / integrand
            graphs.mkdir(parents=True)
            (graphs / 'GL0.dot').write_text(
                'digraph GL0 {\n    is_group_master = "true";\n    overall_factor = "AutG(1)";\n    overall_factor_evaluated = "-1/2";\n}\n')
elif '--clean-state' in args:
    save(state)
    graph_names = fixture['corpus'].get('graph_names') or [fixture['corpus']['graph_name']]
    if len(graph_names) > 1:
        combined = state.parent / 'corpus-graphs.dot'
        assert combined.is_file(), 'missing combined multi-graph dot file'
        text = combined.read_text()
        for name in graph_names:
            assert f'digraph {name}' in text, f'missing {name} in combined dot'
    stats = {'evaluator_count': 1, **{name: {'secs': 0, 'nanos': 1} for name in
             ('total_time', 'evaluator_spenso_time', 'evaluator_symbolica_time', 'evaluator_compile_time')}}
    (state / 'generation_summary.json').write_text(json.dumps({'peak_ram_bytes': 128 * 1024**2,
        'reports': [{'graph_name': name, 'stats': stats} for name in graph_names]}))
    if 'evaluator_build_seconds' in fixture['config']['required_metrics']:
        logs = state / 'logs'
        logs.mkdir()
        events = [{'stage': 'evaluator_stack_new_start', 'orientation_count': 3,
                   'iterative_orientation_optimization': True, 'summed': True, 'summed_function_map': True}]
        events += [{'stage': 'evaluator_stack_new_' + method + '_done', 'orientation_count': 3, 'elapsed_ms': 1}
                   for method in ('iterative', 'single_parametric', 'summed', 'summed_function_map')]
        events += [{'stage': 'evaluator_stack_new_done', 'orientation_count': 3}]
        (logs / 'gammalog-test.jsonl').write_text(''.join(json.dumps(event) + '\n' for event in events))
else:
    assert (state / 'state_manifest.toml').is_file(), 'loading an unpublished state'
    card = tomllib.loads(Path(args[-1]).read_text())
    index = 0
    for command in card['commands']:
        tokens = shlex.split(command)
        if tokens[:2] == ['save', 'state']: save(Path(tokens[tokens.index('-p') + 1]))
        if tokens[0] != 'bench': continue
        corpus, config = fixture['corpus'], fixture['config']
        value = {'process_id': corpus['process_id'], 'integrand_name': corpus['integrand'],
                 'point': corpus['points'][index % len(corpus['points'])], 'discrete_dim': corpus['discrete_dim'],
                 'target_seconds': config['bench_duration_seconds'], 'warmup_samples': 10, 'warmup_seconds': 0.001,
                 'minimal_integrand': False, 'momentum_space': False, 'n_batches': config['bench_batches'],
                 'total_samples': 100, 'displayed_result': {'re': 1.0, 'im': 0.5},
                 'batches': [{'total': 0.001}] * config['bench_batches'],
                 'summary': [{'category': 'Total', 'mean_seconds_per_sample': 0.001}]}
        Path(tokens[tokens.index('--json-output') + 1]).write_text(json.dumps(value))
        index += 1
"""
        )
        binary.chmod(0o755)
        return binary

    @unittest.skipUnless(shutil.which("hyperfine"), "requires pinned Hyperfine")
    def test_all_revision_cases_run_through_real_hyperfine_and_seal(self):
        from gammabench.snapshot import load, verify

        self.use_real_hyperfine()
        self.tolerate_host_noise()
        binary = self.synthetic_cli()
        baseline_producer, _ = self.synthetic_idenso_producer("baseline", "a" * 40)
        candidate_producer, _ = self.synthetic_idenso_producer("candidate", "b" * 40)
        arguments = [
            "run_performance.py",
            "--input-root",
            str(self.repository),
            "--baseline-binary",
            str(binary),
            "--candidate-binary",
            str(binary),
            "--baseline-idenso-producer",
            str(baseline_producer),
            "--candidate-idenso-producer",
            str(candidate_producer),
            "--baseline-commit",
            "a" * 40,
            "--candidate-commit",
            "b" * 40,
            "--work-dir",
            str(self.directory / "private"),
            "--output-dir",
            str(self.directory / "public"),
        ]
        main_cases = {
            name: value
            for name, value in producer.Fixture.cases(self.suite).items()
            if value[0]["family"] != "precise" and not value[0].get("comparison")
        }
        self.assertEqual(len(main_cases), 25)
        with (
            patch.object(sys, "argv", arguments),
            patch.object(producer.Fixture, "cases", return_value=main_cases),
        ):
            self.assertEqual(producer.main(), 0)
        for case in main_cases:
            snapshot = self.directory / "public" / case / "discovery"
            verify(snapshot)
            records = load(snapshot)["records"]
            self.assertEqual(len(records), 10)
            generations = list((snapshot / "records").glob("*-generation.json"))
            if main_cases[case][0]["family"] == "idenso":
                self.assertEqual(generations, [])
                continue
            self.assertEqual(len(generations), 10)
            processes = {
                metric: process
                for metric, process in producer.STATE_PROCESSES.items()
                if case == "sm-gl1-state-io"
            }
            for record in records:
                self.assertEqual(
                    record["raw"].keys(), {"record", "generation", *processes.values()}
                )
                for metric, process in processes.items():
                    export = json.loads((snapshot / record["raw"][process]).read_text())
                    measured = export["results"][0]["measurements"][0]
                    self.assertEqual(measured["exit_code"], 0)
                    self.assertAlmostEqual(
                        record["metrics"][metric],
                        measured["time_wall_clock"]["value"],
                        places=8,
                    )
                hyperfine_peak = producer.read_hyperfine_peak_ram_bytes(
                    snapshot / record["raw"]["generation"]
                )
                self.assertEqual(
                    record["result"]["metadata"]["generation_peak_ram_bytes"],
                    hyperfine_peak,
                )
                if "generation_peak_ram_bytes" in record["metrics"]:
                    self.assertEqual(
                        record["metrics"]["generation_peak_ram_bytes"],
                        hyperfine_peak,
                    )
            self.assertNotIn(
                "PRIVATE-SYNTHETIC-CLI-OUTPUT",
                "".join(p.read_text() for p in snapshot.rglob("*.json")),
            )

    def test_suite_finishes_all_cases_and_propagates_any_failure(self):
        names = [
            name
            for name, (workload, _) in producer.Fixture.cases(self.suite).items()
            if workload["family"] != "precise"
        ]
        self.assertEqual(len(names), 26)
        for failing_index in (0, len(names) // 2, len(names) - 1):
            for failure in (1, 2):
                with self.subTest(case=failing_index, failure=failure):
                    results = [0] * len(names)
                    results[failing_index] = failure
                    directory = self.directory / f"{failing_index}-{failure}"
                    arguments = [
                        "run_performance.py",
                        "--input-root",
                        str(self.repository),
                        "--baseline-binary",
                        sys.executable,
                        "--candidate-binary",
                        sys.executable,
                        "--baseline-commit",
                        "a" * 40,
                        "--candidate-commit",
                        "b" * 40,
                        "--work-dir",
                        str(directory / "private"),
                        "--output-dir",
                        str(directory / "public"),
                    ]
                    with (
                        patch.object(sys, "argv", arguments),
                        patch.object(producer, "run_case", side_effect=results) as run,
                    ):
                        self.assertEqual(producer.main(), failure)
                    self.assertEqual(
                        [call.args[2] for call in run.call_args_list], names
                    )
                    for call in run.call_args_list:
                        args, _, name = call.args
                        self.assertEqual(args.work_dir, directory / "private" / name)
                        self.assertEqual(args.output_dir, directory / "public" / name)

    def test_ltd_cff_fixture_changes_only_representation_and_keeps_scalar_budget(self):
        name = "gl04-q1-squared-ltd-vs-cff-4d"
        fixtures = [
            producer.Fixture.from_suite(self.suite, name, self.repository, rep)
            for rep in ("cff", "ltd")
        ]
        cards = [producer.tomllib.loads(fixture.card) for fixture in fixtures]
        for fixture, card, rep in zip(fixtures, cards, ("cff", "ltd")):
            self.assertEqual(fixture.timeout, 240)
            self.assertEqual(
                fixture.config["correctness_tolerance"],
                {"absolute": 0.0, "relative": 1e-9},
            )
            self.assertEqual(len(fixture.corpus["points"]), 4)
            generation = card["cli_settings"]["global"]["generation"]
            self.assertEqual(generation.pop("three_dimensional_representations"), [rep])
            levels = card["default_runtime_settings"]["stability"]["levels"]
            self.assertEqual(len(levels), 1)
            self.assertEqual(levels[0]["precision"], "Double")
            self.assertEqual(levels[0].pop("three_dimensional_representation"), rep)
            self.assertFalse(
                card["default_runtime_settings"]["general"]["enable_cache"]
            )
            for setting in (
                "subtract_uv=true",
                "generate_integrated=true",
                "local_uv_cts_from_expanded_4d_integrands=true",
                "enable_thresholds=true",
                "summed_function_map=false",
            ):
                self.assertIn(setting, card["commands"][2])
        self.assertEqual(cards[0], cards[1])
        self.assertNotEqual(
            fixtures[0].hashes["fixture_sha256"], fixtures[1].hashes["fixture_sha256"]
        )
        for key in ("shared_fixture_sha256", "corpus_sha256", "config_sha256"):
            self.assertEqual(fixtures[0].hashes[key], fixtures[1].hashes[key])
        old = producer.Fixture.from_suite(
            self.suite, "gl04-q1-squared-projected-4d", self.repository
        )
        self.assertEqual(old.corpus, fixtures[0].corpus)
        self.assertIsNone(old.representation)
        self.assertNotIn("comparison", old.config)
        with self.assertRaises(ValueError):
            producer.Fixture.from_suite(self.suite, "gl15", self.repository, "ltd")

    def test_ltd_preparation_pins_one_candidate_and_keeps_the_scoped_policy(self):
        args = Namespace(
            baseline_commit="a" * 40,
            candidate_commit="b" * 40,
            baseline_binary=Path("never-run-old-main-for-ltd"),
            candidate_binary=Path(sys.executable),
            input_root=self.repository,
            work_dir=self.directory / "private",
            output_dir=self.directory / "public",
        )
        with patch("gammabench.gate.run", return_value=0) as run:
            self.assertEqual(
                producer.run_case(args, self.suite, "gl04-q1-squared-ltd-vs-cff-4d"), 0
            )
        definition = json.loads(run.call_args.args[0].read_text())
        policy = json.loads(run.call_args.kwargs["policy_path"].read_text())
        self.assertEqual(
            definition["tools"]["baseline"], definition["tools"]["candidate"]
        )
        self.assertEqual(
            definition["gate"]["baseline"], definition["gate"]["candidate"]
        )
        self.assertEqual(definition["gate"]["baseline"]["commit"], "b" * 40)
        self.assertEqual(policy["budget_seconds"], 240)
        self.assertEqual(policy["pairs"], 5)
        self.assertEqual(
            policy["thresholds"],
            {
                "generation_seconds": [0.5, 0.5],
                "warm_runtime_seconds_per_sample.SingleParametric": [0.5, 1e-6],
            },
        )
        self.assertEqual(
            policy["correctness_tolerance"], {"absolute": 0, "relative": 1e-9}
        )
        self.assertEqual(
            [c["index"] for c in policy["certified_zero"]["components"]], [1, 3, 5, 7]
        )
        for task in definition["tasks"]:
            self.assertEqual(
                task["argv"][task["argv"].index("--side") + 1], task["variant"]
            )
        fixture = json.loads(
            (run.call_args.args[0].parent / "fixture.json").read_text()
        )
        self.assertIn("$representation", fixture["card"])
        self.assertNotEqual(
            fixture["representation_hashes"]["cff"],
            fixture["representation_hashes"]["ltd"],
        )
        outputs = []
        for side, changed_inventory in [
            ("baseline", False),
            ("candidate", False),
            ("candidate", True),
        ]:
            work = self.directory / "capture" / "discovery" / str(len(outputs)) / side
            work.mkdir(parents=True)
            inventory = {"physical_cut": [1, 3] if changed_inventory else [1, 2]}
            metadata = {
                "representation_evidence": [
                    {"physical_inventory": inventory, "native_residue_count": 7}
                    for _ in fixture["corpus"]["points"]
                ]
            }
            arguments = [
                "adapter.py",
                "sample",
                "--fixture",
                str(run.call_args.args[0].parent / "fixture.json"),
                "--binary",
                sys.executable,
                "--work-dir",
                str(work),
                "--result",
                str(work / "result.json"),
                "--deadline",
                str(time.monotonic() + 240),
                "--side",
                side,
                "--commit",
                "b" * 40,
            ]
            with (
                patch.object(sys, "argv", arguments),
                patch.object(
                    producer,
                    "measure",
                    return_value=(
                        {
                            "generation_seconds": 1.0,
                            "warm_runtime_seconds_per_sample.SingleParametric": 0.001,
                        },
                        {"SingleParametric": [1.0, 1e-30] * 4},
                        metadata,
                    ),
                ),
            ):
                if changed_inventory:
                    with self.assertRaisesRegex(ValueError, "inventories differ"):
                        producer.sample_main()
                else:
                    self.assertEqual(producer.sample_main(), 0)
                    output = json.loads((work / "result.json").read_text())
                    self.assertEqual(
                        output["certificate"], policy["certified_zero"]["certificate"]
                    )
                    outputs.append(output)
        self.assertEqual(
            outputs[0]["metadata"]["physical_inventory_sha256_words"],
            outputs[1]["metadata"]["physical_inventory_sha256_words"],
        )

    def test_precise_preparation_stays_inside_one_deadline_and_is_reused_per_role(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "paper-massless-soft-cff4d-arb", self.repository
        )
        prepared = self.directory / "suite"
        for relative in fixture.corpus["inputs"]:
            target = prepared / "inputs" / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(self.repository / relative, target)
        fixture_path = prepared / "fixture.json"
        fixture_path.write_text(
            json.dumps(
                {
                    "card": fixture.card,
                    "corpus": fixture.corpus,
                    "config": fixture.config,
                }
            )
        )
        deadline = time.monotonic() + 7200
        paths = []

        def generate(binary, repository, directory, selected, actual_deadline):
            self.assertEqual(actual_deadline, deadline)
            directory.mkdir(parents=True)
            return (
                directory / "state",
                123.0,
                {"evaluator_count": 1, "generation_peak_ram_bytes": 1024},
            )

        def measure(
            binary,
            repository,
            directory,
            selected,
            actual_deadline,
            state,
            save_root,
            save_root_identity,
        ):
            self.assertEqual(actual_deadline, deadline)
            self.assertIsNone(save_root)
            self.assertIsNone(save_root_identity)
            paths.append(state)
            return (
                {
                    "evaluator_seconds_per_sample": 1.0,
                    "warm_runtime_seconds_per_sample.SingleParametric": 1.1,
                },
                {"SingleParametric": ["1e-411", "3e-158"]},
                {
                    "load_seconds": 0.1,
                    "model_warmup_seconds": 0.1,
                    "canonical_permutation": [0, 1, 2],
                    "point_bits": fixture.ray["canonical_point_bits"],
                },
            )

        results = []
        with (
            patch.object(producer, "generate", side_effect=generate) as generation,
            patch.object(producer, "measure", side_effect=measure),
        ):
            for repeat in range(2):
                for side, commit in [("baseline", "a" * 40), ("candidate", "b" * 40)]:
                    work = self.directory / "private" / "discovery" / str(repeat) / side
                    work.mkdir(parents=True)
                    output = work / "result.json"
                    arguments = [
                        "adapter.py",
                        "sample",
                        "--fixture",
                        str(fixture_path),
                        "--binary",
                        sys.executable,
                        "--work-dir",
                        str(work),
                        "--result",
                        str(output),
                        "--deadline",
                        str(deadline),
                        "--side",
                        side,
                        "--commit",
                        commit,
                        "--producer",
                        sys.executable,
                    ]
                    with patch.object(sys, "argv", arguments):
                        self.assertEqual(producer.sample_main(), 0)
                    results.append(json.loads(output.read_text()))
            self.assertEqual(generation.call_count, 2)
        self.assertEqual(paths[0], paths[2])
        self.assertEqual(paths[1], paths[3])
        self.assertNotEqual(paths[0][0], paths[1][0])
        self.assertEqual(
            [bool(r["metadata"]["preparation"]) for r in results],
            [True, True, False, False],
        )
        for result in results:
            self.assertEqual(
                result["outputs"]["SingleParametric"], ["1e-411", "3e-158"]
            )
            self.assertEqual(
                result["certificate"],
                fixture.qualification_policy()["certified_zero"]["certificate"],
            )

    def test_precise_suite_declares_slow_budget_and_native_clocks(self):
        from gammabench.gate import validate_policy

        args = Namespace(
            baseline_commit="a" * 40,
            candidate_commit="b" * 40,
            baseline_binary=Path(sys.executable),
            candidate_binary=Path(sys.executable),
            baseline_precise_producer=Path(sys.executable),
            candidate_precise_producer=Path(sys.executable),
            input_root=self.repository,
            work_dir=self.directory / "private",
            output_dir=self.directory / "public",
        )
        with patch("gammabench.gate.run", return_value=0) as run:
            self.assertEqual(
                producer.run_case(args, self.suite, "paper-massless-soft-cff4d-arb"), 0
            )
        definition = json.loads(run.call_args.args[0].read_text())
        policy = json.loads(run.call_args.kwargs["policy_path"].read_text())
        self.assertEqual(validate_policy(policy, definition), policy)
        self.assertEqual(
            (
                policy["budget_class"],
                policy["budget_seconds"],
                policy["correctness_format"],
            ),
            ("slow", 7200, "decimal"),
        )
        self.assertEqual(
            policy["correctness_tolerance"], {"absolute": 0, "relative": 1e-5}
        )
        self.assertNotIn("generation_seconds", policy["thresholds"])
        self.assertIs(policy["confirm_on_correctness_failure"], True)
        self.assertEqual(
            policy["thresholds"]["evaluator_seconds_per_sample"], [0.15, 1e-6]
        )
        for task in definition["tasks"]:
            self.assertNotIn("process_measurements", task)
            self.assertIn(task["variant"] + "-producer", task["tool_ids"])

    def test_ltd_timed_identity_requires_every_sample_and_native_threshold_inventory(
        self,
    ):
        self.fixture = producer.Fixture.from_suite(
            self.suite, "gl04-q1-squared-ltd-vs-cff-4d", self.repository, "ltd"
        )
        threshold = {
            "esurface_id": 12,
            "cut_boundary_edge_ids": [1, 2],
            "threshold_boundary_edge_ids": [4, 5, 6],
            "status": "can_become_pinched",
            "invariant_bound_is_applicable": True,
        }
        cut = {
            "cut_id": 0,
            "edge_ids": [1, 2],
            "raising_power": 1,
            "left_thresholds": [],
            "right_thresholds": [
                threshold,
                threshold | {"threshold_boundary_edge_ids": [4, 8]},
            ],
        }
        group = {
            "complete_residue_sum": True,
            "graphs": [{"name": "GL04", "native_residue_counts": [["ltd", 7]]}],
            "cuts": [
                cut,
                cut
                | {
                    "cut_id": 1,
                    "edge_ids": [1, 7, 8],
                    "right_thresholds": [
                        threshold
                        | {
                            "cut_boundary_edge_ids": [8],
                            "threshold_boundary_edge_ids": [5, 6],
                            "status": "potentially_existing",
                        }
                    ],
                },
                cut | {"cut_id": 2, "edge_ids": [3, 4], "right_thresholds": []},
            ],
            "loop_momentum_bases": [{"edge_ids": [1, 3, 5]}],
            "threshold_esurfaces": [{"edge_ids": [4, 5]}],
        }
        attempt = {
            "precision": "Double",
            "three_dimensional_representation": "ltd",
            "status": {"Stable": 2},
        }
        value = self.value | {
            "integrand_name": "numerator",
            "point": self.fixture.corpus["points"][0],
            "discrete_dim": [],
            "target_seconds": 2.0,
            "batches": [
                {
                    "total": 0.001,
                    "attempt_signatures": [{"samples": 5, "attempts": [attempt]}],
                    "displayed_result_bounds": [[1.0, 1.0], [0.5, 0.5]],
                    "invalid_result_samples": 0,
                }
                for _ in range(10)
            ],
            "integrand_info": {
                "process_id": 0,
                "integrand_name": "numerator",
                "kind": "cross_section",
                "generated_representations": ["ltd"],
                "generation_compilation": "Eager",
                "active_f64_backend": "eager",
                "graph_count": 1,
                "graph_group_count": 1,
                "graph_groups": [group],
            },
        }
        self.assertEqual(self.read_result(value), (0.001, [1.0, 0.5], 50))
        # Correct warmup and stable attempts must not hide a poisoned timed row.
        for bounds in (
            None,
            [],
            [[1.0]],
            [[1.0, 1.0], [0.5, 0.5, 0.5]],
            [[True, 1.0], [0.5, 0.5]],
            [[1.0, math.nan], [0.5, 0.5]],
            [[1.0, 1.0], [0.5, math.inf]],
            [[1.0, 1.0], [0.6, 0.5]],
            [[0.0, 1.0], [0.5, 0.5]],
            [[1.0, 1.01], [0.5, 0.5]],
            [[1.0, 1.0], [-0.5, 0.5]],
        ):
            changed = copy.deepcopy(value)
            changed["batches"][0]["displayed_result_bounds"] = bounds
            with self.subTest(bounds=bounds), self.assertRaises(ValueError):
                self.read_result(changed)
        for invalid in (None, True, -1, 1, 0.0):
            changed = copy.deepcopy(value)
            changed["batches"][0]["invalid_result_samples"] = invalid
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                self.read_result(changed)
        for key in ("displayed_result_bounds", "invalid_result_samples"):
            changed = copy.deepcopy(value)
            del changed["batches"][0][key]
            with self.assertRaises(ValueError):
                self.read_result(changed)
        changed = copy.deepcopy(value)
        changed["batches"][0]["displayed_result_bounds"] = [
            [1.0 - 1e-10, 1.0 + 1e-10],
            [0.5, 0.5],
        ]
        self.assertEqual(self.read_result(changed), (0.001, [1.0, 0.5], 50))
        # A zero component has no allowance from the other component's scale.
        changed = copy.deepcopy(value)
        changed["displayed_result"]["im"] = 0.0
        for batch in changed["batches"]:
            batch["displayed_result_bounds"][1] = [0.0, 0.0]
        self.assertEqual(self.read_result(changed), (0.001, [1.0, 0.0], 50))
        changed["batches"][0]["displayed_result_bounds"][1][1] = 1e-300
        with self.assertRaises(ValueError):
            self.read_result(changed)
        for attempts in (
            [],
            [attempt | {"precision": "Quad"}],
            [attempt | {"three_dimensional_representation": "cff"}],
            [attempt, attempt],
            [attempt | {"status": {"Unstable": 2}}],
        ):
            changed = copy.deepcopy(value)
            changed["batches"][0]["attempt_signatures"][0]["attempts"] = attempts
            with self.subTest(attempts=attempts), self.assertRaises(ValueError):
                self.read_result(changed)
        for count in (0, True, 4):
            changed = copy.deepcopy(value)
            changed["batches"][0]["attempt_signatures"][0]["samples"] = count
            with self.assertRaises(ValueError):
                self.read_result(changed)
        changed = copy.deepcopy(value)
        changed["batches"][0]["attempt_signatures"][0]["samples"] = 4
        changed["batches"][1]["attempt_signatures"][0]["samples"] = 6
        with self.assertRaises(ValueError):
            self.read_result(changed)
        changed = copy.deepcopy(value)
        changed["total_samples"] = 53
        for batch in changed["batches"][:3]:
            batch["attempt_signatures"][0]["samples"] = 6
        self.assertEqual(self.read_result(changed), (0.001, [1.0, 0.5], 53))
        # The remainder belongs to the first batches, as in the native splitter.
        changed["batches"][0]["attempt_signatures"][0]["samples"] = 5
        changed["batches"][-1]["attempt_signatures"][0]["samples"] = 6
        with self.assertRaises(ValueError):
            self.read_result(changed)
        for key, wrong in (
            ("generated_representations", ["cff", "ltd"]),
            ("active_f64_backend", "symjit"),
        ):
            changed = copy.deepcopy(value)
            changed["integrand_info"][key] = wrong
            with self.assertRaises(ValueError):
                self.read_result(changed)
        for mutation in (
            "rows",
            "thresholds",
            "power",
            "cut",
            "survivor_threshold",
            "directive",
            "support",
        ):
            changed = copy.deepcopy(value)
            current = changed["integrand_info"]["graph_groups"][0]
            if mutation == "rows":
                current["graphs"][0]["native_residue_counts"] = [["ltd", 0]]
            elif mutation == "power":
                current["cuts"][0]["raising_power"] = 2
            elif mutation == "cut":
                current["cuts"][0]["edge_ids"] = [2, 7]
            elif mutation == "survivor_threshold":
                current["cuts"][2]["right_thresholds"] = [threshold]
            elif mutation == "directive":
                current["graphs"][0]["threshold_counterterm_directives"] = [
                    {"multiplier": "i"}
                ]
            elif mutation == "support":
                current["cuts"][0]["right_thresholds"][0][
                    "threshold_boundary_edge_ids"
                ] = [4, 5]
            else:
                for c in current["cuts"]:
                    c["right_thresholds"] = []
            with self.assertRaises(ValueError):
                self.read_result(changed)

    def test_gl04_zero_certificate_rejects_changed_source_and_configuration(self):
        name = "gl04-q1-squared-ltd-vs-cff-4d"
        fixture = producer.Fixture.from_suite(self.suite, name, self.repository)
        self.assertEqual(
            fixture.certified_imaginary_zero,
            producer.Fixture.GL04_IMAGINARY_ZERO,
        )
        other = copy.deepcopy(self.suite)
        other["representation_comparisons"]["other-ltd"] = {
            "case": "gl16-q7-squared-projected-4d",
            "comparison": "ltd_vs_cff",
        }
        strict = producer.Fixture.from_suite(other, "other-ltd", self.repository, "ltd")
        self.assertIsNone(strict.certified_imaginary_zero)

        for section, key, value in (
            ("scalar", "bench_duration_seconds", 3.0),
            ("scalar", "correctness_tolerance", {"absolute": 1e-8, "relative": 1e-9}),
        ):
            changed = copy.deepcopy(self.suite)
            changed[section][key] = value
            with self.assertRaises(ValueError):
                producer.Fixture.from_suite(changed, name, self.repository)
        changed = copy.deepcopy(self.suite)
        changed["scalar"]["corpus"]["points"][0][0] = 0.123
        with self.assertRaises(ValueError):
            producer.Fixture.from_suite(changed, name, self.repository)
        paths = ["benchmarks/performance/scalar.toml", *fixture.corpus["inputs"]]
        for relative in paths:
            target = self.directory / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes((self.repository / relative).read_bytes())
        for relative in paths:
            target = self.directory / relative
            original = target.read_bytes()
            target.write_bytes(original + b"\n")
            with self.subTest(source=relative), self.assertRaises(ValueError):
                producer.Fixture.from_suite(self.suite, name, self.directory)
            target.write_bytes(original)

    def test_gl04_zero_certificate_checks_saved_phase_defaults_after_timing(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "gl04-q1-squared-ltd-vs-cff-4d", self.repository, "ltd"
        )
        # Minimal emitted metadata: checks must bind native defaults as well as
        # the explicitly frozen input card, including restricted model widths.
        global_settings = """
[global.generation.threshold_subtraction]
enable_thresholds = true
[global.generation.uv]
softct = true
subtract_uv = true
generate_integrated = true
local_uv_cts_from_expanded_4d_integrands = true
[global.generation.uv.renormalization_prescription]
preset = "custom"
log_divergent = "MUV"
massive_power_divergent = "MUV"
massless_power_divergent = "MUV"
overrides = []
[global.generation.uv.vakint]
normalization = "MSbar"
additional_normalization = "1"
evaluation_methods = ["alphaloop", "matad", "fmft"]
"""
        runtime = """
[general]
m_uv = 20.0
mu_r = 3.0
renormalization_localization_scale = 1000.0
numerator_sampling_scale = 1.0
additional_param_values = []
disable_flux_factor = false
integral_unit = "auto"
[model]
[kinematics]
e_cm = 1.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[1.0, 0.0, 0.0, 0.0]]
helicities = [0]
[subtraction]
disable_threshold_subtraction = false
"""
        phase_values = {
            "ZERO": [0.0, 0.0],
            "lam": [1.0, 0.0],
            "mass_scalar_1": [0.1, 0.0],
            "width_scalar_1": [0.0, 0.0],
            "mass_scalar_2": [2.0, 0.0],
            "width_scalar_2": [0.0, 0.0],
        }
        model = {
            "parameters": [
                {"name": name, "value": value, "parameter_type": "real"}
                for name, value in phase_values.items()
            ],
            "couplings": [{"name": "SCALAR_COUPLING", "value": [0.0, -1.0]}],
        }
        files = {
            "global_settings.toml": global_settings,
            "default_runtime_settings.toml": runtime,
            "processes/cross_sections/scalar_gl04/numerator/integrand/settings.toml": "[model]"
            + runtime.split("[model]", 1)[1],
            "model.json": json.dumps(model),
            "model_parameters.json": json.dumps(
                {
                    name: phase_values[name]
                    for name in ("lam", "mass_scalar_1", "mass_scalar_2")
                }
            ),
            "generation_summary.json": json.dumps(
                {
                    "peak_ram_bytes": 1,
                    "reports": [
                        {
                            "graph_name": "GL04",
                            "stats": {
                                "evaluator_count": 1,
                                **{
                                    stage: {"secs": 0, "nanos": 1}
                                    for stage in (
                                        "total_time",
                                        "evaluator_spenso_time",
                                        "evaluator_symbolica_time",
                                        "evaluator_compile_time",
                                    )
                                },
                            },
                        }
                    ],
                }
            ),
        }
        mutations = [None]
        mutations.extend(
            (
                "global_settings.toml",
                global_settings,
                global_settings + "\n[global.generation.medium]\n" + medium,
            )
            for medium in [
                'mode = "thermodynamic_equilibrium"',
                'mode = "vacuum"\nvacuum_subtraction = true',
            ]
        )
        mutations.extend(
            ("global_settings.toml", old, new)
            for old, new in (
                ("softct = true", "softct = false"),
                ('"MSbar"', '"pySecDec"'),
                ('additional_normalization = "1"', 'additional_normalization = "i"'),
                ('preset = "custom"', 'preset = "qcd_hybrid"'),
                ('log_divergent = "MUV"', 'log_divergent = "IR"'),
            )
        )
        mutations.extend(
            (path, old, new)
            for path in (
                "default_runtime_settings.toml",
                "processes/cross_sections/scalar_gl04/numerator/integrand/settings.toml",
            )
            for old, new in (
                ("e_cm = 1.0", "e_cm = 2.0"),
                ("[[1.0,", "[[2.0,"),
            )
        )
        mutations.extend(
            ("default_runtime_settings.toml", old, new)
            for old, new in (
                ('integral_unit = "auto"', 'integral_unit = "pb"'),
                ("m_uv = 20.0", "m_uv = -20.0"),
            )
        )
        path = "processes/cross_sections/scalar_gl04/numerator/integrand/settings.toml"
        mutations.append(
            (path, files[path], files[path] + "\n[general]\nm_uv = -20.0\n")
        )
        for name in ("lam", "mass_scalar_1", "width_scalar_1"):
            changed = copy.deepcopy(model)
            next(
                parameter
                for parameter in changed["parameters"]
                if parameter["name"] == name
            )["value"][1] = 0.1
            mutations.append(("model.json", files["model.json"], json.dumps(changed)))
        mutations.append(
            ("model_parameters.json", '"lam": [1.0, 0.0]', '"lam": [2.0, 0.0]')
        )
        external_width = json.loads(files["model_parameters.json"]) | {
            "width_scalar_1": [0.1, 0.0]
        }
        mutations.append(
            (
                "model_parameters.json",
                files["model_parameters.json"],
                json.dumps(external_width),
            )
        )
        for index, mutation in enumerate(mutations):
            directory = self.directory / str(index)
            contents = files.copy()
            if mutation:
                path, old, new = mutation
                self.assertIn(old, contents[path])
                contents[path] = contents[path].replace(old, new)

            def generate(*_, contents=contents, directory=directory, logfile_filter):
                self.assertEqual(logfile_filter, "off")
                for relative, text in contents.items():
                    path = directory / "state" / relative
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text(text)

            with (
                self.subTest(mutation=mutation),
                patch.object(producer, "run_cli", side_effect=generate),
            ):
                arguments = (
                    Path(sys.executable),
                    self.repository,
                    directory,
                    fixture,
                    time.monotonic() + 10,
                )
                if mutation:
                    with self.assertRaises(ValueError):
                        producer.generate(*arguments)
                else:
                    with patch.object(
                        producer.time, "monotonic", side_effect=[10.0, 12.0]
                    ):
                        _, seconds, _ = producer.generate(*arguments)
                        self.assertEqual(seconds, 10.0)

    def test_slow_family_keeps_fast_limits_and_original_soft_prescriptions(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "paper-massless-soft-cff4d-arb", self.repository
        )
        self.assertEqual(fixture.timeout, 7200)
        self.assertEqual(
            fixture.config["required_metrics"],
            ["evaluator_seconds_per_sample", "warm_runtime_seconds_per_sample"],
        )
        original = producer.tomllib.loads(
            (
                self.repository
                / "tests/resources/run_cards/paper_figure_b1_double_triangle_soft_ir.toml"
            ).read_text()
        )
        card = producer.tomllib.loads(fixture.card)
        expected = original["cli_settings"]["global"]["generation"]["uv"] | {
            "local_uv_cts_from_expanded_4d_integrands": True,
            "softct": True,
            "subtract_uv": True,
            "final_integrand": "ThreeD",
        }
        self.assertEqual(card["cli_settings"]["global"]["generation"]["uv"], expected)
        self.assertEqual(
            card["cli_settings"]["global"]["generation"]["evaluator"],
            original["cli_settings"]["global"]["generation"]["evaluator"]
            | {
                "inline_numerator_functions": True,
                "summed": False,
                "summed_function_map": False,
                "compile": False,
                "store_atom": False,
            },
        )
        self.assertEqual(
            card["default_runtime_settings"]["kinematics"],
            original["default_runtime_settings"]["kinematics"],
        )
        self.assertEqual(
            card["default_runtime_settings"]["general"],
            original["default_runtime_settings"]["general"] | {"enable_cache": False},
        )
        self.assertFalse(
            card["cli_settings"]["global"]["generation"]["threshold_subtraction"][
                "enable_thresholds"
            ]
        )
        with self.assertRaises(ValueError):
            producer.Fixture(
                self.fixture.card,
                self.fixture.corpus,
                self.fixture.config | {"fixture_timeout_seconds": 7200},
                self.repository,
            )

    def test_precise_producer_contract_and_evaluator_timing(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "paper-massless-soft-cff4d-arb", self.repository
        )
        evaluation = {
            "output": ["-5.33e-411", "-3.31e-158"],
            "evaluator_seconds": 38.0,
            "physical_seconds": 38.5,
            "attempts": [{"precision": "Arb", "status": {"Stable": 2}}],
        }
        value = {
            "commit": "a" * 40,
            "process_id": 0,
            "integrand": fixture.corpus["integrand"],
            "precision_bits": 1000,
            "certified_real_zero": producer.Fixture.PAPER_REAL_ZERO.copy(),
            "point_bits": [fixture.ray["canonical_point_bits"][i] for i in [1, 0, 2]],
            "canonical_point_bits": fixture.ray["canonical_point_bits"],
            "canonical_permutation": [1, 0, 2],
            "load_seconds": 2.0,
            "model_warmup_seconds": 0.01,
            "warmup_samples": 1,
            "measured_samples": 1,
            "evaluations": [
                evaluation | {"evaluator_seconds": 39.0, "physical_seconds": 40.0},
                evaluation,
            ],
        }
        path = self.directory / "precise.json"
        path.write_text(json.dumps(value))
        timing, output, _ = producer.precise_result(path, fixture, "a" * 40)
        self.assertEqual(timing, 38.0)
        self.assertEqual(output, evaluation["output"])
        with patch.object(
            producer,
            "run_cli",
            side_effect=lambda command, *_: Path(command[-1]).write_text(
                json.dumps(value)
            ),
        ):
            metrics, measured_output, _ = producer.measure(
                Path(sys.executable),
                self.repository,
                self.directory / "measurement",
                fixture,
                time.monotonic() + 10,
                (self.directory / "state", Path(sys.executable), "a" * 40),
            )
        self.assertEqual(
            metrics,
            {
                "evaluator_seconds_per_sample": 38.0,
                "warm_runtime_seconds_per_sample.SingleParametric": 38.5,
            },
        )
        self.assertEqual(measured_output, {"SingleParametric": evaluation["output"]})
        # A legitimate catalogue/runtime ordering change preserves physical input.
        permuted = value | {
            "canonical_permutation": [2, 0, 1],
            "point_bits": [fixture.ray["canonical_point_bits"][i] for i in [2, 0, 1]],
        }
        path.write_text(json.dumps(permuted))
        self.assertEqual(producer.precise_result(path, fixture, "a" * 40)[0], 38.0)
        changes = [
            ("precision_bits", 53),
            ("certified_real_zero", None),
            (
                "certified_real_zero",
                producer.Fixture.PAPER_REAL_ZERO | {"component": 1},
            ),
            ("commit", "b" * 40),
            ("point_bits", [[0, 0, 0]]),
            ("canonical_permutation", [0, 1, 2]),
            ("model_warmup_seconds", 0),
            ("warmup_samples", 0),
            ("measured_samples", 2),
            ("evaluations", [evaluation]),
        ]
        for key, wrong in changes:
            with self.subTest(key=key):
                path.write_text(json.dumps(value | {key: wrong}))
                with self.assertRaises(ValueError):
                    producer.precise_result(path, fixture, "a" * 40)
        for changed in (
            evaluation | {"output": [0.0, "-3.31e-158"]},
            evaluation | {"output": ["-5.33e-411", "0"]},
            evaluation | {"output": ["NaN", "-3.31e-158"]},
            evaluation | {"attempts": []},
            evaluation
            | {"attempts": [{"precision": "Double", "status": {"Stable": 2}}]},
            evaluation | {"attempts": [{"precision": "Arb", "status": {"Stable": 1}}]},
            evaluation
            | {
                "attempts": [
                    {
                        "precision": "Arb",
                        "status": {"Stable": 2},
                        "three_dimensional_representation": "ltd",
                    }
                ]
            },
        ):
            path.write_text(json.dumps(value | {"evaluations": [changed, changed]}))
            with self.assertRaises(ValueError):
                producer.precise_result(path, fixture, "a" * 40)

    def test_explicit_lane_selection_never_counts_the_slow_case_as_fast_coverage(self):
        cases = producer.Fixture.cases(self.suite)
        for lane, count in (("fast", 26), ("slow", 1), ("all", 27)):
            directory = self.directory / lane
            arguments = [
                "run_performance.py",
                "--lane",
                lane,
                "--input-root",
                str(self.repository),
                "--baseline-binary",
                sys.executable,
                "--candidate-binary",
                sys.executable,
                "--baseline-commit",
                "a" * 40,
                "--candidate-commit",
                "b" * 40,
                "--work-dir",
                str(directory / "private"),
                "--output-dir",
                str(directory / "public"),
            ]
            with (
                patch.object(sys, "argv", arguments),
                patch.object(producer, "run_case", return_value=0) as run,
            ):
                self.assertEqual(producer.main(), 0)
            selected = [call.args[2] for call in run.call_args_list]
            self.assertEqual(len(selected), count)
            self.assertEqual(
                "paper-massless-soft-cff4d-arb" in selected, lane != "fast"
            )
            self.assertEqual(self.IDENSO_CASE in selected, lane != "slow")
            self.assertEqual("ghg-3l-uv" in selected, lane != "slow")
            self.assertTrue(set(selected) <= cases.keys())

    def test_idenso_suite_declares_a_fast_exact_gate_on_both_producers(self):
        from gammabench.gate import validate_policy

        baseline, _ = self.synthetic_idenso_producer("baseline", "a" * 40)
        candidate, _ = self.synthetic_idenso_producer("candidate", "b" * 40)
        context = {"system": "x86_64-linux"}
        build = {
            side: {"package": "/nix/store/cli", "store": {}, "context": context}
            for side in ("baseline", "candidate")
        }
        with patch("gammabench.gate.run", return_value=0) as run:
            self.assertEqual(
                self.run_idenso_case("policy", baseline, candidate, build)[0], 0
            )
        definition = json.loads(run.call_args.args[0].read_text())
        policy = json.loads(run.call_args.kwargs["policy_path"].read_text())
        self.assertEqual(validate_policy(policy, definition), policy)
        self.assertNotIn("budget_class", policy)
        self.assertEqual((policy["pairs"], policy["budget_seconds"]), (5, 120))
        self.assertEqual(
            policy["correctness_tolerance"], {"absolute": 0, "relative": 0}
        )
        self.assertEqual(
            policy["thresholds"],
            {
                "simplify_seconds_per_sample": [0.15, 1e-3],
                "projection_seconds_per_sample": [0.15, 1e-3],
            },
        )
        self.assertEqual(policy["output_groups"], [policy["reference_group"]])
        self.assertEqual(
            definition["build"],
            {side: {"context": context} for side in ("baseline", "candidate")},
        )
        for side, path in (("baseline", baseline), ("candidate", candidate)):
            self.assertEqual(definition["tools"][side]["path"], str(path))
        for task in definition["tasks"]:
            self.assertNotIn("process_measurements", task)
            self.assertEqual(task["tool_ids"], [task["variant"], "python"])
            self.assertEqual(
                set(task["inputs"].values()),
                {
                    "fixture.json",
                    "inputs/benchmarks/performance/idenso_sample.rs",
                    "inputs/benchmarks/performance/idenso_sample.nix",
                },
            )

    def test_idenso_gate_compares_every_canonical_component_exactly(self):
        from gammabench.gate import numeric_tree
        from gammabench.snapshot import load, verify

        baseline, report = self.synthetic_idenso_producer("baseline", "a" * 40)
        same, _ = self.synthetic_idenso_producer("same", "b" * 40)
        status, output = self.run_idenso_case("same", baseline, same)
        self.assertEqual(status, 0)
        verify(output / "discovery")
        records = load(output / "discovery")["records"]
        self.assertEqual(len(records), 10)
        expected = [
            component
            for operation in report["operations"]
            for component in (
                *operation["canonical_sha256_words"],
                operation["canonical_terms"],
                operation["slot_count"],
                *operation["canonical_slots_sha256_words"],
            )
        ]
        for record in records:
            result = record["result"]
            self.assertEqual(result["outputs"], {"canonical": expected})
            for key in ("metrics", "outputs", "metadata"):
                self.assertTrue(numeric_tree(result[key]))
        public = "".join(p.read_text() for p in output.rglob("*.json"))
        self.assertNotIn("PRIVATE-SLOT", public)
        for operation in report["operations"]:
            self.assertNotIn(operation["canonical_sha256"], public)

        changed, _ = self.synthetic_idenso_producer("changed", "b" * 40, "changed")
        status, output = self.run_idenso_case("changed", baseline, changed)
        self.assertEqual(status, 1)
        gate = json.loads((output / "gate.json").read_text())
        self.assertEqual(gate["report"]["invalid_input"], 0)
        # All sixteen digest words differ in each of the five candidate samples.
        self.assertEqual(gate["report"]["correctness_mismatches"], 80)

    def test_idenso_gate_rejects_a_reordered_tensor_interface(self):
        baseline, report = self.synthetic_idenso_producer("baseline", "a" * 40)
        reordered, changed = self.synthetic_idenso_producer(
            "reordered", "b" * 40, slots=self.IDENSO_SLOTS[::-1]
        )
        # Only the slot order distinguishes the two reports.
        restored = copy.deepcopy(changed) | {"commit": report["commit"]}
        for operation, original in zip(restored["operations"], report["operations"]):
            self.assertEqual(
                operation["canonical_slots"], original["canonical_slots"][::-1]
            )
            for key in ("canonical_slots", "canonical_slots_sha256_words"):
                operation[key] = original[key]
        self.assertEqual(restored, report)

        status, output = self.run_idenso_case("reordered", baseline, reordered)
        self.assertEqual(status, 1)
        gate = json.loads((output / "gate.json").read_text())
        self.assertEqual(gate["report"]["invalid_input"], 0)
        # All sixteen slot digest words differ in each of the five candidate samples.
        self.assertEqual(gate["report"]["correctness_mismatches"], 80)

    def test_idenso_gate_confirms_a_slower_operation(self):
        baseline, _ = self.synthetic_idenso_producer("baseline", "a" * 40)
        slower, _ = self.synthetic_idenso_producer("slower", "b" * 40, seconds=0.07)
        status, output = self.run_idenso_case("slower", baseline, slower)
        self.assertEqual(status, 1)
        report = json.loads((output / "gate.json").read_text())["report"]
        self.assertEqual(report["correctness_mismatches"], 0)
        self.assertEqual(
            {metric["status"] for metric in report["metrics"].values()}, {1}
        )

    def test_idenso_case_needs_both_producers_but_no_cli(self):
        baseline, _ = self.synthetic_idenso_producer("baseline", "a" * 40)
        candidate, _ = self.synthetic_idenso_producer("candidate", "b" * 40)
        with self.assertRaisesRegex(ValueError, "both source-bound producers"):
            self.run_idenso_case("one-sided", baseline, None)

        def run(name, *extra):
            arguments = [
                "run_performance.py",
                "--input-root",
                str(self.repository),
                "--baseline-commit",
                "a" * 40,
                "--candidate-commit",
                "b" * 40,
                "--work-dir",
                str(self.directory / name / "private"),
                "--output-dir",
                str(self.directory / name / "public"),
                *extra,
            ]
            with patch.object(sys, "argv", arguments):
                return producer.main()

        case = ["--case", self.IDENSO_CASE]
        both = [
            "--baseline-idenso-producer",
            str(baseline),
            "--candidate-idenso-producer",
            str(candidate),
        ]
        self.assertEqual(run("complete", *case, *both), 0)
        self.assertEqual(run("missing", *case, *both[:2]), 2)
        failure = self.directory / "missing/public" / self.IDENSO_CASE / "failure.json"
        self.assertEqual(json.loads(failure.read_text())["status"], 2)
        self.assertEqual(run("absent", *case, *both[:3], "/absent"), 2)
        self.assertEqual(run("no-cli", *both), 2)
        self.assertFalse((self.directory / "no-cli/public").exists())

    def test_idenso_report_contract_rejects_changed_or_malformed_evidence(self):
        fixture = producer.Fixture.from_suite(
            self.suite, self.IDENSO_CASE, self.repository
        )
        self.assertEqual(fixture.operations, ["simplify", "projection"])
        _, report = self.synthetic_idenso_producer("baseline", "a" * 40)
        path = self.directory / "report.json"

        def read(value):
            path.write_text(json.dumps(value))
            return fixture.result(path, "a" * 40)

        self.assertEqual(
            read(report)[0],
            {
                "simplify_seconds_per_sample": 0.05,
                "projection_seconds_per_sample": 0.05,
            },
        )
        for key, wrong in (
            ("commit", "b" * 40),
            ("case", "other"),
            ("warmup_iterations", 0),
            ("warmup_iterations", 2),
            ("warmup_iterations", True),
            ("timed_iterations", 0),
            ("timed_iterations", 4),
            ("timed_iterations", True),
            ("timed_iterations", 5.0),
            ("operations", report["operations"][:1]),
            ("operations", report["operations"][::-1]),
        ):
            with self.subTest(key=key, wrong=wrong), self.assertRaises(ValueError):
                read(report | {key: wrong})
        for count in (1, 4, 6):
            # A self-consistent report must still run the declared iterations.
            changed = copy.deepcopy(report) | {"timed_iterations": count}
            for operation in changed["operations"]:
                operation["sample_seconds"] = [0.05] * count
            with (
                self.subTest(iterations=count),
                self.assertRaisesRegex(ValueError, "iterations"),
            ):
                read(changed)
        single = producer.IdensoFixture(
            fixture.corpus, fixture.config | {"iterations": 1}, self.repository
        )
        changed = copy.deepcopy(report) | {"timed_iterations": 1}
        for operation in changed["operations"]:
            operation["sample_seconds"] = [0.05]
        path.write_text(json.dumps(changed))
        single.result(path, "a" * 40)
        path.write_text(json.dumps(changed | {"timed_iterations": True}))
        with self.assertRaisesRegex(ValueError, "iterations"):
            single.result(path, "a" * 40)

        words = report["operations"][0]["canonical_sha256_words"]
        slots = report["operations"][0]["canonical_slots"]
        slots_words = report["operations"][0]["canonical_slots_sha256_words"]
        for key, wrong in (
            ("seconds_per_sample", 0),
            ("seconds_per_sample", 0.06),
            ("warmup_agrees", False),
            ("canonical_sha256_words", words[:7]),
            ("canonical_sha256_words", [2**32, *words[1:]]),
            ("canonical_sha256_words", words[::-1]),
            ("canonical_terms", 0),
            ("slot_count", 3),
            ("canonical_slots", slots[::-1]),
            ("canonical_slots", [slots[0], 1]),
            ("canonical_slots", [slots[0], None]),
            ("canonical_slots", [slots[0], [slots[1]]]),
            ("canonical_slots", "mu"),
            ("canonical_slots", dict.fromkeys(slots, 0)),
            ("canonical_slots_sha256_words", slots_words[:7]),
            ("canonical_slots_sha256_words", slots_words[::-1]),
            ("canonical_slots_sha256_words", [float(word) for word in slots_words]),
            ("canonical_slots_sha256_words", None),
        ):
            with self.subTest(key=key, wrong=wrong), self.assertRaises(ValueError):
                changed = copy.deepcopy(report)
                changed["operations"][0][key] = wrong
                read(changed)

        for change in (
            {"correctness_tolerance": {"absolute": 0, "relative": 1e-9}},
            {"fixture_timeout_seconds": 241},
            {"required_metrics": []},
            {"required_metrics": ["generation_seconds"]},
            {"pairs": 3},
            {"iterations": 0},
            {"iterations": True},
            {"iterations": 5.0},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                producer.IdensoFixture(
                    fixture.corpus, fixture.config | change, self.repository
                )

    def test_idenso_workloads_can_time_other_operations(self):
        suite = copy.deepcopy(self.suite)
        suite["workloads"]["closed-traces"] = {
            "family": "idenso",
            "case": "closed-traces",
            "required_metrics": ["evaluate_closed_traces_seconds_per_sample"],
            "iterations": 7,
        }
        fixture = producer.Fixture.from_suite(suite, "closed-traces", self.repository)
        self.assertEqual(fixture.operations, ["evaluate_closed_traces"])
        self.assertEqual(fixture.iterations, 7)
        original = producer.Fixture.from_suite(suite, self.IDENSO_CASE, self.repository)
        self.assertEqual(original.operations, ["simplify", "projection"])
        self.assertEqual(original.iterations, self.suite["idenso"]["iterations"])

    def test_colour_first_case_gates_each_exact_operation(self):
        from gammabench.snapshot import load, verify

        case = "colour-first-scheduling"
        operations = self.IDENSO_OPERATIONS[case]
        fixture = producer.Fixture.from_suite(self.suite, case, self.repository)
        self.assertEqual(fixture.corpus["case"], case)
        self.assertEqual(fixture.operations, list(operations))
        self.assertEqual(fixture.iterations, self.suite["idenso"]["iterations"])
        self.assertEqual(fixture.timeout, 120)
        baseline, _ = self.synthetic_idenso_producer("baseline", "a" * 40, case=case)
        candidate, _ = self.synthetic_idenso_producer("candidate", "b" * 40, case=case)
        status, output = self.run_idenso_case(
            "colour-first", baseline, candidate, case=case
        )
        self.assertEqual(status, 0)
        verify(output / "discovery")
        records = load(output / "discovery")["records"]
        self.assertEqual(len(records), 10)
        for record in records:
            result = record["result"]
            self.assertEqual(
                set(result["metrics"]),
                {f"{operation}_seconds_per_sample" for operation in operations},
            )
            # Sixteen digest words, the term and the slot count per operation.
            self.assertEqual(len(result["outputs"]["canonical"]), 18 * len(operations))

    def test_multigraph_scalar_fixture_hashes_all_inputs_and_combines_dot(self):
        for route in ("orientation-3d", "explicit-3d", "projected-4d"):
            with self.subTest(route=route):
                fixture = producer.Fixture.from_suite(
                    self.suite, f"scalar-3l-corpus-{route}", self.repository
                )
                self.assertEqual(
                    fixture.expected_graph_names(), ["GL04", "GL16", "GL02"]
                )
                self.assertNotIn("graph_name", fixture.corpus)
                self.assertEqual(
                    fixture.corpus["graph_names"], ["GL04", "GL16", "GL02"]
                )
                for graph_file in (
                    "benchmarks/performance/scalar-3l-gl04-q1-squared.dot",
                    "benchmarks/performance/scalar-3l-gl16-q7-squared.dot",
                    "benchmarks/performance/scalar-3l-gl02-energy-quartic.dot",
                ):
                    self.assertIn(graph_file, fixture.corpus["inputs"])
                card = producer.tomllib.loads(fixture.card)
                imports = [
                    cmd for cmd in card["commands"] if cmd.startswith("import graphs ")
                ]
                self.assertEqual(len(imports), 1)
                self.assertIn("corpus-graphs.dot", imports[0])
                self.assertIsNotNone(fixture.combined_dot)
                for name in ("GL04", "GL16", "GL02"):
                    self.assertIn(f"digraph {name}", fixture.combined_dot)

    def test_multigraph_validation_rejects_ambiguous_or_invalid_declarations(self):
        base = json.loads(json.dumps(self.suite))
        bad_both_names = json.loads(json.dumps(base))
        bad_both_names["workloads"]["scalar-3l-corpus"]["graph_name"] = "GL04"
        with self.assertRaisesRegex(ValueError, "graph_name or graph_names"):
            producer.Fixture.from_suite(
                bad_both_names, "scalar-3l-corpus-projected-4d", self.repository
            )

        bad_dup_names = json.loads(json.dumps(base))
        bad_dup_names["workloads"]["scalar-3l-corpus"]["graph_names"] = [
            "GL04",
            "GL04",
        ]
        with self.assertRaisesRegex(ValueError, "Invalid corpus graph_names"):
            producer.Fixture.from_suite(
                bad_dup_names, "scalar-3l-corpus-projected-4d", self.repository
            )

        bad_both_files = json.loads(json.dumps(base))
        bad_both_files["workloads"]["scalar-3l-corpus"]["graph"] = (
            "scalar-3l-gl04-q1-squared.dot"
        )
        with self.assertRaisesRegex(ValueError, "graph or graphs"):
            producer.Fixture.from_suite(
                bad_both_files, "scalar-3l-corpus-projected-4d", self.repository
            )

        bad_comparison = json.loads(json.dumps(base))
        bad_comparison["representation_comparisons"]["bad-ltd-vs-cff"] = {
            "case": "scalar-3l-corpus-projected-4d",
            "comparison": "ltd_vs_cff",
        }
        with self.assertRaisesRegex(ValueError, "Invalid representation comparison"):
            producer.Fixture.cases(bad_comparison)

    def test_multigraph_generate_sums_reports_and_rejects_partial_or_duplicate(self):
        fixture = producer.Fixture.from_suite(
            self.suite, "scalar-3l-corpus-projected-4d", self.repository
        )

        def make_stats(eval_count, secs, nanos):
            return {
                "evaluator_count": eval_count,
                "total_time": {"secs": secs, "nanos": nanos},
                "evaluator_spenso_time": {"secs": 0, "nanos": nanos},
                "evaluator_symbolica_time": {"secs": 0, "nanos": nanos},
                "evaluator_compile_time": {"secs": 0, "nanos": 0},
            }

        def run_with_reports(reports, name):
            directory = self.directory / name

            def fake_cli(command, repository, log_path, deadline, **_):
                state = directory / "state"
                state.mkdir()
                self.assertTrue((directory / "corpus-graphs.dot").is_file())
                (state / "generation_summary.json").write_text(
                    json.dumps({"peak_ram_bytes": 64 * 1024**2, "reports": reports})
                )

            with patch.object(producer, "run_cli", side_effect=fake_cli):
                return producer.generate(
                    Path("/bin/true"),
                    self.repository,
                    directory,
                    fixture,
                    producer.time.monotonic() + 60,
                )

        _, _, metadata = run_with_reports(
            [
                {"graph_name": "GL04", "stats": make_stats(7, 1, 200_000_000)},
                {"graph_name": "GL16", "stats": make_stats(4, 0, 500_000_000)},
                {"graph_name": "GL02", "stats": make_stats(7, 2, 300_000_000)},
            ],
            "multi-ok",
        )
        self.assertEqual(metadata["evaluator_count"], 18)
        self.assertAlmostEqual(metadata["generation_total_seconds"], 4.0)
        self.assertAlmostEqual(metadata["generation_evaluator_spenso_seconds"], 1.0)

        with self.assertRaisesRegex(ValueError, "requested graph"):
            run_with_reports(
                [
                    {"graph_name": "GL04", "stats": make_stats(7, 1, 0)},
                    {"graph_name": "GL16", "stats": make_stats(4, 1, 0)},
                ],
                "multi-missing",
            )

        with self.assertRaisesRegex(ValueError, "requested graph"):
            run_with_reports(
                [
                    {"graph_name": "GL04", "stats": make_stats(7, 1, 0)},
                    {"graph_name": "GL04", "stats": make_stats(4, 1, 0)},
                    {"graph_name": "GL02", "stats": make_stats(7, 1, 0)},
                ],
                "multi-duplicate",
            )

        with self.assertRaisesRegex(ValueError, "did not build any evaluators"):
            run_with_reports(
                [
                    {"graph_name": "GL04", "stats": make_stats(7, 1, 0)},
                    {"graph_name": "GL16", "stats": make_stats(0, 1, 0)},
                    {"graph_name": "GL02", "stats": make_stats(7, 1, 0)},
                ],
                "multi-zero-eval",
            )


if __name__ == "__main__":
    unittest.main()
