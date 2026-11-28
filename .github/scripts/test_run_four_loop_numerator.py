import json
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import run_four_loop_numerator as adapter


class FourLoopAdapterTests(unittest.TestCase):
    def test_pairs_use_alternating_native_arms_and_exact_oracle(self):
        oracle = {"outputs": {"diagrams": [1]}}
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)

            def sample(binary, work, deadline, hyperfine):
                return {
                    "outputs": oracle["outputs"],
                    "metrics": {
                        "export_inclusive_seconds": 100
                        if binary == Path("base")
                        else 90
                    },
                }

            with patch.object(adapter, "measure", side_effect=sample) as measure:
                result = adapter.measure_pairs(
                    Path("base"),
                    Path("candidate"),
                    root / "work",
                    Path("hyperfine"),
                    oracle,
                    root / "result.json",
                )
            self.assertEqual(
                [call.args[0] for call in measure.call_args_list],
                [Path(name) for name in ["base", "candidate", "candidate", "base"] * 3],
            )
            self.assertEqual(result["status"], "passed")
            self.assertEqual(result["wins"], 6)
            self.assertAlmostEqual(result["geomean"], 0.9)

    def test_pairs_retain_failure_and_do_not_continue(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with (
                patch.object(
                    adapter, "measure", side_effect=ValueError("native failed")
                ) as measure,
                self.assertRaisesRegex(ValueError, "native failed"),
            ):
                adapter.measure_pairs(
                    Path("base"),
                    Path("candidate"),
                    root / "work",
                    Path("hyperfine"),
                    {},
                    root / "result.json",
                )
            self.assertEqual(measure.call_count, 1)
            result = json.loads((root / "result.json").read_text())
            self.assertEqual(result["status"], "failed")
            self.assertEqual(len(result["arms"]), 1)

    def test_order_is_part_of_oracle(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "diagrams.jsonl"
            rows = [{"id": index} for index in range(4664)]
            path.write_text("".join(json.dumps(row) + "\n" for row in rows))
            first = adapter.validate_output(path)
            path.write_text("".join(json.dumps(row) + "\n" for row in reversed(rows)))
            self.assertNotEqual(first, adapter.validate_output(path))

    def test_rejects_incomplete_or_malformed_output(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "diagrams.jsonl"
            for value in ("", "{}\n", "[]\n", "broken\n"):
                path.write_text(value)
                with self.assertRaises((ValueError, TypeError)):
                    adapter.validate_output(path)

    def test_uses_shared_process_owner_and_export_contract(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory) / "trial"
            binary = Path(directory) / "binary"
            deadline = time.monotonic() + 10
            with (
                patch.object(adapter, "run_cli") as run,
                patch.object(
                    adapter,
                    "validate_output",
                    return_value={"rows": 4664, "ordered_jsonl_sha256": "01234567" * 8},
                ),
                patch.object(adapter.hyperfine, "resolve", return_value={}),
                patch.object(
                    adapter.hyperfine, "invocation", side_effect=lambda _, cmd, __: cmd
                ),
                patch.object(
                    adapter.hyperfine,
                    "read_measurement",
                    return_value={"returncode": 0, "process_wall_ns": 123},
                ),
            ):
                result = adapter.measure(binary, work, deadline, Path("hyperfine"))
            run.assert_called_once_with(
                [str(binary), "1", str(work / "diagrams.jsonl"), "true"],
                work,
                work / "process.log",
                deadline,
            )
            self.assertGreaterEqual(result["metrics"]["export_inclusive_seconds"], 0)
            self.assertEqual(result["outputs"], {"diagrams": [0x01234567] * 8})
            self.assertEqual(result["metrics"]["export_inclusive_seconds"], 123 / 1e9)
            with self.assertRaises(FileExistsError):
                adapter.measure(binary, work, deadline, Path("hyperfine"))

    def test_failure_propagates_without_validation(self):
        with (
            tempfile.TemporaryDirectory() as directory,
            patch.object(adapter, "run_cli", side_effect=ValueError("failed")),
            patch.object(adapter, "validate_output") as validate,
            patch.object(adapter.hyperfine, "resolve", return_value={}),
            patch.object(adapter.hyperfine, "invocation", return_value=[]),
        ):
            with self.assertRaisesRegex(ValueError, "failed"):
                adapter.measure(
                    Path("binary"), Path(directory) / "trial", 1, Path("hyperfine")
                )
            validate.assert_not_called()

    def test_hyperfine_nonzero_workload_status_rejects_output(self):
        with (
            tempfile.TemporaryDirectory() as directory,
            patch.object(adapter, "run_cli"),
            patch.object(adapter.hyperfine, "resolve", return_value={}),
            patch.object(adapter.hyperfine, "invocation", return_value=[]),
            patch.object(
                adapter.hyperfine,
                "read_measurement",
                return_value={"returncode": 7, "process_wall_ns": 123},
            ),
            patch.object(adapter, "validate_output") as validate,
        ):
            with self.assertRaisesRegex(ValueError, "Workload exited with status 7"):
                adapter.measure(
                    Path("binary"), Path(directory) / "trial", 1, Path("hyperfine")
                )
            validate.assert_not_called()


if __name__ == "__main__":
    unittest.main()
