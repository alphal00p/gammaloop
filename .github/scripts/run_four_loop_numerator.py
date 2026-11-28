#!/usr/bin/env python3
"""Native four_loop_numerator samples and the declared six-pair local screen.

Use the shared timing lock at invocation. Scheduling uses gammabench; the CI gate
policy is unchanged. Output validation and hashing follow each timed process.
"""

import argparse
import hashlib
import json
import math
import time
from pathlib import Path

from gammabench import hyperfine
from gammabench.runner import balanced_schedule
from run_performance import run_cli, write_json


def validate_output(path):
    digest = hashlib.sha256()
    count = 0
    with path.open("rb") as stream:
        for line in stream:
            row = json.loads(line)
            if not isinstance(row, dict):
                raise TypeError("Expected a diagram object on every JSONL row")
            digest.update(line)
            count += 1
    if count != 4664:
        raise ValueError(f"Expected 4664 exported diagrams, got {count}")
    return {"rows": count, "ordered_jsonl_sha256": digest.hexdigest()}


def measure(binary, work_dir, deadline, hyperfine_binary):
    work_dir.mkdir(parents=True, exist_ok=False)
    output = work_dir / "diagrams.jsonl"
    command = [str(binary.resolve()), "1", str(output.resolve()), "true"]
    binding = hyperfine.resolve(hyperfine_binary)
    capture = work_dir / "hyperfine.json"
    # Reuse the CLI owner's process groups, deadline, logs and child cleanup.
    run_cli(
        hyperfine.invocation(binding, command, capture),
        work_dir,
        work_dir / "process.log",
        deadline,
    )
    measured = hyperfine.read_measurement(capture, command)
    if measured["returncode"]:
        raise ValueError(f"Workload exited with status {measured['returncode']}")
    oracle = validate_output(output)
    digest = oracle["ordered_jsonl_sha256"]
    return {
        "metrics": {"export_inclusive_seconds": measured["process_wall_ns"] / 1e9},
        # Exact 32-bit limbs remain lossless in the shared numeric gate schema.
        # A future pair must use zero tolerance for this ordered-byte oracle.
        "outputs": {"diagrams": [int(digest[i : i + 8], 16) for i in range(0, 64, 8)]},
        "metadata": {"rows": oracle["rows"]},
    }


def measure_pairs(baseline, candidate, work_dir, hyperfine_binary, oracle, result_path):
    """Run the predeclared six alternating pairs through the native sample owner."""
    work_dir.mkdir(parents=True, exist_ok=False)
    deadline = time.monotonic() + 6000
    report = {"status": "running", "arms": [], "cpu": "unavailable"}
    write_json(result_path, report)
    try:
        # balanced_schedule rotates longer schedules. Three two-round blocks
        # retain this experiment's explicitly alternating AB/BA order.
        for block in range(3):
            for arm in balanced_schedule(["A", "B"], repeats=2, warmups=0):
                pair = 2 * block + arm["repeat"]
                task = arm["task"]
                entry = {"pair": pair, "task": task, "status": "running"}
                report["arms"].append(entry)
                write_json(result_path, report)
                measured = measure(
                    baseline if task == "A" else candidate,
                    work_dir / f"pair-{pair + 1}-{task}",
                    min(deadline, time.monotonic() + 900),
                    hyperfine_binary,
                )
                entry["result"] = measured
                if measured["outputs"] != oracle["outputs"]:
                    raise ValueError(
                        f"Ordered output mismatch in pair {pair + 1} arm {task}"
                    )
                entry["status"] = "passed"
                write_json(result_path, report)
        ratios = []
        for pair in range(6):
            times = {
                arm["task"]: arm["result"]["metrics"]["export_inclusive_seconds"]
                for arm in report["arms"]
                if arm["pair"] == pair
            }
            ratios.append(times["B"] / times["A"])
        report["ratios"] = ratios
        report["geomean"] = math.exp(sum(math.log(ratio) for ratio in ratios) / 6)
        report["wins"] = sum(ratio < 1 for ratio in ratios)
        report["status"] = (
            "passed" if report["geomean"] <= 0.95 and report["wins"] >= 5 else "drop"
        )
    except Exception as error:
        report["status"] = "failed"
        report["error"] = str(error)
        raise
    finally:
        write_json(result_path, report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--oracle", type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--result", required=True, type=Path)
    parser.add_argument("--hyperfine", required=True, type=Path)
    budget = parser.add_mutually_exclusive_group()
    budget.add_argument("--timeout", type=float, default=900)
    budget.add_argument("--deadline", type=float)
    args = parser.parse_args()
    if args.result.exists():
        parser.error("result path must be new; retain previous attempts")
    if not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error("timeout must be positive and finite")
    if args.deadline is not None and not math.isfinite(args.deadline):
        parser.error("deadline must be finite")
    if args.candidate is not None:
        if args.oracle is None:
            parser.error("paired mode requires --oracle")
        measure_pairs(
            args.binary,
            args.candidate,
            args.work_dir.resolve(),
            args.hyperfine,
            json.loads(args.oracle.read_text()),
            args.result,
        )
        return
    try:
        result = measure(
            args.binary,
            args.work_dir.resolve(),
            args.deadline
            if args.deadline is not None
            else time.monotonic() + args.timeout,
            args.hyperfine,
        )
    except Exception as error:
        write_json(args.result, {"status": "failed", "error": str(error)})
        raise
    write_json(args.result, result)


if __name__ == "__main__":
    main()
