"""Select code changes that need a fresh performance comparison."""

import argparse
import fnmatch
import os
import re
import subprocess
import tomllib
from pathlib import Path

OWN_TEST_SOURCES = tuple(
    path
    for paths in tomllib.loads(
        (Path(__file__).resolve().parents[2] / "nix/own-test-sources.toml").read_text()
    ).values()
    for path in paths
)

# Only the explicit ** component matches across directories.
SHARED_INPUTS = (
    "Cargo.toml",
    "Cargo.lock",
    "build.rs",
    "rust-toolchain*",
    ".cargo/**",
    "crates/*/**/*.rs",
    "crates/*/Cargo.toml",
    "crates/*/form_src/**",
    "crates/*/data/**",
    "crates/*/templates/**",
    "crates/*/assets/**",
    "assets/**",
    "vendor/**",
    "flake.nix",
    "flake.lock",
    "nix/**",
    ".github/scripts/performance_changes.py",
    ".github/workflows/performance-main.yml",
    ".github/workflows/nixci-readiness.yml",
)
CLI_INPUTS = SHARED_INPUTS + (
    "tests/Cargo.toml",
    "benchmarks/performance/**",
    ".github/scripts/run_performance.py",
    ".github/scripts/performance_metadata.py",
    ".github/scripts/performance_summary.py",
    ".github/workflows/performance.yml",
)
NOTEBOOK_INPUTS = SHARED_INPUTS + (
    "examples/**/*.py",
    "examples/notebooks/**",
    "crates/*/examples/**",
    "crates/*/**/*.py",
    "crates/*/src/**",
    "crates/*/tests/fixtures/**",
    "crates/linnet-render-py/**",
    "crates/*/typst/**",
    "docs/api/python/spynso3.pyi",
    "benchmarks/performance/gammabench.rev",
    "scripts/measure-notebook-cells.py",
    "scripts/test_measure_notebook_cells.py",
    ".github/scripts/notebook_cell_gate.py",
    ".github/actions/nix-ci-cache/**",
    ".github/workflows/notebook-performance.yml",
)


def matches_path(path, pattern):
    parts = path.split("/")
    components = pattern.split("/")
    if "**" in components:
        index = components.index("**")
        prefix, suffix = components[:index], components[index + 1 :]
        if len(parts) < len(prefix) + len(suffix):
            return False
        return all(
            fnmatch.fnmatchcase(part, glob) for part, glob in zip(parts, prefix)
        ) and all(
            fnmatch.fnmatchcase(part, glob)
            for part, glob in zip(reversed(parts), reversed(suffix))
        )
    return len(parts) == len(components) and all(
        fnmatch.fnmatchcase(part, glob) for part, glob in zip(parts, components)
    )


def requires_measurement(paths, patterns=CLI_INPUTS):
    for path in paths:
        if patterns == CLI_INPUTS and path == "nix/documentation.nix":
            continue
        if path.startswith("crates/alphal00p-docs-"):
            continue
        if any(
            path == root or path.startswith(root + "/") for root in OWN_TEST_SOURCES
        ):
            continue
        if any(matches_path(path, pattern) for pattern in patterns):
            return True
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline")
    parser.add_argument("candidate")
    args = parser.parse_args()
    if any(not re.fullmatch(r"[0-9a-f]{40}", rev) for rev in vars(args).values()):
        parser.error("Use pinned complete commit hashes")
    paths = (
        subprocess.run(
            [
                "git",
                "diff",
                "--name-only",
                "--no-renames",
                "-z",
                args.baseline,
                args.candidate,
            ],
            check=True,
            capture_output=True,
        )
        .stdout.decode()
        .split("\0")
    )
    required = str(requires_measurement(paths)).lower()
    notebooks = str(requires_measurement(paths, NOTEBOOK_INPUTS)).lower()
    with open(os.environ["GITHUB_OUTPUT"], "a") as output:
        output.write(f"run-performance={required}\n")
        output.write(f"run-notebooks={notebooks}\n")
    print(f"Fresh performance comparison required: {required}")
    print(f"Notebook cell comparison required: {notebooks}")


if __name__ == "__main__":
    main()
