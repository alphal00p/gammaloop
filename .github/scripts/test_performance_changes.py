import unittest
from pathlib import Path

from performance_changes import NOTEBOOK_INPUTS, matches_path, requires_measurement

REPOSITORY = Path(__file__).resolve().parents[2]


def _extract_yaml_list(path, key):
    patterns = []
    indent = None
    for raw in path.read_text().splitlines():
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            continue
        current = len(raw) - len(raw.lstrip(" "))
        if indent is not None:
            if current <= indent:
                break
            if stripped.startswith("- "):
                patterns.append(stripped[2:].strip().strip("'\""))
        elif stripped == f"{key}:":
            indent = current
    return patterns


class PerformanceChangesTests(unittest.TestCase):
    def test_notebook_gate_selects_examples_runtime_and_measurement_tools(self):
        for path in (
            "examples/notebooks/feynkit/08_numerical_cff_ltd_marimo.py",
            "crates/linnet-py/examples/rendering_api.py",
            "docs/api/python/spynso3.pyi",
            "examples/notebooks/symbolica-host/src/lib.rs",
            "crates/spenso/src/network.rs",
            "crates/linnest/src/svg/interactive.js",
            "crates/feynkit-model/data/sm.json.zlib",
            "vendor/clarabel/src/solver/mod.rs",
            ".github/scripts/notebook_cell_gate.py",
            "scripts/measure-notebook-cells.py",
            "scripts/test_measure_notebook_cells.py",
            "nix/documentation.nix",
            "crates/spynso3/tests/fixtures/network.json",
        ):
            with self.subTest(path=path):
                self.assertTrue(requires_measurement([path], NOTEBOOK_INPUTS))
        self.assertFalse(
            requires_measurement(["examples/notebooks/spenso_api_tour.py"])
        )
        self.assertFalse(
            requires_measurement(["docs/architecture/ci.typ"], NOTEBOOK_INPUTS)
        )

    def test_documentation_and_test_only_changes_skip_measurements(self):
        self.assertFalse(
            requires_measurement(
                [
                    "docs/architecture/ci.typ",
                    "CONTRIBUTING.typ",
                    "README.md",
                    "tests/tests/test_runs.rs",
                    ".github/scripts/test_performance_gate.py",
                    ".github/workflows/docs-pages.yml",
                    "nix-ci.nix",
                    "nix/documentation.nix",
                    "crates/alphal00p-docs-builder/src/lib.rs",
                    "crates/gammalooprs/src/uv/approx/direct_3d/soft_tests.rs",
                    "crates/gammalooprs/src/graph/parse/finalized_reference.json",
                    "crates/gammalooprs/src/graph/snapshots/test.snap",
                    "crates/spenso/src/iterators/tests/example.rs",
                    "crates/example/fixtures/Cargo.toml",
                ]
            )
        )

    def test_notebook_gate_ignores_docs_prose_and_unit_test_sources(self):
        self.assertFalse(
            requires_measurement(
                [
                    "tests/resources/model.json",
                    "crates/alphal00p-docs-builder/src/lib.rs",
                    "crates/gammalooprs/src/uv/approx/direct_3d/soft_tests.rs",
                    "crates/gammalooprs/src/graph/parse/finalized_reference.json",
                    "crates/spenso/src/iterators/tests/example.rs",
                ],
                NOTEBOOK_INPUTS,
            )
        )

    def test_production_build_and_benchmark_changes_require_measurements(self):
        for path in [
            "Cargo.lock",
            "Cargo.toml",
            "build.rs",
            "rust-toolchain.toml",
            "crates/gammalooprs/src/integrands/evaluation.rs",
            "crates/spenso/src/network/graph.rs",
            "crates/spenso/Cargo.toml",
            "tests/Cargo.toml",
            "crates/vakint/form_src/vakint.frm",
            "crates/vakint/templates/integral.py",
            "crates/gammalooprs/assets/input.json",
            "crates/feynkit-model/data/sm.json.zlib",
            "vendor/clarabel/src/solver/mod.rs",
            ".github/scripts/performance_summary.py",
            "assets/models/sm-default.json",
            ".cargo/config.toml",
            "flake.lock",
            "nix/rust-workspace.nix",
            "nix/ci-workspace-graph.json",
            "benchmarks/performance/suite.toml",
            "benchmarks/performance/scalar.toml",
            "benchmarks/performance/idenso_sample.rs",
            "benchmarks/performance/idenso_sample.nix",
            "benchmarks/performance/spenso_sample.rs",
            "benchmarks/performance/spenso_sample.nix",
            "benchmarks/performance/gg-hhh-gl15.toml",
            "benchmarks/performance/scalar-3l-gl04-q1-squared.dot",
            ".github/scripts/performance_changes.py",
            ".github/workflows/nixci-readiness.yml",
        ]:
            with self.subTest(path=path):
                self.assertTrue(requires_measurement([path]))

    def test_mixed_changes_and_empty_diff(self):
        self.assertTrue(requires_measurement(["README.md", "crates/idenso/src/lib.rs"]))
        self.assertFalse(requires_measurement([]))

    def test_main_workflow_paths_ignore_skip_docs_without_hiding_measured_inputs(self):
        workflows = REPOSITORY / ".github/workflows"
        perf_ignore = _extract_yaml_list(
            workflows / "performance-main.yml", "paths-ignore"
        )
        wasm_ignore = _extract_yaml_list(
            workflows / "linnet-py-wasm.yml", "paths-ignore"
        )
        nix_ignore = _extract_yaml_list(workflows / "nix.yml", "paths-ignore")
        ci_rust = _extract_yaml_list(workflows / "continuous-integration.yml", "rust")
        self.assertTrue(perf_ignore)
        self.assertTrue(wasm_ignore)
        self.assertTrue(nix_ignore)
        self.assertTrue(ci_rust)

        docs_only = [
            "AGENTS.md",
            "CONTRIBUTING.typ",
            "README.md",
            "docs/architecture/ci.typ",
            "docs/assets/spensologo.svg",
            "docs/portal/index.typ",
            "docs/portal.toml",
            "docs/products/gammaloop/content/index.typ",
            "docs/developers.toml",
            "docs/examples.toml",
            "docs/README.md",
            "docs/api/generated/gammaloop-reference.json",
            "docs/api/python/README.md",
        ]
        for path in docs_only:
            with self.subTest(docs_only=path):
                self.assertTrue(
                    any(matches_path(path, pattern) for pattern in perf_ignore),
                    f"performance-main.yml should ignore {path}",
                )
                self.assertTrue(
                    any(matches_path(path, pattern) for pattern in wasm_ignore),
                    f"linnet-py-wasm.yml should ignore {path}",
                )
                self.assertTrue(
                    any(matches_path(path, pattern) for pattern in nix_ignore),
                    f"nix.yml should ignore {path}",
                )
                self.assertFalse(
                    any(matches_path(path, pattern) for pattern in ci_rust),
                    f"continuous-integration.yml rust filter should not match {path}",
                )

        must_run = [
            "Cargo.toml",
            "crates/idenso/src/lib.rs",
            "docs/api/python/spynso3.pyi",
            "examples/notebooks/symbolica-host/src/lib.rs",
        ]
        for path in must_run:
            with self.subTest(must_run=path):
                self.assertFalse(
                    any(matches_path(path, pattern) for pattern in perf_ignore),
                    f"performance-main.yml must not ignore {path}",
                )
                self.assertFalse(
                    any(matches_path(path, pattern) for pattern in nix_ignore),
                    f"nix.yml must not ignore {path}",
                )
                self.assertTrue(
                    any(matches_path(path, pattern) for pattern in ci_rust),
                    f"continuous-integration.yml rust filter must match {path}",
                )

        # Every path ignored by performance-main.yml must also be skipped by performance_changes.py.
        for pattern in perf_ignore:
            sample = pattern.replace("/**", "/sample.txt").replace("*", "sample")
            with self.subTest(perf_ignore=pattern):
                self.assertFalse(requires_measurement([sample]))
                self.assertFalse(requires_measurement([sample], NOTEBOOK_INPUTS))


if __name__ == "__main__":
    unittest.main()
