import unittest

from performance_changes import NOTEBOOK_INPUTS, requires_measurement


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


if __name__ == "__main__":
    unittest.main()
