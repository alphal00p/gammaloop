import io
import json
import shutil
import stat
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path, PurePosixPath
from unittest import mock

import typst_packages
from typst_packages import (
    ALREADY_PUBLISHED,
    BLOCKED,
    PACKAGES,
    READY,
    TypstPackageError,
    find,
)

ROOT = Path(__file__).resolve().parents[2]
WASM = typst_packages.WASM_MAGIC + b"\x01\x00\x00\x00"
KURVST, LINNEST, TYDENSO = (find(name) for name in ("kurvst", "linnest", "tydenso"))
CURVE = LINNEST.workspace_imports[0]


class TypstFixture:
    """A repository root holding a valid copy of every registered Typst package."""

    def __init__(self, root: Path, version: str = "0.1.0"):
        self.root = root
        for package in PACKAGES:
            self.package(package, version)

    def write(self, path, content) -> Path:
        target = self.root / path
        target.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(content, bytes):
            target.write_bytes(content)
        else:
            target.write_text(content)
        return target

    def cargo_version(self, package, version: str) -> None:
        table = ".".join(package.version_key[:-1])
        name = f'name = "{package.name}"\n' if table == "package" else ""
        self.write(
            package.version_manifest, f'[{table}]\n{name}version = "{version}"\n'
        )

    def manifest(self, package, version: str, **fields) -> None:
        values = {
            "name": f'"{package.name}"',
            "version": f'"{version}"',
            "entrypoint": '"src/lib.typ"',
            "compiler": '"0.15.0"',
            "authors": '["GammaLoop contributors"]',
            "license": '"MIT"',
            "description": f'"The {package.name} fixture."',
            "repository": '"https://example.test/gammaloop"',
            "exclude": '["docs", "examples"]',
        }
        values.update(fields)
        lines = ["# A fixture manifest.", "[package]"]
        lines += [f"{key} = {value}" for key, value in values.items() if value]
        lines += ["", "[tool.fixture]", 'version = "9.9.9"', ""]
        self.write(package.manifest_path, "\n".join(lines))

    def package(self, package, version: str) -> None:
        self.cargo_version(package, version)
        self.manifest(package, version)
        files = {
            "LICENSE": "MIT License\n",
            "README.md": f"# {package.name}\n",
            "src/lib.typ": "#let answer = 42\n",
            "docs/manual.typ": "= Manual\n",
            "examples/basic.typ": '#import "../src/lib.typ": *\n',
            "tests/case.typ": "#assert(true)\n",
            "benches/run.sh": "exit 0\n",
        }
        for name, content in files.items():
            self.write(package.source / name, content)
        for name in package.plugins:
            content = WASM if name.endswith(".wasm") else b"compressed"
            self.write(package.source / name, content)
        for item in package.workspace_imports:
            self.write(
                package.source / item.file,
                f"{item.line(item.target)}\n#let extra = 1\n",
            )


class FixtureTestCase(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.temporary = Path(directory.name)
        self.root = self.temporary / "source"
        self.fixture = TypstFixture(self.root)

    def assertInvalid(self, package, message):
        with self.assertRaisesRegex(TypstPackageError, message):
            package.validate(self.root)


class RegistryTests(unittest.TestCase):
    def test_lists_packages_after_the_packages_they_import(self):
        seen = set()
        for package in PACKAGES:
            for item in package.workspace_imports:
                self.assertIn(item.package, seen)
            seen.add(package.name)

    def test_release_selections(self):
        for crate, checked, submitted in [
            (None, ["kurvst", "linnest", "tydenso"], ["kurvst", "linnest", "tydenso"]),
            ("kurvst", ["kurvst"], ["kurvst"]),
            # Linnest imports Kurvst, so a Linnest release checks both.
            ("linnest", ["kurvst", "linnest"], ["linnest"]),
            ("clinnet", ["kurvst", "linnest"], []),
            ("gammaloop-api", ["kurvst", "linnest"], []),
            ("spenso", [], []),
        ]:
            with self.subTest(crate=crate):
                names = lambda packages: [package.name for package in packages]
                self.assertEqual(names(typst_packages.checked_by(crate)), checked)
                self.assertEqual(names(typst_packages.submitted_by(crate)), submitted)

    def test_selects_known_packages_in_registry_order(self):
        self.assertEqual(
            typst_packages.select(["tydenso", "kurvst", "kurvst"]), (KURVST, TYDENSO)
        )
        with self.assertRaisesRegex(TypstPackageError, "unknown Typst package 'x'"):
            typst_packages.select(["x"])

    def test_the_repository_packages_are_valid_and_in_sync(self):
        for package in PACKAGES:
            with self.subTest(package=package.name):
                package.validate(ROOT)


class ValidateTests(FixtureTestCase):
    def test_accepts_valid_packages(self):
        for package in PACKAGES:
            package.validate(self.root)

    def test_rejects_a_version_other_than_cargo(self):
        self.fixture.cargo_version(KURVST, "0.2.0")
        self.assertInvalid(
            KURVST,
            "typst.toml has version 0.1.0, but crates/kurvst/Cargo.toml has 0.2.0; "
            "run typst_packages.py sync-versions",
        )
        self.fixture.cargo_version(TYDENSO, "0.2.0")
        self.assertInvalid(TYDENSO, "tydenso/Cargo.toml has 0.2.0")

    def test_rejects_unstable_versions_and_other_names(self):
        self.fixture.manifest(KURVST, "0.1.0-rc.1")
        self.assertInvalid(KURVST, "stable SemVer version, found '0.1.0-rc.1'")
        self.fixture.manifest(KURVST, "0.1.0", name='"curves"')
        self.assertInvalid(KURVST, "must name the package 'kurvst', found 'curves'")

    def test_requires_the_submission_fields(self):
        for field in typst_packages.REQUIRED_FIELDS:
            for value in ["", '""', '"  "']:
                with self.subTest(field=field, value=value):
                    self.fixture.manifest(KURVST, "0.1.0", **{field: value})
                    expected = "list of authors" if field == "authors" else field
                    self.assertInvalid(KURVST, f"must set a non-empty {expected}")
        for authors in ["[]", '[""]', '"GammaLoop contributors"']:
            with self.subTest(authors=authors):
                self.fixture.manifest(KURVST, "0.1.0", authors=authors)
                self.assertInvalid(KURVST, "must set a non-empty list of authors")

    def test_requires_the_package_files_in_the_bundle(self):
        for name, role in [
            ("src/lib.typ", "entrypoint"),
            ("LICENSE", "LICENSE"),
            ("README.md", "README.md"),
            ("kurvst.wasm", "plugin"),
        ]:
            with self.subTest(name=name):
                fixture = TypstFixture(self.temporary / name.replace("/", "-"))
                (fixture.root / KURVST.source / name).unlink()
                with self.assertRaisesRegex(
                    TypstPackageError, f"kurvst has no {role} {name}"
                ):
                    KURVST.validate(fixture.root)
        self.fixture.manifest(KURVST, "0.1.0", exclude='["docs", "LICENSE"]')
        self.assertInvalid(KURVST, "must not exclude its LICENSE LICENSE")
        self.fixture.manifest(KURVST, "0.1.0", exclude='["*.wasm"]')
        self.assertInvalid(KURVST, "must not exclude its plugin kurvst.wasm")
        self.fixture.manifest(KURVST, "0.1.0", exclude='["!docs"]')
        self.assertInvalid(KURVST, "unsupported exclude pattern '!docs'")

    def test_checks_plugin_assets(self):
        self.fixture.write(KURVST.source / "kurvst.wasm", b"")
        self.assertInvalid(KURVST, "kurvst.wasm is empty")
        self.fixture.write(KURVST.source / "kurvst.wasm", b"\x7fELF....")
        self.assertInvalid(KURVST, "kurvst.wasm is not a WebAssembly module")
        # A compressed plugin carries no WebAssembly header of its own.
        self.fixture.write(TYDENSO.source / "tydenso.wasm.zlib", b"x\x9c")
        TYDENSO.validate(self.root)
        self.fixture.write(LINNEST.source / "ec-layout.wasm", WASM + bytes(64))
        with mock.patch.object(typst_packages, "PLUGIN_LIMIT", 64):
            self.assertInvalid(
                LINNEST, "ec-layout.wasm is 0.0 MiB; every Typst plugin asset must"
            )

    def test_requires_the_exact_sibling_import(self):
        path = LINNEST.source / CURVE.file
        for content in [
            '#import "../../kurvst/typst/src/lib.typ": *\n',
            '#import "@preview/kurvst:0.1.0": *\n',
            f"{CURVE.line(CURVE.target)}\n{CURVE.line(CURVE.target)}\n",
        ]:
            with self.subTest(content=content):
                self.fixture.write(path, content)
                self.assertInvalid(
                    LINNEST,
                    "src/curve.typ must import kurvst exactly once as "
                    "'#import \"../../../kurvst/typst/src/lib.typ\": \\*'",
                )
        (self.root / path).unlink()
        self.assertInvalid(LINNEST, "linnest has no src/curve.typ")

    def test_checks_the_bundle_and_archive_sizes(self):
        self.fixture.write(KURVST.source / "docs/manual.pdf", bytes(1000))
        files = KURVST.files(self.root / KURVST.source, KURVST.manifest(self.root))
        bundle = sum(file.size for file in files if not file.excluded)
        archive = sum(file.size for file in files)
        # The excluded documentation counts towards the archive only, and the
        # unpublished tests and benchmarks towards neither.
        self.assertEqual(
            [file.path.as_posix() for file in files if file.excluded],
            ["docs/manual.pdf", "docs/manual.typ", "examples/basic.typ"],
        )
        self.assertFalse({"benches", "tests"} & {file.path.parts[0] for file in files})
        with mock.patch.multiple(
            typst_packages, BUNDLE_LIMIT=bundle + 1, ARCHIVE_LIMIT=archive + 1
        ):
            KURVST.validate(self.root)
        with mock.patch.object(typst_packages, "BUNDLE_LIMIT", bundle):
            self.assertInvalid(
                KURVST, "kurvst bundle is 0.0 MiB; Typst Universe accepts less than"
            )
        with mock.patch.object(typst_packages, "ARCHIVE_LIMIT", archive):
            self.assertInvalid(KURVST, "kurvst archive is 0.0 MiB")


class ExcludeTests(unittest.TestCase):
    def test_follows_gitignore_semantics(self):
        excluded = typst_packages._excluded
        for path, patterns, expected in [
            ("docs/manual.pdf", ["docs"], True),
            ("src/docs/a.typ", ["docs"], True),
            ("src/docs/a.typ", ["/docs"], False),
            ("docs/a.typ", ["/docs"], True),
            ("manual.pdf", ["manual.pdf"], True),
            ("sub/manual.pdf", ["*.pdf"], True),
            ("examples", ["examples/"], False),
            ("examples/a.typ", ["examples/"], True),
            ("src/lib.typ", ["src/lib.typ"], True),
            ("other/src/lib.typ", ["src/lib.typ"], False),
            ("src/lib.typ", ["docs", "examples"], False),
        ]:
            with self.subTest(path=path, patterns=patterns):
                self.assertEqual(excluded(PurePosixPath(path), patterns), expected)


class SyncVersionTests(FixtureTestCase):
    def test_updates_only_the_package_version(self):
        self.fixture.cargo_version(KURVST, "0.2.0")
        self.fixture.cargo_version(TYDENSO, "1.0.0")
        path = self.root / KURVST.manifest_path
        before = path.read_text()
        path.write_text(
            before.replace('version = "0.1.0"', 'version = "0.1.0"  # sync')
        )
        self.assertTrue(KURVST.sync_version(self.root))
        self.assertEqual(
            path.read_text(),
            before.replace('version = "0.1.0"', 'version = "0.2.0"  # sync'),
        )
        self.assertIn('[tool.fixture]\nversion = "9.9.9"', path.read_text())
        self.assertFalse(KURVST.sync_version(self.root))
        self.assertTrue(TYDENSO.sync_version(self.root))
        self.assertEqual(TYDENSO.version(self.root), "1.0.0")
        self.assertFalse(LINNEST.sync_version(self.root))

    def test_requires_one_package_version(self):
        path = self.root / KURVST.manifest_path
        path.write_text(path.read_text().replace('version = "0.1.0"\n', "", 1))
        with self.assertRaisesRegex(
            TypstPackageError, "must set version exactly once in \\[package\\]"
        ):
            KURVST.sync_version(self.root)

    def test_reads_tables_of_arrays(self):
        path = self.root / KURVST.manifest_path
        path.write_text(path.read_text() + '[[tool.list]]\nversion = "1.0.0"\n')
        self.fixture.cargo_version(KURVST, "0.3.0")
        self.assertTrue(KURVST.sync_version(self.root))
        self.assertIn('[[tool.list]]\nversion = "1.0.0"', path.read_text())

    def test_command_prints_changed_manifests(self):
        self.fixture.cargo_version(LINNEST, "0.2.0")
        code, output, _ = run_main("sync-versions", "--root", str(self.root))
        self.assertEqual((code, output), (0, f"{LINNEST.manifest_path}\n"))
        code, output, _ = run_main("sync-versions", "--root", str(self.root))
        self.assertEqual((code, output), (0, ""))
        LINNEST.validate(self.root)


class StageTests(FixtureTestCase):
    def stage(self, namespace, packages=PACKAGES, versions=None):
        output = self.temporary / "packages"
        return typst_packages.stage(
            self.root, packages, output, namespace, versions or {}
        )

    def test_writes_each_namespace_layout(self):
        for namespace in typst_packages.NAMESPACES:
            with self.subTest(namespace=namespace):
                staged = self.stage(namespace)
                output = self.temporary / "packages" / namespace
                self.assertEqual(
                    staged,
                    [
                        output / name / "0.1.0"
                        for name in ("kurvst", "linnest", "tydenso")
                    ],
                )
                curve = (output / "linnest/0.1.0" / CURVE.file).read_text()
                self.assertEqual(
                    curve, f'#import "@{namespace}/kurvst:0.1.0": *\n#let extra = 1\n'
                )

    def test_keeps_documentation_and_drops_development_files(self):
        self.fixture.write(KURVST.source / ".git/config", "[core]\n")
        (destination,) = self.stage("preview", [KURVST])
        self.assertEqual(
            sorted(
                path.relative_to(destination).as_posix()
                for path in destination.rglob("*")
                if path.is_file()
            ),
            [
                "LICENSE",
                "README.md",
                "docs/manual.typ",
                "examples/basic.typ",
                "kurvst.wasm",
                "src/lib.typ",
                "typst.toml",
            ],
        )
        self.assertEqual(
            (destination / "typst.toml").read_text(),
            (self.root / KURVST.manifest_path).read_text(),
        )

    def test_overrides_the_imported_kurvst_version(self):
        (destination,) = self.stage("preview", [LINNEST], {"kurvst": "0.0.9"})
        self.assertTrue(
            (destination / CURVE.file)
            .read_text()
            .startswith('#import "@preview/kurvst:0.0.9": *\n')
        )
        with self.assertRaisesRegex(TypstPackageError, "found 'latest'"):
            self.stage("local", [LINNEST], {"kurvst": "latest"})

    def test_refuses_invalid_packages_and_existing_output(self):
        self.fixture.cargo_version(LINNEST, "0.2.0")
        with self.assertRaisesRegex(TypstPackageError, "run typst_packages.py"):
            self.stage("local", [LINNEST])
        self.assertFalse((self.temporary / "packages").exists())
        self.stage("local", [KURVST])
        with self.assertRaisesRegex(TypstPackageError, "already exists"):
            self.stage("local", [KURVST])

    def test_checks_the_staged_size(self):
        with (
            mock.patch.object(typst_packages.TypstPackage, "validate"),
            mock.patch.object(typst_packages, "BUNDLE_LIMIT", 10),
            self.assertRaisesRegex(TypstPackageError, "kurvst bundle is"),
        ):
            self.stage("local", [KURVST])

    def test_command_prints_staged_directories(self):
        output = self.temporary / "out"
        code, stdout, _ = run_main(
            "stage",
            "--root",
            str(self.root),
            "--namespace",
            "local",
            "--output",
            str(output),
            "--kurvst-version",
            "0.0.8",
            "linnest",
        )
        self.assertEqual((code, stdout), (0, f"{output / 'local/linnest/0.1.0'}\n"))
        self.assertIn(
            "@local/kurvst:0.0.8",
            (output / "local/linnest/0.1.0/src/curve.typ").read_text(),
        )
        code, _, stderr = run_main(
            "stage", "--namespace", "local", "--output", str(output)
        )
        self.assertEqual(code, 1)
        self.assertIn("name the packages or pass --all", stderr)


class RewriteImportsTests(FixtureTestCase):
    def test_rewrites_a_complete_copy_in_place(self):
        mirror = self.temporary / "mirror"
        shutil.copytree(self.root / LINNEST.source, mirror)
        code, _, _ = run_main(
            "rewrite-imports",
            "--root",
            str(self.root),
            "--package",
            "linnest",
            "--namespace",
            "local",
            "--directory",
            str(mirror),
        )
        self.assertEqual(code, 0)
        self.assertEqual(
            (mirror / CURVE.file).read_text(),
            '#import "@local/kurvst:0.1.0": *\n#let extra = 1\n',
        )
        # Development files stay in a mirror.
        self.assertTrue((mirror / "tests/case.typ").is_file())
        code, _, stderr = run_main(
            "rewrite-imports",
            "--root",
            str(self.root),
            "--package",
            "linnest",
            "--namespace",
            "local",
            "--directory",
            str(mirror),
        )
        self.assertEqual(code, 1)
        self.assertIn("must contain the line", stderr)

    def test_packages_without_sibling_imports_are_unchanged(self):
        before = (self.root / KURVST.source / "src/lib.typ").read_text()
        KURVST.rewrite_imports(self.root, self.root / KURVST.source, "preview", {})
        self.assertEqual(
            (self.root / KURVST.source / "src/lib.typ").read_text(), before
        )


class SmokeTests(FixtureTestCase):
    def fake_typst(self, exit_code: int) -> Path:
        """A Typst stand-in that records its arguments and the compiled document."""
        script = self.temporary / f"typst-{exit_code}"
        script.write_text(
            f"#!{sys.executable}\n"
            "import json, pathlib, sys\n"
            "log = pathlib.Path(__file__).with_suffix('.log')\n"
            "document = pathlib.Path(sys.argv[-2]).read_text()\n"
            "with log.open('a') as out:\n"
            "    out.write(json.dumps([sys.argv[1:], document]) + '\\n')\n"
            "print('error: plugin failed', file=sys.stderr)\n"
            f"sys.exit({exit_code})\n"
        )
        script.chmod(script.stat().st_mode | stat.S_IXUSR)
        return script

    def calls(self, script: Path):
        return [
            json.loads(line)
            for line in script.with_suffix(".log").read_text().splitlines()
        ]

    def test_compiles_a_document_per_package(self):
        typst = self.fake_typst(0)
        typst_packages.smoke_test(
            self.root,
            [KURVST, LINNEST],
            "preview",
            self.temporary / "packages",
            str(typst),
        )
        calls = self.calls(typst)
        self.assertEqual(len(calls), 2)
        arguments, document = calls[1]
        self.assertEqual(
            arguments[:3],
            ["compile", "--package-path", str((self.temporary / "packages").resolve())],
        )
        self.assertTrue(arguments[-2].endswith("linnest.typ"))
        self.assertEqual(
            document,
            '#import "@preview/linnest:0.1.0" as linnest\n' + LINNEST.smoke,
        )

    def test_reports_compiler_errors(self):
        with self.assertRaisesRegex(
            TypstPackageError, "@local/tydenso smoke test failed:\nerror: plugin failed"
        ):
            typst_packages.smoke_test(
                self.root, [TYDENSO], "local", self.temporary, str(self.fake_typst(1))
            )


class UniversePlanTests(FixtureTestCase):
    def setUp(self):
        super().setUp()
        self.universe = self.temporary / "universe"
        (self.universe / "packages/preview").mkdir(parents=True)

    def plan(self, packages=PACKAGES, versions=None):
        return typst_packages.universe_plan(
            self.root,
            packages,
            self.universe,
            versions or {},
            "https://example.test/gammaloop/tree/abc123",
        )

    def publish(self, package, version="0.1.0", versions=None):
        """Place a package version in the typst/packages checkout, as merged."""
        with tempfile.TemporaryDirectory() as directory:
            typst_packages.stage(
                self.root, [package], Path(directory), "preview", versions or {}
            )
            shutil.copytree(
                Path(directory) / "preview" / package.name / "0.1.0",
                self.universe / "packages/preview" / package.name / version,
            )

    def test_stages_ready_packages_and_blocks_dependants_of_new_ones(self):
        plan = self.plan()
        self.assertEqual(
            [(entry["name"], entry["status"]) for entry in plan],
            [("kurvst", READY), ("linnest", BLOCKED), ("tydenso", READY)],
        )
        kurvst = plan[0]
        self.assertEqual(kurvst["path"], "packages/preview/kurvst/0.1.0")
        self.assertEqual(kurvst["branch"], "gammaloop-release/kurvst-0.1.0")
        self.assertEqual(kurvst["title"], "kurvst:0.1.0")
        self.assertTrue(kurvst["draft"])
        self.assertIn("Description: The kurvst fixture.", kurvst["body"])
        self.assertIn(
            "[`crates/kurvst/typst`](https://example.test/gammaloop/tree/abc123/crates/kurvst/typst)",
            kurvst["body"],
        )
        self.assertIn("- [ ] selected a name", kurvst["body"])
        self.assertTrue((self.universe / kurvst["path"] / "kurvst.wasm").is_file())
        linnest = plan[1]
        self.assertEqual(
            linnest["message"],
            "linnest 0.1.0 imports @preview/kurvst:0.1.0, which typst/packages does "
            "not contain yet (submitted by this run). Once that submission merges, "
            "rerun publish-typst.yml with packages=linnest",
        )
        self.assertNotIn("body", linnest)
        self.assertFalse((self.universe / linnest["path"]).exists())

    def test_blocks_on_a_dependency_that_is_not_submitted(self):
        (linnest,) = self.plan([LINNEST])
        self.assertEqual(linnest["status"], BLOCKED)
        self.assertNotIn("submitted by this run", linnest["message"])

    def test_submits_a_dependant_once_its_dependency_is_published(self):
        self.publish(KURVST)
        (self.universe / "packages/preview/linnest/0.0.1").mkdir(parents=True)
        kurvst, linnest = self.plan([KURVST, LINNEST])
        self.assertEqual(kurvst["status"], ALREADY_PUBLISHED)
        self.assertEqual(linnest["status"], READY)
        # Linnest has earlier versions, so this update is not a draft.
        self.assertFalse(linnest["draft"])
        self.assertNotIn("selected a name", linnest["body"])
        self.assertIn(
            "`src/curve.typ` imports `@preview/kurvst:0.1.0`", linnest["body"]
        )
        self.assertEqual(
            (self.universe / linnest["path"] / CURVE.file).read_text(),
            '#import "@preview/kurvst:0.1.0": *\n#let extra = 1\n',
        )

    def test_a_dependency_override_selects_the_published_version(self):
        self.publish(KURVST, "0.0.9")
        (linnest,) = self.plan([LINNEST], {"kurvst": "0.0.9"})
        self.assertEqual(linnest["status"], READY)
        (linnest,) = self.plan([LINNEST], {"kurvst": "0.0.9"})
        self.assertEqual(linnest["status"], ALREADY_PUBLISHED)

    def test_a_published_version_must_match(self):
        self.publish(KURVST)
        (self.universe / "packages/preview/kurvst/0.1.0/README.md").write_text(
            "changed"
        )
        with self.assertRaisesRegex(
            TypstPackageError,
            "already contains packages/preview/kurvst/0.1.0 with other contents; "
            "advance the kurvst version$",
        ):
            self.plan([KURVST])
        self.publish(LINNEST, versions={"kurvst": "0.0.9"})
        self.publish(KURVST, "0.0.9")
        with self.assertRaisesRegex(
            TypstPackageError, "or pass the dependency version"
        ):
            self.plan([LINNEST])

    def test_command_prints_the_plan(self):
        code, output, _ = run_main(
            "universe-plan",
            "--root",
            str(self.root),
            "--universe-repo",
            str(self.universe),
            "--source-url",
            "https://example.test/tree/abc",
            "--all",
        )
        self.assertEqual(code, 0)
        self.assertEqual(
            [entry["status"] for entry in json.loads(output)], [READY, BLOCKED, READY]
        )


class CommandLineTests(unittest.TestCase):
    def test_validates_the_repository(self):
        code, output, error = run_main("validate", "--root", str(ROOT), "--all")
        self.assertEqual((code, output, error), (0, "", ""))

    def test_lists_packages(self):
        self.assertEqual(run_main("list"), (0, "kurvst\nlinnest\ntydenso\n", ""))

    def test_reports_errors(self):
        code, _, error = run_main("validate", "--all", "kurvst")
        self.assertEqual(code, 1)
        self.assertEqual(
            error, "typst_packages: name the packages or pass --all, but not both\n"
        )
        code, _, error = run_main("validate", "--root", str(ROOT), "kurvst", "typst")
        self.assertEqual(code, 1)
        self.assertIn("unknown Typst package 'typst'", error)


def run_main(*arguments):
    output, error = io.StringIO(), io.StringIO()
    with redirect_stdout(output), redirect_stderr(error):
        code = typst_packages.main(list(arguments))
    return code, output.getvalue(), error.getvalue()


if __name__ == "__main__":
    unittest.main()
