import hashlib
import io
import json
import re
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
LOCAL_EXAMPLE = TYDENSO.self_imports[0]
COMMIT = "0123456789abcdef0123456789abcdef01234567"


def quickstart(package, version="0.1.0"):
    return f'#import "@preview/{package.name}:{version}": *\n#answer\n'


def readme(package, version="0.1.0", prose=""):
    return f"# {package.name}\n\n```typ\n{quickstart(package, version)}```\n{prose}"


def xmp(*titles):
    items = "".join(
        f'<dc:title><rdf:Alt><rdf:li xml:lang="x-default">{title}</rdf:li></rdf:Alt></dc:title>'
        for title in titles
    )
    return (
        '<x:xmpmeta xmlns:x="adobe:ns:meta/">'
        '<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#">'
        '<rdf:Description xmlns:dc="http://purl.org/dc/elements/1.1/">'
        f"{items}</rdf:Description></rdf:RDF></x:xmpmeta>"
    ).encode()


def pdf_document(body: bytes) -> bytes:
    """Wrap PDF body bytes with a structurally valid header, xref, and trailer."""
    prefix = b"%PDF-1.7\n\xff\n" + body + b"\n"
    xref_offset = len(prefix)
    return (
        prefix
        + b"xref\n0 1\n0000000000 65535 f \ntrailer\n<< /Size 1 >>\n"
        + f"startxref\n{xref_offset}\n%%EOF\n".encode()
    )


def manual_pdf(package, version="0.1.0"):
    """A PDF with the metadata that Typst writes for the package's manual."""
    title = f"{package.name.capitalize()} Manual {version}"
    return pdf_document(xmp(title))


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

    def manual(self, package, version: str) -> None:
        self.write(package.source / package.manual_pdf, manual_pdf(package, version))

    def package(self, package, version: str) -> None:
        self.cargo_version(package, version)
        self.manifest(package, version)
        self.manual(package, version)
        files = {
            "LICENSE": "MIT License\n",
            "README.md": readme(package, version),
            "src/lib.typ": "#let answer = 42\n",
            package.manual: "= Manual\n",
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
        for name in package.self_imports:
            self.write(
                package.source / name,
                f'#import "@local/{package.name}:{version}": *\n#answer\n',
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

    def test_the_kurvst_readme_describes_its_cetz_dependency(self):
        directory = ROOT / KURVST.source
        self.assertIn(
            '#import "@preview/cetz:', (directory / "src/impl.typ").read_text()
        )
        readme = (directory / "README.md").read_text()
        self.assertNotIn("CeTZ is optional", readme)
        self.assertIn("Typst downloads CeTZ automatically", readme)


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
        self.fixture.write(
            KURVST.source / "docs/manual.pdf",
            pdf_document(xmp("Kurvst Manual 0.1.0") + bytes(1000)),
        )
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

    def test_requires_a_manual_compiled_for_the_package_version(self):
        self.fixture.cargo_version(KURVST, "0.1.1")
        KURVST.sync_versions(self.root)
        self.assertInvalid(
            KURVST,
            re.escape(
                "crates/kurvst/typst/docs/manual.pdf has the title "
                "'Kurvst Manual 0.1.0', not 'Kurvst Manual 0.1.1'; run `typst compile "
                "--ignore-system-fonts --font-path docs/assets/fonts "
                "--creation-timestamp 0 --root . "
                "crates/kurvst/typst/docs/manual.typ`"
            ),
        )
        with self.assertRaisesRegex(TypstPackageError, "Kurvst Manual 0.1.0"):
            typst_packages.stage(
                self.root, [KURVST], self.temporary / "packages", "preview", {}
            )
        self.fixture.manual(KURVST, "0.1.1")
        KURVST.validate(self.root)

    def test_requires_one_readable_manual_title(self):
        path = KURVST.source / KURVST.manual_pdf
        valid_title_xmp = xmp("Kurvst Manual 0.1.0")
        for content, message in [
            (valid_title_xmp, "not a valid PDF"),
            (b"%PDF-1.7\n" + valid_title_xmp, "truncated or malformed"),
            (
                b"%PDF-1.7\n" + valid_title_xmp + b"\nstartxref\n99999\n%%EOF\n",
                "out-of-range PDF xref offset",
            ),
            (
                b"%PDF-1.7\n" + valid_title_xmp + b"\nstartxref\n10\n%%EOF\n",
                "no PDF cross-reference",
            ),
            (pdf_document(b""), "must have one title in its XMP metadata"),
            (pdf_document(xmp()), "must have one title in its XMP metadata"),
            (
                pdf_document(xmp("Kurvst Manual 0.1.0", "Other")),
                "must have one title",
            ),
            (
                pdf_document(valid_title_xmp + xmp("Other")),
                "must have one title",
            ),
            (
                pdf_document(xmp("Kurvst & Manual 0.1.0")),
                "cannot read the metadata of",
            ),
            (
                pdf_document(xmp("Kurvst Manual")),
                "has the title 'Kurvst Manual', not",
            ),
        ]:
            with self.subTest(content=content):
                self.fixture.write(path, content)
                self.assertInvalid(KURVST, message)
        for package in PACKAGES:
            for name in (package.manual, package.manual_pdf):
                with self.subTest(package=package.name, name=name):
                    fixture = TypstFixture(
                        self.temporary / f"{package.name}{name.suffix}"
                    )
                    (fixture.root / package.source / name).unlink()
                    with self.assertRaisesRegex(
                        TypstPackageError, f"{package.name} has no manual {name}"
                    ):
                        package.validate(fixture.root)


class ReadmeTests(FixtureTestCase):
    def write(self, prose):
        self.fixture.write(KURVST.source / "README.md", readme(KURVST, prose=prose))

    def test_requires_a_typst_quickstart(self):
        for text in [
            readme(KURVST).replace("```typ", "```sh"),
            readme(KURVST).replace("@preview", "@local"),
            quickstart(KURVST),
            f"<!--\n{readme(KURVST)}-->\n# Kurvst\n",
        ]:
            with self.subTest(text=text):
                self.fixture.write(KURVST.source / "README.md", text)
                self.assertInvalid(
                    KURVST,
                    "README.md must show a Typst code block with "
                    '#import "@preview/kurvst:0.1.0"',
                )

    def test_requires_a_quickstart_that_imports_the_package(self):
        line = '#import "@preview/kurvst:0.1.0": *'
        text = '"text"'
        for code, imports in [
            (f"// {line}", False),
            (f"/* {line} */", False),
            (f"/* outer /* inner */\n{line}\n*/", False),
            (f"/* unterminated\n{line}", False),
            (f"#let x = 1 // {text} {line}", False),
            (f"`{line}`", False),
            (f"````typ\n```\n{line}\n````", False),
            (f'"Example /* {line} */"', False),
            (line, True),
            (f"// A comment.\n{line} // Another.", True),
            (f"/* outer /* inner */ */\n{line}", True),
            (f'#let x = "/* text \\" //"\n{line}', True),
            (f"See https://example.test/*\n{line}", True),
            (f"\\`{line}", True),
        ]:
            with self.subTest(code=code):
                self.assertEqual(line in typst_packages.typst_code(code), imports)
                self.fixture.write(
                    KURVST.source / "README.md", f"`````typ\n{code}\n`````\n"
                )
                if imports:
                    KURVST.validate(self.root)
                else:
                    self.assertInvalid(KURVST, "README.md must show a Typst code block")

    def test_accepts_links_that_the_archive_resolves(self):
        # The manifest excludes docs and examples from the bundle only.
        for name in [
            "docs/showcase.png",
            "manual.pdf",
            "docs/a (b).pdf",
            "docs/a(b(c)).md",
            "docs/a(b.md",
        ]:
            self.fixture.write(KURVST.source / name, b"binary")
        for prose in [
            "![Showcase](docs/showcase.png)",
            '![Showcase](docs/showcase.png "A title")',
            "[`manual.pdf`](manual.pdf), [examples](examples/) and [docs](./docs)",
            "[![Showcase](docs/showcase.png)](manual.pdf#page=2)",
            "[manual](docs/manual.typ?raw=true#usage)",
            "[a](<docs/a (b).pdf>) [b](docs/a%20(b).pdf)",
            "[manual][m]\n\n[m]: manual.pdf",
            "[a](docs/a(b(c)).md) ![b](docs/a\\(b.md 'A title') [c](<docs/a(b.md>)",
            "[m]: docs/a\\(b.md",
            '<a href="manual.pdf"><img alt="x" src="docs/showcase.png"></a>',
            "<a href=manual.pdf><img alt=x src=docs/showcase.png /></a>",
            "<a title='src=missing.png' href = 'manual.pdf'>x</a>",
            "[usage](#usage)",
            "[a](https://example.test/tests/x) [b](http://example.test/../x)",
            "[mail](mailto:someone@example.test)",
        ]:
            with self.subTest(prose=prose):
                self.write(prose)
                KURVST.validate(self.root)

    def test_ignores_links_in_code(self):
        for prose in [
            "```md\n[x](missing.md)\n```",
            "~~~\n```\n[x](missing.md)\n~~~",
            "````md\n```\n[x](missing.md)\n````",
            "- item\n  ```md\n  [x](missing.md)\n  ```",
            "Write `[x](missing.md)` or ``[`x`](missing.md)``.",
        ]:
            with self.subTest(prose=prose):
                self.write(prose)
                KURVST.validate(self.root)
                # The link after the code is still checked.
                self.write(f"{prose}\n\n[y](absent.md)")
                self.assertInvalid(KURVST, "links to 'absent.md'")

    def test_refuses_links_that_the_archive_cannot_resolve(self):
        outside = "which is outside the package"
        missing = "which is missing from the submitted package"
        for prose, link, problem in [
            ("[x](docs/missing.pdf)", "docs/missing.pdf", missing),
            ("![x](Docs/manual.typ)", "Docs/manual.typ", missing),
            ("[x](docs/missing.pdf#page=2)", "docs/missing.pdf#page=2", missing),
            (
                '[x](tests/foo(a(b)).pdf "Some \\"title\\"")',
                "tests/foo(a(b)).pdf",
                "which is in tests/, which is not submitted",
            ),
            (
                "<img src=docs/manual.pdf/>",
                "docs/manual.pdf/",
                "which is not a directory in the submitted package",
            ),
            ("[x]()", "", missing),
            ("[x][m]\n\n[m]: missing.md", "missing.md", missing),
            ('<img src="missing.png">', "missing.png", missing),
            ("<img src='missing.png'>", "missing.png", missing),
            ("<img src=docs/absent.png>", "docs/absent.png", missing),
            ("<IMG\n  alt='a > b'\n  SRC=missing.png/>", "missing.png/", missing),
            ('<a href="LICENSE" src=missing.png>', "missing.png", missing),
            ("<a href=tests/case.typ>test</a>", "tests/case.typ", "which is in tests/"),
            ("[x](docs/a(b).md)", "docs/a(b).md", missing),
            ("[x](docs/a(b(c)d).md)", "docs/a(b(c)d).md", missing),
            ("![x](docs/((a)).png (A title))", "docs/((a)).png", missing),
            ("[x](docs/a\\)b.md)", "docs/a)b.md", missing),
            ("[x](<docs/a(b.md>)", "docs/a(b.md", missing),
            ("[x](tests/a(b(c)).typ)", "tests/a(b(c)).typ", "which is in tests/"),
            ("A stray ` first.\n\n[x](missing.md) `", "missing.md", missing),
            ("[x](tests/case.typ)", "tests/case.typ", "which is in tests/"),
            ("[x](./benches/)", "./benches/", "which is in benches/"),
            ("[x](.git/config)", ".git/config", "which is in .git/"),
            ("[x](../../Cargo.toml)", "../../Cargo.toml", outside),
            ("[x](docs/%2E%2E/../x)", "docs/%2E%2E/../x", outside),
            ("[x](/LICENSE)", "/LICENSE", outside),
            ("[x](//example.test/x)", "//example.test/x", outside),
        ]:
            with self.subTest(prose=prose):
                self.write(prose)
                self.assertInvalid(
                    KURVST, re.escape(f"README.md links to {link!r}, {problem}")
                )


class ExcludeTests(unittest.TestCase):
    def excluded(self, path, patterns):
        parsed = [typst_packages.ExcludePattern.parse(pattern) for pattern in patterns]
        return typst_packages._excluded(PurePosixPath(path), parsed)

    def test_follows_the_typst_universe_bundler(self):
        for path, patterns, expected in [
            ("docs/manual.pdf", ["docs"], True),
            ("src/docs/a.typ", ["docs"], True),
            ("src/docs/a.typ", ["/docs"], False),
            ("docs/a.typ", ["/docs"], True),
            ("manual.pdf", ["manual.pdf"], True),
            ("sub/manual.pdf", ["*.pdf"], True),
            # A trailing slash matches directories, at any depth, only.
            ("examples", ["examples/"], False),
            ("examples/a.typ", ["examples/"], True),
            ("src/examples/a.typ", ["examples/"], True),
            ("src/lib.typ", ["src/lib.typ"], True),
            ("other/src/lib.typ", ["src/lib.typ"], False),
            ("src/lib.typ", ["docs", "examples"], False),
            # The bundler drops a leading ./ before matching.
            ("src/curve.typ", ["./src/curve.typ"], True),
            ("src/curve.typ", ["././src/curve.typ"], True),
            ("docs/a.typ", ["./docs"], True),
            # * and ? stay within one path component; ** spans components.
            ("src/foo.typ", ["src/*.typ"], True),
            ("src/render/figure.typ", ["src/*.typ"], False),
            ("src/render/figure.typ", ["src/**/*.typ"], True),
            ("src/foo.typ", ["src/**/*.typ"], True),
            ("a/src/foo.typ", ["src/**/*.typ"], False),
            ("src/render/figure.typ", ["**/figure.typ"], True),
            ("figure.typ", ["**/figure.typ"], True),
            ("src/render/figure.typ", ["src/**"], True),
            ("src", ["src/**"], False),
            ("src/render/figure.typ", ["**"], True),
            # An excluded directory takes everything in it along.
            ("src/render/figure.typ", ["src/re*"], True),
            ("src/a/b.typ", ["src/a**.typ"], False),
            ("src/abc.typ", ["src/a**.typ"], True),
            ("src/a1.typ", ["src/a?.typ"], True),
            ("src/a/1.typ", ["src/a?1.typ"], False),
            ("src/b.typ", ["src/[ab].typ"], True),
            ("src/c.typ", ["src/[!ab].typ"], True),
            ("src/a.typ", ["src/[!ab].typ"], False),
            ("src/*.typ", ["src/\\*.typ"], True),
            ("src/a.typ", ["src/\\*.typ"], False),
            # The bundler's walk leaves out hidden files and directories.
            (".hidden", [], True),
            ("src/.cache/a.typ", [], True),
            # Unescaped trailing whitespace is dropped, as in a gitignore line.
            ("docs/a.typ", ["docs   "], True),
            ("docs/a.typ", ["docs/ \t"], True),
            ("docs", ["docs/  "], False),
            ("src/lib.typ", ["src/lib.typ  "], True),
            # A backslash-escaped trailing space stays part of the pattern.
            ("docs /a.typ", ["docs\\ "], True),
            ("docs/a.typ", ["docs\\ "], False),
            ("src/a  ", ["src/a \\ "], True),
            ("src/a", ["src/a \\ "], False),
        ]:
            with self.subTest(path=path, patterns=patterns):
                self.assertEqual(self.excluded(path, patterns), expected)

    def test_refuses_patterns_it_cannot_match_like_the_bundler(self):
        for pattern in [
            "!docs",
            "",
            "   ",
            "./",
            "/",
            "src/{a,b}.typ",
            "src/[ab.typ",
            "a\\",
        ]:
            with (
                self.subTest(pattern=pattern),
                self.assertRaisesRegex(
                    TypstPackageError, "unsupported exclude pattern"
                ),
            ):
                typst_packages.ExcludePattern.parse(pattern)

    def test_matches_leading_hash_as_literal(self):
        # The upstream bundler prepends `!` before gitignore parsing, so a
        # leading `#` is matched literally rather than treated as a comment.
        for pattern in ["#docs", "./#docs", "\\#docs"]:
            with self.subTest(pattern=pattern):
                self.assertTrue(self.excluded("#docs", [pattern]))
                self.assertTrue(self.excluded("#docs/guide.typ", [pattern]))
                self.assertTrue(self.excluded("src/#docs", [pattern]))
                self.assertFalse(self.excluded("docs/guide.typ", [pattern]))


class IgnoreFileTests(FixtureTestCase):
    def test_refuses_ignore_files_that_the_bundler_would_read(self):
        output = self.temporary / "packages"
        for name in [".gitignore", ".ignore", "src/.gitignore", "docs/sub/.ignore"]:
            with self.subTest(name=name):
                path = self.fixture.write(KURVST.source / name, "*.typ\n")
                self.assertInvalid(
                    KURVST,
                    f"{re.escape(str(path))} would change which files the "
                    "typst/packages bundler keeps",
                )
                with self.assertRaisesRegex(TypstPackageError, "bundler keeps"):
                    typst_packages.stage(self.root, [KURVST], output, "local", {})
                self.assertFalse(output.exists())
                path.unlink()
        # Development directories are not submitted, so their ignore files stay.
        self.fixture.write(KURVST.source / "tests/.gitignore", "*.pdf\n")
        KURVST.validate(self.root)


class SymbolicLinkTests(FixtureTestCase):
    def assertLinkRefused(self, path, action):
        with self.assertRaisesRegex(
            TypstPackageError,
            f"{re.escape(str(path))} is a symbolic link, which Typst Universe",
        ):
            action()

    def test_refuses_links_in_the_package_tree(self):
        outside = self.temporary / "outside.typ"
        outside.write_text("#let secret = 1\n")
        (self.temporary / "outside").mkdir()
        directory = self.root / KURVST.source
        output = self.temporary / "packages"
        for name, target in [
            ("src/external.typ", outside),
            ("src/broken.typ", self.temporary / "missing.typ"),
            ("docs/linked", self.temporary / "outside"),
            ("tests/fixture.typ", outside),
        ]:
            with self.subTest(name=name):
                link = directory / name
                link.symlink_to(target)
                self.assertLinkRefused(link, lambda: KURVST.validate(self.root))
                self.assertLinkRefused(
                    link,
                    lambda: typst_packages.stage(
                        self.root, [KURVST], output, "local", {}
                    ),
                )
                self.assertFalse(output.exists())
                link.unlink()
        KURVST.validate(self.root)

    def test_refuses_a_linked_package_root(self):
        directory = self.root / KURVST.source
        moved = self.temporary / "kurvst-typst"
        directory.rename(moved)
        directory.symlink_to(moved, target_is_directory=True)
        self.assertLinkRefused(directory, lambda: KURVST.validate(self.root))
        with self.assertRaisesRegex(TypstPackageError, "is a symbolic link"):
            typst_packages.package_files(directory, ())

    def test_refuses_to_write_through_links(self):
        output = self.temporary / "packages"
        elsewhere = self.temporary / "elsewhere"
        elsewhere.mkdir()
        (output / "local").mkdir(parents=True)
        (output / "local/kurvst").symlink_to(elsewhere, target_is_directory=True)
        self.assertLinkRefused(
            output / "local/kurvst",
            lambda: typst_packages.stage(self.root, [KURVST], output, "local", {}),
        )
        self.assertEqual(list(elsewhere.iterdir()), [])

        mirror = self.temporary / "mirror"
        shutil.copytree(self.root / LINNEST.source, mirror)
        curve = mirror / CURVE.file
        target = self.temporary / "curve.typ"
        curve.rename(target)
        curve.symlink_to(target)
        self.assertLinkRefused(
            curve,
            lambda: LINNEST.rewrite_imports(self.root, mirror, "local", {}),
        )
        self.assertEqual(
            target.read_text(), f"{CURVE.line(CURVE.target)}\n#let extra = 1\n"
        )

    def assertRefusedBehindLink(self, relative, action, *command):
        """Check that `action` and `command` refuse a link at `relative`."""
        path = self.root / relative
        target = self.temporary / f"moved-{path.name}"
        path.rename(target)
        path.symlink_to(target)
        before = target.read_text()
        self.assertLinkRefused(path, action)
        code, _, error = run_main(*command, "--root", str(self.root))
        self.assertEqual(code, 1)
        self.assertIn(f"{path} is a symbolic link", error)
        self.assertEqual(target.read_text(), before)
        path.unlink()
        target.rename(path)

    def test_refuses_linked_manifests_and_self_imports(self):
        linked = [
            (KURVST, KURVST.manifest_path),
            (KURVST, KURVST.version_manifest),
            (TYDENSO, TYDENSO.manifest_path),
            (TYDENSO, TYDENSO.version_manifest),
            (TYDENSO, TYDENSO.source / LOCAL_EXAMPLE),
            (KURVST, KURVST.source / "README.md"),
        ]
        for package, relative in linked:
            with self.subTest(command="validate", path=relative):
                self.assertRefusedBehindLink(
                    relative,
                    lambda package=package: package.validate(self.root),
                    "validate",
                    package.name,
                )
        # Every Cargo version differs, so sync-versions would write each file.
        for package in PACKAGES:
            self.fixture.cargo_version(package, "0.2.0")
        for package, relative in linked:
            with self.subTest(command="sync-versions", path=relative):
                self.assertRefusedBehindLink(
                    relative,
                    lambda package=package: package.sync_versions(self.root),
                    "sync-versions",
                )

    def test_refuses_a_linked_root(self):
        self.fixture.cargo_version(KURVST, "0.2.0")
        link = self.temporary / "linked-source"
        link.symlink_to(self.root, target_is_directory=True)
        before = (self.root / KURVST.manifest_path).read_text()
        for action in [
            lambda: KURVST.validate(link),
            lambda: KURVST.sync_versions(link),
            lambda: typst_packages.stage(
                link, [KURVST], self.temporary / "packages", "local", {}
            ),
        ]:
            self.assertLinkRefused(link, action)
        for command in [["validate", "--all"], ["sync-versions"]]:
            with self.subTest(command=command[0]):
                code, _, error = run_main(command[0], "--root", str(link), *command[1:])
                self.assertEqual(code, 1)
                self.assertIn(f"{link} is a symbolic link", error)
        self.assertEqual((self.root / KURVST.manifest_path).read_text(), before)


class SyncVersionTests(FixtureTestCase):
    def test_updates_only_the_package_version(self):
        self.fixture.cargo_version(KURVST, "0.2.0")
        self.fixture.cargo_version(TYDENSO, "1.0.0")
        path = self.root / KURVST.manifest_path
        before = path.read_text()
        path.write_text(
            before.replace('version = "0.1.0"', 'version = "0.1.0"  # sync')
        )
        self.assertEqual(
            KURVST.sync_versions(self.root),
            [KURVST.manifest_path, KURVST.source / "README.md"],
        )
        self.assertEqual(
            path.read_text(),
            before.replace('version = "0.1.0"', 'version = "0.2.0"  # sync'),
        )
        self.assertIn('[tool.fixture]\nversion = "9.9.9"', path.read_text())
        self.assertEqual(KURVST.sync_versions(self.root), [])
        self.assertEqual(
            TYDENSO.sync_versions(self.root),
            [
                TYDENSO.manifest_path,
                TYDENSO.source / "README.md",
                TYDENSO.source / LOCAL_EXAMPLE,
            ],
        )
        self.assertEqual(TYDENSO.version(self.root), "1.0.0")
        self.assertEqual(LINNEST.sync_versions(self.root), [])
        self.fixture.manual(KURVST, "0.2.0")
        self.fixture.manual(TYDENSO, "1.0.0")
        for package in PACKAGES:
            package.validate(self.root)

    def test_refuses_malformed_specifications_without_changing_files(self):
        self.fixture.cargo_version(KURVST, "0.2.0")
        self.fixture.cargo_version(TYDENSO, "0.2.0")
        prose = '\n\nKeep this paragraph and its "quoted" words.\n'
        for package, name in [
            (KURVST, "README.md"),
            (TYDENSO, "README.md"),
            (TYDENSO, LOCAL_EXAMPLE),
        ]:
            path = self.root / package.source / name
            manifest = self.root / package.manifest_path
            valid, before = path.read_text(), manifest.read_text()
            at = f"@preview/{package.name}:"
            for text in [
                f'#import "{at}0.1.0',
                f'#import "{at}0.1.0: *',
                f'#import {at}0.1.0": *',
                f'#import "{at}0.1.0 ": *',
                f'#import "{at}\n0.1.0": *',
                f'#import "{at}": *',
                f'#import "{at}0.1": *',
                f"Install `{at}0.1.0`.",
            ]:
                with self.subTest(package=package.name, name=name, text=text):
                    path.write_text(valid + text + prose)
                    line = valid.count("\n") + 1
                    message = re.escape(
                        f"{package.source / name}:{line} has the malformed package "
                        f"specification '{at}"
                    )
                    with self.assertRaisesRegex(TypstPackageError, message):
                        package.sync_versions(self.root)
                    self.assertEqual(path.read_text(), valid + text + prose)
                    self.assertEqual(manifest.read_text(), before)
                    # The manifest version matches Cargo's again.
                    self.fixture.cargo_version(package, "0.1.0")
                    self.assertInvalid(package, message)
                    self.fixture.cargo_version(package, "0.2.0")
            path.write_text(valid)

    def test_keeps_imports_of_the_package_itself_current(self):
        example = self.root / TYDENSO.source / LOCAL_EXAMPLE
        example.write_text(
            '#import "@local/tydenso:0.0.1": *\n'
            '#import "@preview/tydenso:0.0.2" as published\n'
            '#import "@local/tydensox:0.0.3": *\n'
        )
        self.assertInvalid(
            TYDENSO,
            "examples/local-package.typ must import tydenso 0.1.0; "
            "run typst_packages.py sync-versions",
        )
        self.assertEqual(
            TYDENSO.sync_versions(self.root), [TYDENSO.source / LOCAL_EXAMPLE]
        )
        self.assertEqual(
            example.read_text(),
            '#import "@local/tydenso:0.1.0": *\n'
            '#import "@preview/tydenso:0.1.0" as published\n'
            '#import "@local/tydensox:0.0.3": *\n',
        )
        TYDENSO.validate(self.root)
        example.write_text('#import "../lib.typ": *\n')
        self.assertInvalid(TYDENSO, "local-package.typ must import tydenso 0.1.0")
        with self.assertRaisesRegex(TypstPackageError, "must import tydenso by its"):
            TYDENSO.sync_versions(self.root)
        example.unlink()
        self.assertInvalid(TYDENSO, "tydenso has no examples/local-package.typ")

    def test_keeps_readme_imports_current(self):
        path = self.fixture.write(
            KURVST.source / "README.md",
            readme(KURVST, "0.0.1")
            + '#import "@local/kurvst:0.0.2" as kurvst\n'
            + '#import "@preview/cetz:0.5.1"\n',
        )
        self.assertInvalid(
            KURVST,
            "typst/README.md must import kurvst 0.1.0; "
            "run typst_packages.py sync-versions",
        )
        self.assertEqual(KURVST.sync_versions(self.root), [KURVST.source / "README.md"])
        self.assertEqual(
            path.read_text(),
            readme(KURVST)
            + '#import "@local/kurvst:0.1.0" as kurvst\n'
            + '#import "@preview/cetz:0.5.1"\n',
        )
        KURVST.validate(self.root)
        path.write_text("# Kurvst\n")
        with self.assertRaisesRegex(TypstPackageError, "must import kurvst by its"):
            KURVST.sync_versions(self.root)

    def test_requires_one_package_version(self):
        path = self.root / KURVST.manifest_path
        path.write_text(path.read_text().replace('version = "0.1.0"\n', "", 1))
        with self.assertRaisesRegex(
            TypstPackageError, "must set version exactly once in \\[package\\]"
        ):
            KURVST.sync_versions(self.root)

    def test_reads_tables_of_arrays(self):
        path = self.root / KURVST.manifest_path
        path.write_text(path.read_text() + '[[tool.list]]\nversion = "1.0.0"\n')
        self.fixture.cargo_version(KURVST, "0.3.0")
        KURVST.sync_versions(self.root)
        self.assertIn('[[tool.list]]\nversion = "1.0.0"', path.read_text())

    def test_command_prints_changed_files(self):
        self.fixture.cargo_version(LINNEST, "0.2.0")
        self.fixture.cargo_version(TYDENSO, "0.3.0")
        code, output, _ = run_main("sync-versions", "--root", str(self.root))
        self.assertEqual(
            (code, output),
            (
                0,
                (
                    f"{LINNEST.manifest_path}\n{LINNEST.source}/README.md\n"
                    f"{TYDENSO.manifest_path}\n{TYDENSO.source}/README.md\n"
                    f"{TYDENSO.source / LOCAL_EXAMPLE}\n"
                ),
            ),
        )
        code, output, _ = run_main("sync-versions", "--root", str(self.root))
        self.assertEqual((code, output), (0, ""))
        self.fixture.manual(LINNEST, "0.2.0")
        self.fixture.manual(TYDENSO, "0.3.0")
        LINNEST.validate(self.root)
        TYDENSO.validate(self.root)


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
                "docs/manual.pdf",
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


# A Typst stand-in that records its arguments and the compiled document. It
# resolves the document's package import in the package path and follows the file
# imports from the package entrypoint, or from a document that imports no package.
# An absolute path starts at the package or project root, and a missing file
# fails as in Typst.
FAKE_TYPST = """\
import json, pathlib, re, sys, tomllib
arguments = sys.argv[1:]
document_path = pathlib.Path(arguments[-2])
document = document_path.read_text()
with pathlib.Path(__file__).with_suffix(".log").open("a") as log:
    log.write(json.dumps([arguments, document]) + "\\n")
package_path = pathlib.Path(arguments[arguments.index("--package-path") + 1])
root = pathlib.Path(arguments[arguments.index("--root") + 1])
pending = [document_path]
if package := re.match(r'#import "@(\\w+)/([\\w-]+):([\\d.]+)"', document):
    namespace, name, version = package.groups()
    root = package_path / namespace / name / version
    if not (root / "typst.toml").is_file():
        print(f"error: package not found (searching for {name}-{version})", file=sys.stderr)
        sys.exit(1)
    manifest = tomllib.loads((root / "typst.toml").read_text())["package"]
    pending = [root / manifest["entrypoint"]]
if "#fail" in document:
    print("error: unknown variable: fail", file=sys.stderr)
    sys.exit(1)
while pending:
    source = pending.pop()
    if not source.is_file():
        print(f"error: file not found (searched at {source})", file=sys.stderr)
        sys.exit(1)
    for target in re.findall(r'#import "([^@"][^"]*)"', source.read_text()):
        absolute = target.startswith("/")
        pending.append(root / target[1:] if absolute else source.parent / target)
sys.exit(EXIT_CODE)
"""


class SmokeTests(FixtureTestCase):
    def fake_typst(self, exit_code: int) -> Path:
        script = self.temporary / f"typst-{exit_code}"
        script.write_text(
            f"#!{sys.executable}\n" + FAKE_TYPST.replace("EXIT_CODE", str(exit_code))
        )
        script.chmod(script.stat().st_mode | stat.S_IXUSR)
        return script

    def calls(self, script: Path):
        return [
            json.loads(line)
            for line in script.with_suffix(".log").read_text().splitlines()
        ]

    def staged(self, namespace="preview"):
        output = self.temporary / "packages"
        typst_packages.stage(self.root, PACKAGES, output, namespace, {})
        return output

    def test_compiles_each_package_with_its_staged_files_and_its_bundle(self):
        typst = self.fake_typst(0)
        packages = self.staged()
        typst_packages.smoke_test(
            self.root, [KURVST, LINNEST], "preview", packages, str(typst)
        )
        calls = self.calls(typst)
        # Each package compiles its smoke document and its README quickstart with
        # both trees, and then its manual with the staged files.
        self.assertEqual(len(calls), 10)
        package_paths = [
            arguments[arguments.index("--package-path") + 1] for arguments, _ in calls
        ]
        bundle = Path(package_paths[1])
        staged = str(packages.resolve())
        self.assertEqual(
            package_paths, [staged, str(bundle), staged, str(bundle), staged] * 2
        )
        # The bundle leaves out the documentation that the archive submits.
        self.assertTrue((packages / "preview/kurvst/0.1.0/docs/manual.typ").is_file())
        self.assertFalse(bundle.exists())
        arguments, document = calls[6]
        self.assertTrue(arguments[-2].endswith("linnest.typ"))
        self.assertEqual(
            document,
            '#import "@preview/linnest:0.1.0" as linnest\n' + LINNEST.smoke,
        )
        arguments, document = calls[8]
        self.assertTrue(arguments[-2].endswith("linnest-readme-1.typ"))
        self.assertEqual(document, quickstart(LINNEST))

    def test_compiles_each_manual_inside_its_staged_package(self):
        self.fixture.write(LINNEST.source / "examples/style.typ", "#let style = 1\n")
        for package, target, fails in [
            (LINNEST, "../examples/style.typ", False),
            (LINNEST, "/examples/style.typ", False),
            # This path only exists below the repository root.
            (LINNEST, "/crates/linnest/typst/examples/style.typ", True),
            (TYDENSO, "src/lib.typ", False),
            (TYDENSO, "/tydenso/typst/src/lib.typ", True),
        ]:
            with self.subTest(package=package.name, target=target):
                shutil.rmtree(self.temporary / "packages", ignore_errors=True)
                self.fixture.write(
                    package.source / package.manual, f'#import "{target}": *\n'
                )
                packages = self.staged("local")
                typst = self.fake_typst(0)
                arguments = (self.root, [package], "local", packages, str(typst))
                if fails:
                    with self.assertRaisesRegex(
                        TypstPackageError,
                        f"@local/{package.name} {package.manual} failed in its staged "
                        "package:\nerror: file not found",
                    ):
                        typst_packages.smoke_test(*arguments)
                    continue
                typst_packages.smoke_test(*arguments)
                call, _ = self.calls(typst)[-1]
                directory = packages.resolve() / "local" / package.name / "0.1.0"
                self.assertEqual(call[call.index("--root") + 1], str(directory))
                self.assertEqual(call[-2], str(directory / package.manual))
                # The PDF of the staged package stays as it was submitted.
                self.assertFalse(Path(call[-1]).is_relative_to(packages.resolve()))

    def test_compiles_the_readme_quickstarts_of_the_namespace(self):
        blocks = [
            ("typ", '#import "@preview/linnest:0.1.0": *\n'),
            (
                "typst",
                (
                    '#import "@preview/linnest:0.1.0"\n'
                    '#import "@preview/kurvst:0.1.0"\n'
                    '#import "@preview/cetz:0.5.1"\n'
                ),
            ),
            # These are not Typst documents that import the package.
            ("typ", '#import "@preview/kurvst:0.1.0"\n'),
            ("typ", '// #import "@preview/linnest:0.1.0": *\n'),
            ("sh", '#import "@preview/linnest:0.1.0"\n'),
        ]
        self.fixture.write(
            LINNEST.source / "README.md",
            "\n".join(f"```{language}\n{code}```\n" for language, code in blocks),
        )
        typst = self.fake_typst(0)
        typst_packages.smoke_test(
            self.root, [LINNEST], "local", self.staged("local"), str(typst)
        )
        # The last call compiles the manual.
        documents = [document for _, document in self.calls(typst)[:-1]]
        # Only the repository's packages come from the tested namespace.
        self.assertEqual(
            documents[2::2],
            [
                '#import "@local/linnest:0.1.0": *\n',
                (
                    '#import "@local/linnest:0.1.0"\n'
                    '#import "@local/kurvst:0.1.0"\n'
                    '#import "@preview/cetz:0.5.1"\n'
                ),
            ],
        )
        self.assertEqual(documents[3::2], documents[2::2])

    def test_reports_the_failing_quickstart(self):
        self.fixture.write(
            KURVST.source / "README.md",
            readme(KURVST) + f"\n```typ\n{quickstart(KURVST)}#fail\n```\n",
        )
        packages = self.staged()
        with self.assertRaisesRegex(
            TypstPackageError,
            "@preview/kurvst README.md quickstart 2 failed with its staged files:\n"
            "error: unknown variable: fail",
        ):
            typst_packages.smoke_test(
                self.root, [KURVST], "preview", packages, str(self.fake_typst(0))
            )

    def test_the_bundle_holds_what_the_compiler_downloads(self):
        packages = self.staged()
        bundles = self.temporary / "bundles"
        typst_packages.bundle(packages, "preview", bundles)
        self.assertEqual(
            sorted(
                path.relative_to(bundles / "preview/kurvst/0.1.0").as_posix()
                for path in (bundles / "preview/kurvst/0.1.0").rglob("*")
                if path.is_file()
            ),
            ["LICENSE", "README.md", "kurvst.wasm", "src/lib.typ", "typst.toml"],
        )
        self.assertTrue((bundles / "preview/linnest/0.1.0" / CURVE.file).is_file())

    def test_fails_when_the_bundle_excludes_an_imported_file(self):
        self.fixture.write(
            KURVST.source / "src/lib.typ", '#import "curve.typ": *\n#let answer = 42\n'
        )
        self.fixture.write(KURVST.source / "src/curve.typ", "#let curve = 1\n")
        for exclude in [
            '["docs", "src/curve.typ"]',
            '["./src/curve.typ"]',
            '["src/*.typ"]',
        ]:
            with self.subTest(exclude=exclude):
                shutil.rmtree(self.temporary / "packages", ignore_errors=True)
                self.fixture.manifest(KURVST, "0.1.0", exclude=exclude)
                if exclude == '["src/*.typ"]':
                    # Excluding the entrypoint fails validation already.
                    with self.assertRaisesRegex(
                        TypstPackageError, "must not exclude its entrypoint"
                    ):
                        self.staged()
                    continue
                packages = self.staged()
                with self.assertRaisesRegex(
                    TypstPackageError,
                    "@preview/kurvst smoke test failed with its bundle:\n"
                    "error: file not found",
                ):
                    typst_packages.smoke_test(
                        self.root,
                        [KURVST],
                        "preview",
                        packages,
                        str(self.fake_typst(0)),
                    )
        # Without the exclusion, both compilations succeed.
        shutil.rmtree(self.temporary / "packages", ignore_errors=True)
        self.fixture.manifest(KURVST, "0.1.0", exclude='["docs", "src/render/*.typ"]')
        typst_packages.smoke_test(
            self.root, [KURVST], "preview", self.staged(), str(self.fake_typst(0))
        )

    def test_reports_compiler_errors(self):
        with self.assertRaisesRegex(
            TypstPackageError,
            "@local/tydenso smoke test failed with its staged files:\n"
            "error: package not found",
        ):
            typst_packages.smoke_test(
                self.root, [TYDENSO], "local", self.temporary, str(self.fake_typst(0))
            )
        packages = self.staged("local")
        with self.assertRaisesRegex(
            TypstPackageError, "@local/tydenso smoke test failed with its staged files"
        ):
            typst_packages.smoke_test(
                self.root, [TYDENSO], "local", packages, str(self.fake_typst(1))
            )


class UniversePlanTests(FixtureTestCase):
    def setUp(self):
        super().setUp()
        self.universe = self.temporary / "universe"
        (self.universe / "packages/preview").mkdir(parents=True)

    def full_plan(self, packages=PACKAGES, versions=None):
        return typst_packages.universe_plan(
            self.root,
            packages,
            self.universe,
            versions or {},
            "https://example.test/gammaloop/",
            COMMIT,
        )

    def plan(self, packages=PACKAGES, versions=None):
        return self.full_plan(packages, versions)["submissions"]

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
            f"[`crates/kurvst/typst`](https://example.test/gammaloop/tree/{COMMIT}/crates/kurvst/typst)",
            kurvst["body"],
        )
        self.assertIn("- [ ] selected a name", kurvst["body"])
        self.assertTrue((self.universe / kurvst["path"] / "kurvst.wasm").is_file())
        linnest = plan[1]
        self.assertEqual(
            linnest["message"],
            "linnest 0.1.0 imports @preview/kurvst:0.1.0, which typst/packages does "
            "not contain yet (submitted by this run). Once that submission merges, "
            f"rerun publish-typst.yml with packages=linnest ref={COMMIT} "
            "kurvst_preview_version=0.1.0",
        )
        self.assertNotIn("body", linnest)
        self.assertFalse((self.universe / linnest["path"]).exists())

    def test_records_the_commit_packages_and_file_digests(self):
        plan = self.full_plan([KURVST, TYDENSO])
        self.assertEqual(plan["source_commit"], COMMIT)
        self.assertEqual(plan["packages"], ["kurvst", "tydenso"])
        kurvst = plan["submissions"][0]
        staged = self.universe / kurvst["path"]
        self.assertEqual(
            kurvst["files"],
            {
                path.relative_to(staged).as_posix(): hashlib.sha256(
                    path.read_bytes()
                ).hexdigest()
                for path in sorted(staged.rglob("*"))
                if path.is_file()
            },
        )
        self.assertIn("typst.toml", kurvst["files"])

    def test_blocks_on_a_dependency_that_is_not_submitted(self):
        (linnest,) = self.plan([LINNEST])
        self.assertEqual(linnest["status"], BLOCKED)
        self.assertNotIn("submitted by this run", linnest["message"])
        # The retry keeps the Kurvst version that this run imported.
        (linnest,) = self.plan([LINNEST], {"kurvst": "0.0.9"})
        self.assertTrue(
            linnest["message"].endswith(
                f"packages=linnest ref={COMMIT} kurvst_preview_version=0.0.9"
            )
        )

    def test_requires_a_full_commit(self):
        for commit in ["main", "v0.3.5", COMMIT[:12], COMMIT.upper()]:
            with (
                self.subTest(commit=commit),
                self.assertRaisesRegex(TypstPackageError, "full commit ID"),
            ):
                typst_packages.universe_plan(
                    self.root, PACKAGES, self.universe, {}, "https://x", commit
                )

    def test_refuses_a_linked_target(self):
        elsewhere = self.temporary / "elsewhere"
        elsewhere.mkdir()
        (self.universe / "packages/preview/kurvst").symlink_to(
            elsewhere, target_is_directory=True
        )
        with self.assertRaisesRegex(TypstPackageError, "kurvst is a symbolic link"):
            self.plan([KURVST])
        self.assertEqual(list(elsewhere.iterdir()), [])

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
            "--repository-url",
            "https://example.test/gammaloop",
            "--commit",
            COMMIT,
            "--all",
        )
        self.assertEqual(code, 0)
        plan = json.loads(output)
        self.assertEqual(plan["source_commit"], COMMIT)
        self.assertEqual(
            [entry["status"] for entry in plan["submissions"]], [READY, BLOCKED, READY]
        )


class VerifySubmissionTests(FixtureTestCase):
    """A submission as the stage job uploads it: the plan and the ready packages."""

    def setUp(self):
        super().setUp()
        universe = self.temporary / "universe"
        (universe / "packages/preview").mkdir(parents=True)
        plan = typst_packages.universe_plan(
            self.root, PACKAGES, universe, {}, "https://example.test/gammaloop", COMMIT
        )
        self.submission = self.temporary / "submission"
        self.submission.mkdir()
        for entry in plan["submissions"]:
            if entry["status"] == READY:
                shutil.copytree(
                    universe / entry["path"], self.submission / entry["path"]
                )
        self.write_plan(plan)

    def write_plan(self, plan):
        data = json.dumps(plan, indent=2).encode()
        (self.submission / "plan.json").write_bytes(data)
        self.digest = hashlib.sha256(data).hexdigest()
        self.plan = plan

    def verify(self, packages=PACKAGES, commit=COMMIT, digest=None):
        return typst_packages.verify_submission(
            self.submission, digest or self.digest, commit, packages
        )

    def assertRefused(self, message, **arguments):
        with self.assertRaisesRegex(TypstPackageError, message):
            self.verify(**arguments)

    def test_accepts_the_staged_submission(self):
        ready = self.verify()
        self.assertEqual([entry["name"] for entry in ready], ["kurvst", "tydenso"])
        self.assertEqual(ready[0]["path"], "packages/preview/kurvst/0.1.0")

    def test_requires_the_plan_digest_commit_and_selection(self):
        self.assertRefused("does not have the digest", digest="0" * 64)
        self.assertRefused("plan digest must be a SHA-256", digest="main")
        self.assertRefused("names the commit", commit="f" * 40)
        self.assertRefused("full commit ID", commit="main")
        self.assertRefused("names the packages", packages=(KURVST, TYDENSO))
        # A plan that lists a package outside the selection cannot pass for it.
        self.plan["packages"] = ["kurvst", "linnest", "tydenso", "evil"]
        self.plan["submissions"].append(dict(self.plan["submissions"][0], name="evil"))
        self.write_plan(self.plan)
        self.assertRefused("names the packages")

    def test_refuses_entries_that_do_not_match_the_selection(self):
        kurvst = self.plan["submissions"][0]
        self.plan["submissions"][0] = dict(kurvst, name="linnest")
        self.write_plan(self.plan)
        self.assertRefused("one entry per requested package")

    def test_refuses_malformed_ready_entries(self):
        for field, value in [
            ("version", "0.1"),
            ("path", "packages/preview/kurvst/../linnest/0.1.0"),
            ("branch", "main"),
            ("title", "linnest:0.1.0"),
            ("draft", "no"),
            ("files", {"typst.toml": "0" * 63}),
            ("files", {}),
        ]:
            with self.subTest(field=field):
                original = dict(self.plan["submissions"][0])
                self.plan["submissions"][0][field] = value
                self.write_plan(self.plan)
                self.assertRefused("has a malformed submission of kurvst")
                self.plan["submissions"][0] = original

    def test_refuses_tampered_extra_and_missing_files(self):
        staged = self.submission / "packages/preview/kurvst/0.1.0"
        lib = staged / "src/lib.typ"
        original = lib.read_text()
        lib.write_text("#let answer = 43\n")
        self.assertRefused(f"{re.escape(str(lib))} does not have the digest")
        lib.write_text(original)
        self.verify()

        extra = staged / "src/extra.typ"
        extra.write_text("#let extra = 1\n")
        self.assertRefused("files that no ready submission lists: .*src/extra.typ")
        extra.unlink()
        stray = self.submission / "packages/preview/linnest/0.1.0/typst.toml"
        stray.parent.mkdir(parents=True)
        stray.write_text("[package]\n")
        self.assertRefused("linnest/0.1.0/typst.toml")
        shutil.rmtree(stray.parent.parent)

        lib.unlink()
        self.assertRefused("lacks listed files: .*kurvst/0.1.0/src/lib.typ")
        lib.write_text(original)
        self.verify()

    def test_refuses_links_in_the_submission(self):
        staged = self.submission / "packages/preview/kurvst/0.1.0"
        lib = staged / "src/lib.typ"
        target = self.temporary / "lib.typ"
        lib.rename(target)
        lib.symlink_to(target)
        self.assertRefused(f"{re.escape(str(lib))} is a symbolic link")

    def test_requires_a_staged_manifest_of_the_entry(self):
        manifest = self.submission / "packages/preview/kurvst/0.1.0/typst.toml"
        manifest.write_text(
            manifest.read_text().replace('version = "0.1.0"', 'version = "0.2.0"', 1)
        )
        self.plan["submissions"][0]["files"]["typst.toml"] = hashlib.sha256(
            manifest.read_bytes()
        ).hexdigest()
        self.write_plan(self.plan)
        self.assertRefused("typst.toml does not describe kurvst:0.1.0")

    def test_command_prints_the_ready_entries(self):
        code, output, error = run_main(
            "verify-submission",
            "--submission",
            str(self.submission),
            "--plan-sha256",
            self.digest,
            "--commit",
            COMMIT,
            "--all",
        )
        self.assertEqual((code, error), (0, ""))
        lines = output.splitlines()
        self.assertEqual(
            [json.loads(line)["name"] for line in lines], ["kurvst", "tydenso"]
        )
        code, _, error = run_main(
            "verify-submission",
            "--submission",
            str(self.submission),
            "--plan-sha256",
            self.digest,
            "--commit",
            COMMIT,
            "kurvst",
        )
        self.assertEqual(code, 1)
        self.assertIn("names the packages", error)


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
