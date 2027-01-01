import hashlib
import io
import os
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import textwrap
import unittest
import warnings
import zipfile
from contextlib import redirect_stdout
from pathlib import Path

import compare_python_distributions

REPOSITORY = Path(__file__).resolve().parents[2]
SDIST = "gammaloop-1.0.0.tar.gz"
WHEELS = tuple(
    f"gammaloop-1.0.0-cp310-abi3-{platform}.whl"
    for platform in (
        "manylinux_2_28_x86_64",
        "macosx_11_0_arm64",
        "macosx_10_12_x86_64",
    )
)
WHEEL_FILES = {
    "gammaloop/__init__.py": b"from ._gammaloop import *\n",
    "gammaloop/_gammaloop.abi3.so": b"compiled extension",
    "gammaloop-1.0.0.dist-info/RECORD": b"gammaloop/__init__.py,,\n",
}
SDIST_FILES = {
    "gammaloop-1.0.0/PKG-INFO": b"Name: gammaloop\nVersion: 1.0.0\n",
    "gammaloop-1.0.0/src/lib.rs": b"pub fn answer() -> u32 { 42 }\n",
}


def wheel(
    path: Path,
    files: dict[str, bytes],
    year: int = 2026,
    modes: dict[str, int] | None = None,
) -> None:
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, data in files.items():
            info = zipfile.ZipInfo(name, (year, 1, 1, 0, 0, 0))
            archive.writestr(info, data)
            # `writestr` replaces a missing mode, but this is stored on closing.
            info.external_attr = (modes or {}).get(name, stat.S_IFREG | 0o644) << 16


def sdist(
    path: Path,
    files: dict[str, bytes],
    mtime: int = 0,
    modes: dict[str, int] | None = None,
) -> None:
    """Write a source distribution. Names with a trailing slash become directories."""

    with tarfile.open(path, "w:gz") as archive:
        for name, data in files.items():
            info = tarfile.TarInfo(name)
            if name.endswith("/"):
                info.type = tarfile.DIRTYPE
            info.mode = (modes or {}).get(name, 0o644)
            info.size = len(data)
            info.mtime = mtime
            archive.addfile(info, io.BytesIO(data))


def write_distributions(directory: Path) -> None:
    directory.mkdir()
    for name in WHEELS:
        wheel(directory / name, WHEEL_FILES)
    sdist(directory / SDIST, SDIST_FILES)


class DistributionTestCase(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)


class ComparePythonDistributionsTests(DistributionTestCase):
    def setUp(self):
        super().setUp()
        self.expected = self.directory / "expected"
        self.actual = self.directory / "actual"
        write_distributions(self.expected)
        write_distributions(self.actual)

    def differences(self):
        return compare_python_distributions.directory_differences(
            self.expected, self.actual
        )

    def test_ignores_entry_order_timestamps_and_other_assets(self):
        reordered = dict(reversed(WHEEL_FILES.items()))
        wheel(self.actual / WHEELS[0], reordered, year=2027)
        sdist(self.actual / SDIST, dict(reversed(SDIST_FILES.items())), mtime=1)
        (self.actual / "linnet-1.0.0.crate").write_bytes(b"crate")
        self.assertEqual(self.differences(), [])

    def test_reports_a_changed_compiled_extension(self):
        extension = "gammaloop/_gammaloop.abi3.so"
        wheel(self.actual / WHEELS[1], {**WHEEL_FILES, extension: b"replaced"})
        self.assertEqual(
            self.differences(), [f"{WHEELS[1]}: contents differ: {extension}"]
        )

    def test_reports_changed_added_and_removed_sdist_files(self):
        sdist(
            self.actual / SDIST,
            {
                "gammaloop-1.0.0/src/lib.rs": b"changed\n",
                "gammaloop-1.0.0/src/extra.rs": b"",
            },
        )
        self.assertEqual(
            self.differences(),
            [
                f"{SDIST}: only in {self.expected / SDIST}: PKG-INFO",
                f"{SDIST}: only in {self.actual / SDIST}: src/extra.rs",
                f"{SDIST}: contents differ: src/lib.rs",
            ],
        )

    def test_archive_roots_must_match(self):
        renamed = {
            name.replace("1.0.0", "1.0.1"): data for name, data in SDIST_FILES.items()
        }
        sdist(self.actual / SDIST, renamed)
        self.assertEqual(
            self.differences(),
            [f"{SDIST}: archive roots differ: gammaloop-1.0.0 != gammaloop-1.0.1"],
        )

    def test_reports_missing_and_additional_distributions(self):
        (self.actual / WHEELS[0]).rename(self.actual / "other.whl")
        self.assertEqual(
            self.differences(),
            [
                f"only in {self.expected}: {WHEELS[0]}",
                f"only in {self.actual}: other.whl",
            ],
        )

    def test_rejects_duplicate_entries(self):
        # Installers may pick another duplicate than this comparison would.
        duplicate = ("gammaloop/__init__.py", b"hidden")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with zipfile.ZipFile(self.actual / WHEELS[0], "a") as archive:
                archive.writestr(*duplicate)
        with self.assertRaisesRegex(ValueError, "duplicate archive entry"):
            self.differences()

        write_distributions(self.directory / "other")
        self.actual = self.directory / "other"
        with tarfile.open(self.actual / SDIST, "w:gz") as archive:
            for data in (b"first", b"second"):
                info = tarfile.TarInfo("gammaloop-1.0.0/PKG-INFO")
                info.size = len(data)
                archive.addfile(info, io.BytesIO(data))
        with self.assertRaisesRegex(ValueError, "duplicate archive entry"):
            self.differences()

    def test_rejects_wheel_names_that_are_not_in_normal_form(self):
        # pip looks up these files by their exact names.
        name = "gammaloop-1.0.0.dist-info/WHEEL"
        for path in (self.expected, self.actual):
            wheel(path / WHEELS[0], {**WHEEL_FILES, name: b"Wheel-Version: 1.0\n"})
        self.assertEqual(self.differences(), [])
        for other in (
            "gammaloop-1.0.0.dist-info/./WHEEL",
            "./gammaloop-1.0.0.dist-info/WHEEL",
            "gammaloop-1.0.0.dist-info//WHEEL",
            "gammaloop-1.0.0.dist-info\\WHEEL",
            "gammaloop-1.0.0.dist-info/../gammaloop-1.0.0.dist-info/WHEEL",
            "/gammaloop-1.0.0.dist-info/WHEEL",
        ):
            with self.subTest(other=other):
                wheel(
                    self.actual / WHEELS[0],
                    {**WHEEL_FILES, other: b"Wheel-Version: 1.0\n"},
                )
                with self.assertRaisesRegex(ValueError, "normal form|unsafe"):
                    self.differences()

        # `zipfile` hides the end of this name.
        wheel(
            self.actual / WHEELS[0],
            {**WHEEL_FILES, f"{name}_other": b"Wheel-Version: 1.0\n"},
        )
        data = (self.actual / WHEELS[0]).read_bytes()
        (self.actual / WHEELS[0]).write_bytes(
            data.replace(b"WHEEL_other", b"WHEEL\0other")
        )
        with self.assertRaisesRegex(ValueError, "normal form"):
            self.differences()

    def test_distinguishes_the_executable_permissions(self):
        extension = "gammaloop/_gammaloop.abi3.so"
        source = "gammaloop-1.0.0/src/lib.rs"
        for directory, mode in ((self.expected, 0o755), (self.actual, 0o655)):
            wheel(
                directory / WHEELS[0],
                WHEEL_FILES,
                modes={extension: stat.S_IFREG | mode},
            )
            sdist(directory / SDIST, SDIST_FILES, modes={source: mode})
        self.assertEqual(
            self.differences(),
            [
                f"{WHEELS[0]}: permissions differ: {extension} (0755 != 0655)",
                f"{SDIST}: permissions differ: src/lib.rs (0755 != 0655)",
            ],
        )

    def test_reports_changed_executable_permissions(self):
        extension = "gammaloop/_gammaloop.abi3.so"
        wheel(
            self.actual / WHEELS[0],
            WHEEL_FILES,
            modes={extension: stat.S_IFREG | 0o755},
        )
        sdist(
            self.actual / SDIST,
            SDIST_FILES,
            modes={"gammaloop-1.0.0/src/lib.rs": 0o755},
        )
        self.assertEqual(
            self.differences(),
            [
                f"{WHEELS[0]}: permissions differ: {extension} (0644 != 0755)",
                f"{SDIST}: permissions differ: src/lib.rs (0644 != 0755)",
            ],
        )

    def test_compares_the_permissions_of_the_sdist_root_directory(self):
        root = "gammaloop-1.0.0/"
        files = {root: b"", **SDIST_FILES}
        sdist(self.expected / SDIST, files, modes={root: 0o755})
        # Either archive can lack this entry.
        self.assertEqual(self.differences(), [])
        sdist(self.actual / SDIST, files, modes={root: 0o755})
        self.assertEqual(self.differences(), [])
        sdist(self.actual / SDIST, files, modes={root: 0o655})
        self.assertEqual(
            self.differences(), [f"{SDIST}: permissions differ: . (0755 != 0655)"]
        )

    def test_reports_a_wheel_file_that_became_a_symlink(self):
        # The data, and so the record of the wheel, is the same.
        name = "gammaloop/__init__.py"
        for data in (WHEEL_FILES[name], b"/etc/passwd"):
            wheel(
                self.actual / WHEELS[0],
                {**WHEEL_FILES, name: data},
                modes={name: stat.S_IFLNK | 0o777},
            )
            self.assertEqual(
                self.differences(),
                [f"{WHEELS[0]}: types differ: {name} (file != symlink)"],
            )

    def test_a_wheel_without_modes_holds_regular_files(self):
        wheel(self.actual / WHEELS[0], WHEEL_FILES, modes=dict.fromkeys(WHEEL_FILES, 0))
        self.assertEqual(self.differences(), [])

    def test_rejects_unsupported_wheel_entries(self):
        name = "gammaloop/entry"
        for entry, mode, error in (
            (name, stat.S_IFIFO | 0o644, "unsupported archive entry"),
            (name, stat.S_IFDIR | 0o755, "unsupported archive entry"),
            (f"{name}/", stat.S_IFREG | 0o644, "unsupported archive entry"),
            (name, stat.S_IFREG | 0o4755, "special permission bits"),
            ("../entry", stat.S_IFREG | 0o644, "unsafe archive path"),
            ("/entry", stat.S_IFREG | 0o644, "unsafe archive path"),
        ):
            with self.subTest(entry=entry, mode=oct(mode)):
                wheel(
                    self.actual / WHEELS[0],
                    {**WHEEL_FILES, entry: b""},
                    modes={entry: mode},
                )
                with self.assertRaisesRegex(ValueError, error):
                    self.differences()

    def test_rejects_conflicting_entries(self):
        directory = stat.S_IFDIR | 0o755
        link = stat.S_IFLNK | 0o777
        for added, modes in (
            ({"data/": b"", "data": b""}, {"data/": directory}),
            ({"data": b"", "data/": b""}, {"data/": directory}),
            ({"data": b"", "data/file": b""}, {}),
            ({"data/nested/file": b"", "data": b""}, {}),
            ({"data": b"gammaloop", "data/file": b""}, {"data": link}),
        ):
            with self.subTest(added=list(added), archive="wheel"):
                wheel(self.actual / WHEELS[0], {**WHEEL_FILES, **added}, modes=modes)
                with self.assertRaisesRegex(ValueError, "conflicting archive entry"):
                    self.differences()
        wheel(self.actual / WHEELS[0], WHEEL_FILES)

        for names in (("data/", "data"), ("data", "data/"), ("data", "data/file")):
            with self.subTest(names=names, archive="sdist"):
                with tarfile.open(self.actual / SDIST, "w:gz") as archive:
                    for name in names:
                        info = tarfile.TarInfo(f"gammaloop-1.0.0/{name}")
                        if name.endswith("/"):
                            info.type = tarfile.DIRTYPE
                        archive.addfile(info)
                with self.assertRaisesRegex(ValueError, "conflicting archive entry"):
                    self.differences()

    def test_command_reports_differences_and_unreadable_input(self):
        arguments = [str(self.expected), str(self.actual)]
        with redirect_stdout(io.StringIO()) as output:
            self.assertEqual(compare_python_distributions.main(arguments), 0)
        self.assertIn("holds the Python distributions of", output.getvalue())

        sdist(self.actual / SDIST, {"gammaloop-1.0.0/PKG-INFO": b"changed"})
        with self.assertRaisesRegex(SystemExit, "contents differ: PKG-INFO"):
            compare_python_distributions.main(arguments)

        (self.actual / WHEELS[0]).write_bytes(b"not a wheel")
        with self.assertRaisesRegex(SystemExit, "cannot compare"):
            compare_python_distributions.main(arguments)

        empty = self.directory / "empty"
        empty.mkdir()
        with self.assertRaisesRegex(SystemExit, "no Python distributions"):
            compare_python_distributions.main([str(self.expected), str(empty)])


def workflow_step_script(workflow: str, step: str) -> str:
    """Return the `run` script of a named step of a workflow."""

    text = (REPOSITORY / ".github/workflows" / workflow).read_text()
    body = text.split(f"      - name: {step}\n", 1)[1]
    lines = body.split("        run: |\n", 1)[1].splitlines()
    script = []
    for line in lines:
        if line and not line.startswith(" " * 10):
            break
        script.append(line)
    return textwrap.dedent("\n".join(script)) + "\n"


# Serves the existing release from $EXISTING_RELEASE and refuses to create one.
FAKE_GH = """\
#!/usr/bin/env bash
set -euo pipefail
case "$1 $2" in
  'release view') [[ $# -eq 3 ]] || printf 'false\\tfalse\\n' ;;
  'release download') cp "${EXISTING_RELEASE}"/* existing-release/ ;;
  *) echo "unexpected gh $*" >&2; exit 1 ;;
esac
"""


@unittest.skipUnless(sys.platform == "linux", "the release job uses GNU tools")
class RetriedReleaseTests(DistributionTestCase):
    """Run the release step against an existing GitHub release."""

    CRATE = "linnet-1.0.0.crate"

    def setUp(self):
        super().setUp()
        self.existing = self.directory / "github"
        for distribution in (self.directory / "release-dist", self.existing):
            write_distributions(distribution)
            (distribution / self.CRATE).write_bytes(b"crate")
        scripts = self.directory / ".github/scripts"
        scripts.mkdir(parents=True)
        for name in ("compare_crate_archives.py", "compare_python_distributions.py"):
            shutil.copy(REPOSITORY / ".github/scripts" / name, scripts)
        gh = self.directory / "bin/gh"
        gh.parent.mkdir()
        gh.write_text(FAKE_GH)
        gh.chmod(0o755)
        python = self.directory / "bin/python3"
        python.symlink_to(sys.executable)

    def retry(self, mode="monorepo"):
        for directory in (self.directory / "release-dist", self.existing):
            (directory / "SHA256SUMS").unlink(missing_ok=True)
        shutil.rmtree(self.directory / "existing-release", ignore_errors=True)
        sums = "".join(
            f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n"
            for path in sorted(self.existing.iterdir())
        )
        (self.existing / "SHA256SUMS").write_text(sums)
        script = workflow_step_script("release.yml", "Create immutable GitHub release")
        return subprocess.run(
            ["bash", "-c", script],
            cwd=self.directory,
            env={
                **os.environ,
                "PATH": f"{self.directory / 'bin'}:{os.environ['PATH']}",
                "EXISTING_RELEASE": str(self.existing),
                "RELEASE_MODE": mode,
                "RELEASE_NAME": "GammaLoop 1.0.0",
                "RELEASE_TAG": "v1.0.0",
                "TARGET_CRATES": "linnet",
            },
            capture_output=True,
            text=True,
            check=False,
        )

    def test_accepts_the_distributions_of_this_run(self):
        result = self.retry()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("already contains the canonical assets", result.stdout)

    def test_rejects_other_distributions_with_consistent_checksums(self):
        for name, write, files in (
            (WHEELS[0], wheel, {**WHEEL_FILES, "gammaloop/__init__.py": b"other"}),
            (SDIST, sdist, {**SDIST_FILES, "gammaloop-1.0.0/PKG-INFO": b"other"}),
        ):
            with self.subTest(name=name):
                original = (self.existing / name).read_bytes()
                write(self.existing / name, files)
                result = self.retry()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f"{name}: contents differ", result.stderr)
                (self.existing / name).write_bytes(original)

    def test_a_single_crate_release_has_no_python_distributions(self):
        for directory in (self.directory / "release-dist", self.existing):
            for name in (*WHEELS, SDIST):
                (directory / name).unlink()
        result = self.retry(mode="single-crate")
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
