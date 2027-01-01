import io
import tarfile
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import compare_crate_archives

ROOT = "example-1.0.0"
MANIFEST = b'[package]\nname = "example"\nversion = "1.0.0"\n'
SOURCE = b"pub fn answer() -> u32 { 42 }\n"


def crate(
    directory: Path,
    name: str,
    entries: dict[str, bytes | str | None],
    modes: dict[str, int] | None = None,
) -> Path:
    """Write a gzipped crate archive.

    String values become symlinks and entries without a value directories.
    """

    path = directory / name
    with tarfile.open(path, mode="w:gz") as archive:
        for member_name, value in entries.items():
            info = tarfile.TarInfo(member_name)
            info.mode = (modes or {}).get(member_name, 0o644)
            if value is None:
                info.type = tarfile.DIRTYPE
                archive.addfile(info)
            elif isinstance(value, str):
                info.type = tarfile.SYMTYPE
                info.linkname = value
                archive.addfile(info)
            else:
                info.size = len(value)
                archive.addfile(info, io.BytesIO(value))
    return path


def sources(**overrides: bytes | str | None) -> dict[str, bytes | str | None]:
    entries: dict[str, bytes | str | None] = {
        f"{ROOT}/Cargo.toml": MANIFEST,
        f"{ROOT}/Cargo.toml.orig": MANIFEST,
        f"{ROOT}/Cargo.lock": b"version = 4\n",
        f"{ROOT}/.cargo_vcs_info.json": b'{"git": {"sha1": "aaaa"}}\n',
        f"{ROOT}/src/lib.rs": SOURCE,
    }
    entries.update({f"{ROOT}/{name}": value for name, value in overrides.items()})
    return entries


class CompareCrateArchivesTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.directory = Path(self.temporary.name)
        self.expected = crate(self.directory, "expected.crate", sources())

    def tearDown(self):
        self.temporary.cleanup()

    def differences(self, entries, modes=None):
        actual = crate(self.directory, "actual.crate", entries, modes)
        return compare_crate_archives.differences(self.expected, actual)

    def test_ignores_regenerated_lock_file_and_vcs_info(self):
        regenerated = sources(
            **{
                "Cargo.lock": b'version = 4\n[[package]]\nname = "other"\n',
                ".cargo_vcs_info.json": b'{"git": {"sha1": "bbbb"}}\n',
            }
        )
        self.assertEqual(self.differences(regenerated), [])

    def test_compares_the_manifest_after_parsing(self):
        reformatted = b'[package]\nversion = "1.0.0"\nname = "example"\n'
        self.assertEqual(self.differences(sources(**{"Cargo.toml": reformatted})), [])
        changed = b'[package]\nname = "example"\nversion = "1.0.1"\n'
        self.assertEqual(
            self.differences(sources(**{"Cargo.toml": changed})),
            ["normalized Cargo.toml differs"],
        )

    def test_reports_changed_added_and_removed_sources(self):
        entries = sources(**{"src/lib.rs": b"pub fn answer() -> u32 { 41 }\n"})
        entries[f"{ROOT}/src/extra.rs"] = SOURCE
        del entries[f"{ROOT}/Cargo.toml.orig"]
        found = self.differences(entries)
        self.assertIn("contents differ: src/lib.rs", found)
        self.assertTrue(any(line.endswith(": Cargo.toml.orig") for line in found))
        self.assertTrue(any(line.endswith(": src/extra.rs") for line in found))

    def test_a_symlink_never_matches_a_file(self):
        self.assertEqual(
            self.differences(sources(**{"src/lib.rs": "../README.md"})),
            ["types differ: src/lib.rs (file != symlink)"],
        )
        # Also if the symlink's target equals the contents of the file.
        self.assertEqual(
            self.differences(sources(**{"src/lib.rs": SOURCE.decode()})),
            ["types differ: src/lib.rs (file != symlink)"],
        )
        self.assertEqual(
            self.differences(sources(**{"Cargo.lock": "/etc/passwd"})),
            ["types differ: Cargo.lock (file != symlink)"],
        )

    def test_compares_symlink_targets(self):
        self.expected = crate(
            self.directory, "expected.crate", sources(link="src/lib.rs")
        )
        self.assertEqual(self.differences(sources(link="src/lib.rs")), [])
        self.assertEqual(
            self.differences(sources(link="/etc/passwd")), ["contents differ: link"]
        )

    def test_reports_changed_executable_permissions(self):
        for name in ("src/lib.rs", "Cargo.toml", "Cargo.lock"):
            with self.subTest(name=name):
                self.assertEqual(
                    self.differences(sources(), {f"{ROOT}/{name}": 0o755}),
                    [f"executable permissions differ: {name}"],
                )
        # The umask of the packaging process does not matter.
        self.assertEqual(self.differences(sources(), {f"{ROOT}/src/lib.rs": 0o600}), [])
        with self.assertRaisesRegex(ValueError, "special permission bits"):
            self.differences(sources(), {f"{ROOT}/src/lib.rs": 0o4755})

    def test_reports_added_directories(self):
        entries = {ROOT: None, **sources(examples=None)}
        actual = self.directory / "actual.crate"
        self.assertEqual(self.differences(entries), [f"only in {actual}: examples"])

    def test_rejects_conflicting_entries(self):
        for entries in (
            # A directory and a file of the same name, in either order.
            {**sources(data=None), f"{ROOT}/./data": b""},
            {**sources(data=b""), f"{ROOT}/./data": None},
            {**sources(data=None), f"{ROOT}/./data": "src"},
            # A file below a file or a symlink, in either order.
            sources(**{"data": b"", "data/file": b""}),
            sources(**{"data/nested/file": b"", "data": b""}),
            sources(**{"data": "src", "data/file": b""}),
        ):
            with (
                self.subTest(entries=list(entries)),
                self.assertRaisesRegex(ValueError, "conflicting archive entry"),
            ):
                self.differences(entries)

    def test_rejects_hard_links_and_devices(self):
        for entry_type in (tarfile.LNKTYPE, tarfile.CHRTYPE, tarfile.FIFOTYPE):
            actual = self.directory / "actual.crate"
            with tarfile.open(actual, mode="w:gz") as archive:
                info = tarfile.TarInfo(f"{ROOT}/src/lib.rs")
                info.type = entry_type
                archive.addfile(info)
            with self.assertRaisesRegex(ValueError, "unsupported archive entry"):
                compare_crate_archives.differences(self.expected, actual)

    def test_crate_roots_must_match(self):
        renamed = {
            name.replace(ROOT, "example-1.0.1"): value
            for name, value in sources().items()
        }
        self.assertIn(
            f"crate roots differ: {ROOT} != example-1.0.1", self.differences(renamed)
        )

    def test_rejects_unsafe_or_rootless_archives(self):
        for entries in (
            {"../escape/Cargo.toml": MANIFEST},
            {"Cargo.toml": MANIFEST},
            {f"{ROOT}/Cargo.toml": MANIFEST, "other-1.0.0/Cargo.toml": MANIFEST},
            {f"{ROOT}/src/lib.rs": SOURCE},
        ):
            with self.assertRaises(ValueError):
                self.differences(entries)

    def test_command_exits_with_the_differences(self):
        actual = crate(
            self.directory, "actual.crate", sources(**{"src/lib.rs": b"changed\n"})
        )
        with self.assertRaises(SystemExit) as raised:
            compare_crate_archives.main([str(self.expected), str(actual)])
        self.assertIn("contents differ: src/lib.rs", str(raised.exception.code))
        with redirect_stdout(io.StringIO()) as output:
            status = compare_crate_archives.main(
                [str(self.expected), str(self.expected)]
            )
        self.assertEqual(status, 0)
        self.assertIn("packages the sources of", output.getvalue())


if __name__ == "__main__":
    unittest.main()
