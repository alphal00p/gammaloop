"""Check that two `.crate` archives contain the same package sources.

Cargo embeds the source commit (`.cargo_vcs_info.json`) and a freshly resolved
`Cargo.lock` in every archive. That lock file differs between a multi-crate
`cargo package`, which resolves crates released together through a local
registry overlay, and a later single-crate `cargo publish`, which resolves them
from crates.io. The release jobs therefore compare the parsed, normalized
`Cargo.toml` and every other file byte for byte, so a crate is accepted
exactly when its published sources are unchanged.

Usage: compare_crate_archives.py EXPECTED ACTUAL
"""

from __future__ import annotations

import argparse
import tarfile
import tomllib
from collections.abc import Collection, Mapping
from pathlib import Path, PurePosixPath

# Cargo regenerates these on every packaging run; the manifest is compared parsed.
GENERATED = {".cargo_vcs_info.json", "Cargo.lock"}
MANIFEST = "Cargo.toml"


def read_archive(path: Path) -> tuple[str, dict[str, bytes | str]]:
    """Return a source archive's root directory and its files and symlinks below it.

    Regular files map to their bytes and symlinks to their target string, so a
    file and a symlink never compare equal.
    """

    entries: dict[str, bytes | str] = {}
    roots = set()
    with tarfile.open(path, mode="r:gz") as archive:
        for member in archive:
            name = PurePosixPath(member.name)
            if name.is_absolute() or ".." in name.parts or not name.parts:
                raise ValueError(f"{path}: unsafe archive path {member.name!r}")
            roots.add(name.parts[0])
            relative = PurePosixPath(*name.parts[1:]).as_posix()
            if member.isdir():
                continue
            if len(name.parts) < 2:
                raise ValueError(f"{path}: {member.name!r} is outside the archive root")
            if relative in entries:
                raise ValueError(f"{path}: duplicate archive entry {member.name!r}")
            if member.issym():
                entries[relative] = member.linkname
            elif member.isfile():
                stream = archive.extractfile(member)
                if stream is None:
                    raise ValueError(f"{path}: cannot read {member.name!r}")
                entries[relative] = stream.read()
            else:
                raise ValueError(f"{path}: unsupported archive entry {member.name!r}")
    if len(roots) != 1:
        raise ValueError(f"{path}: expected one archive root, found {sorted(roots)}")
    return roots.pop(), entries


def read_crate(path: Path) -> tuple[str, dict[str, bytes | str]]:
    """Read a `.crate` archive, which must contain a regular manifest."""

    root, entries = read_archive(path)
    manifest = entries.get(MANIFEST)
    if manifest is None or isinstance(manifest, str):
        raise ValueError(f"{path}: the archive has no regular {MANIFEST}")
    return root, entries


def entry_differences(
    expected: Path,
    expected_entries: Mapping[str, bytes | str],
    actual: Path,
    actual_entries: Mapping[str, bytes | str],
    ignored: Collection[str] = (),
) -> list[str]:
    """Describe how the entries of two archives differ, apart from ignored names."""

    expected_names = expected_entries.keys() - ignored
    actual_names = actual_entries.keys() - ignored
    return [
        *(
            f"only in {expected}: {name}"
            for name in sorted(expected_names - actual_names)
        ),
        *(
            f"only in {actual}: {name}"
            for name in sorted(actual_names - expected_names)
        ),
        *(
            f"contents differ: {name}"
            for name in sorted(expected_names & actual_names)
            if expected_entries[name] != actual_entries[name]
        ),
    ]


def differences(expected: Path, actual: Path) -> list[str]:
    """Describe how the package sources of two archives differ, if at all."""

    expected_root, expected_entries = read_crate(expected)
    actual_root, actual_entries = read_crate(actual)
    found = []
    if expected_root != actual_root:
        found.append(f"crate roots differ: {expected_root} != {actual_root}")
    if tomllib.loads(expected_entries[MANIFEST].decode()) != tomllib.loads(
        actual_entries[MANIFEST].decode()
    ):
        found.append(f"normalized {MANIFEST} differs")
    found.extend(
        entry_differences(
            expected, expected_entries, actual, actual_entries, GENERATED | {MANIFEST}
        )
    )
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("expected", type=Path, help="the reference .crate archive")
    parser.add_argument("actual", type=Path, help="the .crate archive to check")
    args = parser.parse_args(argv)
    try:
        found = differences(args.expected, args.actual)
    except (OSError, tarfile.TarError, ValueError, tomllib.TOMLDecodeError) as error:
        raise SystemExit(f"cannot compare crate archives: {error}") from None
    if found:
        raise SystemExit(
            f"{args.actual} does not package the sources of {args.expected}:\n"
            + "\n".join(f"  {line}" for line in found)
        )
    print(f"{args.actual} packages the sources of {args.expected}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
