"""Check that two `.crate` archives contain the same package sources.

Cargo embeds the source commit (`.cargo_vcs_info.json`) and a freshly resolved
`Cargo.lock` in every archive. That lock file differs between a multi-crate
`cargo package`, which resolves crates released together through a local
registry overlay, and a later single-crate `cargo publish`, which resolves them
from crates.io. The release jobs therefore compare the parsed, normalized
`Cargo.toml` and every other file byte for byte, as well as the type of every
entry, the targets of symlinks and the permissions of files and directories. The
directory entry of the archive root is optional. A crate is accepted exactly when its
published sources are unchanged.

Usage: compare_crate_archives.py EXPECTED ACTUAL
"""

from __future__ import annotations

import argparse
import os
import stat
import tarfile
import tomllib
from collections.abc import Collection, Mapping
from dataclasses import dataclass
from enum import Enum
from pathlib import Path, PurePosixPath

# Cargo regenerates these on every packaging run; the manifest is compared parsed.
GENERATED = {".cargo_vcs_info.json", "Cargo.lock"}
MANIFEST = "Cargo.toml"
# The path of the archive root relative to itself. Archives need no entry for it.
ARCHIVE_ROOT = "."


class EntryType(Enum):
    """The types of archive entries that a distribution may contain."""

    FILE = "file"
    SYMLINK = "symlink"
    DIRECTORY = "directory"


@dataclass(frozen=True)
class Entry:
    """An archive entry, apart from its timestamps and owner."""

    type: EntryType
    # The bytes of a file or the target of a symlink.
    content: bytes = b""
    # The POSIX permission bits. Those of a symlink have no meaning.
    permissions: int = 0


def permission_bits(archive: Path, name: str, mode: int) -> int:
    """Return the read, write and execute bits of a mode without special bits."""

    if mode & (stat.S_ISUID | stat.S_ISGID | stat.S_ISVTX):
        raise ValueError(f"{archive}: special permission bits of {name!r}")
    return mode & 0o777


def entry_path(archive: Path, name: str) -> PurePosixPath:
    """Return the normalized path of an archive entry, which must be relative."""

    path = PurePosixPath(name)
    if path.is_absolute() or ".." in path.parts or not path.parts:
        raise ValueError(f"{archive}: unsafe archive path {name!r}")
    return path


def add_entry(
    archive: Path, entries: dict[str, Entry], path: PurePosixPath, entry: Entry
) -> None:
    """Add an entry, of which there must be one for each path."""

    name = path.as_posix()
    if name in entries:
        problem = "duplicate" if entries[name].type == entry.type else "conflicting"
        raise ValueError(f"{archive}: {problem} archive entry {name!r}")
    entries[name] = entry


def check_parents(archive: Path, entries: Mapping[str, Entry]) -> None:
    """Check that no entry lies below a file or a symlink."""

    for name in entries:
        for parent in PurePosixPath(name).parents:
            entry = entries.get(parent.as_posix())
            if entry is not None and entry.type != EntryType.DIRECTORY:
                raise ValueError(
                    f"{archive}: conflicting archive entry {name!r} "
                    f"below the {entry.type.value} {parent.as_posix()!r}"
                )


def read_archive(path: Path) -> tuple[str, dict[str, Entry]]:
    """Return the name of a source archive's root directory and the entries by their path
    relative to it. An entry of the root itself is `ARCHIVE_ROOT`.
    """

    entries: dict[str, Entry] = {}
    roots = set()
    with tarfile.open(path, mode="r:gz") as archive:
        for member in archive:
            name = entry_path(path, member.name)
            roots.add(name.parts[0])
            if len(name.parts) < 2 and not member.isdir():
                raise ValueError(f"{path}: {member.name!r} is outside the archive root")
            if member.isdir():
                permissions = permission_bits(path, member.name, member.mode)
                entry = Entry(EntryType.DIRECTORY, permissions=permissions)
            elif member.issym():
                entry = Entry(EntryType.SYMLINK, os.fsencode(member.linkname))
            elif member.isfile():
                stream = archive.extractfile(member)
                if stream is None:
                    raise ValueError(f"{path}: cannot read {member.name!r}")
                permissions = permission_bits(path, member.name, member.mode)
                entry = Entry(EntryType.FILE, stream.read(), permissions)
            else:
                raise ValueError(f"{path}: unsupported archive entry {member.name!r}")
            add_entry(path, entries, PurePosixPath(*name.parts[1:]), entry)
    if len(roots) != 1:
        raise ValueError(f"{path}: expected one archive root, found {sorted(roots)}")
    check_parents(path, entries)
    return roots.pop(), entries


def read_crate(path: Path) -> tuple[str, dict[str, Entry]]:
    """Read a `.crate` archive, which must contain a regular manifest."""

    root, entries = read_archive(path)
    manifest = entries.get(MANIFEST)
    if manifest is None or manifest.type != EntryType.FILE:
        raise ValueError(f"{path}: the archive has no regular {MANIFEST}")
    return root, entries


def entry_differences(
    expected: Path,
    expected_entries: Mapping[str, Entry],
    actual: Path,
    actual_entries: Mapping[str, Entry],
    regenerated: Collection[str] = (),
) -> list[str]:
    """Describe how the entries of two archives differ.

    The contents of regenerated files can differ, and either archive can lack them. An
    entry of another type is never a regenerated file. Either archive can also lack the
    entry of its root directory.
    """

    expected_names = expected_entries.keys()
    actual_names = actual_entries.keys()
    optional = {ARCHIVE_ROOT} | {
        name
        for entries in (expected_entries, actual_entries)
        for name, entry in entries.items()
        if name in regenerated and entry.type == EntryType.FILE
    }
    found = [
        *(
            f"only in {expected}: {name}"
            for name in sorted(expected_names - actual_names - optional)
        ),
        *(
            f"only in {actual}: {name}"
            for name in sorted(actual_names - expected_names - optional)
        ),
    ]
    for name in sorted(expected_names & actual_names):
        expected_entry, actual_entry = expected_entries[name], actual_entries[name]
        if expected_entry.type != actual_entry.type:
            found.append(
                f"types differ: {name} "
                f"({expected_entry.type.value} != {actual_entry.type.value})"
            )
            continue
        is_regenerated = name in regenerated and expected_entry.type == EntryType.FILE
        if not is_regenerated and expected_entry.content != actual_entry.content:
            found.append(f"contents differ: {name}")
        if expected_entry.permissions != actual_entry.permissions:
            found.append(
                f"permissions differ: {name} "
                f"({expected_entry.permissions:04o} != {actual_entry.permissions:04o})"
            )
    return found


def differences(expected: Path, actual: Path) -> list[str]:
    """Describe how the package sources of two archives differ, if at all."""

    expected_root, expected_entries = read_crate(expected)
    actual_root, actual_entries = read_crate(actual)
    found = []
    if expected_root != actual_root:
        found.append(f"crate roots differ: {expected_root} != {actual_root}")
    if tomllib.loads(expected_entries[MANIFEST].content.decode()) != tomllib.loads(
        actual_entries[MANIFEST].content.decode()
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
