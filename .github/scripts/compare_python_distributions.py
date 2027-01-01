"""Check that two directories hold the same Python distributions.

A retried release finds wheels and a source distribution in the existing GitHub
release, which PyPI then receives. Their `SHA256SUMS` only shows that they agree
with each other, so the release job compares them with the distributions that the
run built and gated from the release commit. Every file must be equal, including
the compiled extension, as must the type of every entry, the targets of symlinks
and the permissions of files and directories. Only the order, timestamps, owners and
compression of the archive entries are ignored.

Installers look up the metadata of a wheel by the exact names of its entries, so
every name must be in its normal form.

Usage: compare_python_distributions.py EXPECTED_DIRECTORY ACTUAL_DIRECTORY
"""

from __future__ import annotations

import argparse
import stat
import tarfile
import zipfile
import zlib
from pathlib import Path, PurePosixPath

from compare_crate_archives import (
    Entry,
    EntryType,
    add_entry,
    check_parents,
    entry_differences,
    entry_path,
    permission_bits,
    read_archive,
)

SDIST_SUFFIX = ".tar.gz"
WHEEL_SUFFIX = ".whl"


def wheel_entry_path(wheel: Path, member: zipfile.ZipInfo) -> PurePosixPath:
    """Return the path of a wheel entry, whose stored name must be in normal form."""

    # `filename` ends at the first null character of the stored name.
    name = member.orig_filename
    path = entry_path(wheel, name)
    normal_name = f"{path}/" if member.is_dir() else str(path)
    if name != normal_name or "\\" in name or "\0" in name:
        raise ValueError(f"{wheel}: archive path {name!r} is not in normal form")
    return path


def read_wheel(path: Path) -> dict[str, Entry]:
    """Return the entries of a wheel."""

    entries: dict[str, Entry] = {}
    with zipfile.ZipFile(path) as archive:
        for member in archive.infolist():
            name = member.orig_filename
            entry_name = wheel_entry_path(path, member)
            content = archive.read(member)
            # The POSIX mode, or zero if the archiver did not store one.
            mode = member.external_attr >> 16
            file_type = stat.S_IFMT(mode)
            # Extractors tell directories by the trailing slash alone.
            if member.is_dir() and file_type in (0, stat.S_IFDIR) and not content:
                permissions = permission_bits(path, name, mode or 0o755)
                entry = Entry(EntryType.DIRECTORY, permissions=permissions)
            elif not member.is_dir() and file_type in (0, stat.S_IFREG):
                permissions = permission_bits(path, name, mode or 0o644)
                entry = Entry(EntryType.FILE, content, permissions)
            elif not member.is_dir() and file_type == stat.S_IFLNK:
                entry = Entry(EntryType.SYMLINK, content)
            else:
                raise ValueError(f"{path}: unsupported archive entry {name!r}")
            add_entry(path, entries, entry_name, entry)
    check_parents(path, entries)
    return entries


def distributions(directory: Path) -> dict[str, Path]:
    """Return the wheels and source distributions of a directory by file name."""

    found = {
        path.name: path
        for path in directory.iterdir()
        if path.name.endswith((WHEEL_SUFFIX, SDIST_SUFFIX))
    }
    if not found:
        raise ValueError(f"{directory}: no Python distributions")
    return found


def differences(expected: Path, actual: Path) -> list[str]:
    """Describe how two distributions with the same file name differ, if at all."""

    if expected.name.endswith(WHEEL_SUFFIX):
        return entry_differences(
            expected, read_wheel(expected), actual, read_wheel(actual)
        )
    expected_root, expected_entries = read_archive(expected)
    actual_root, actual_entries = read_archive(actual)
    found = []
    if expected_root != actual_root:
        found.append(f"archive roots differ: {expected_root} != {actual_root}")
    return found + entry_differences(expected, expected_entries, actual, actual_entries)


def directory_differences(expected: Path, actual: Path) -> list[str]:
    """Describe how the distributions of two directories differ, if at all."""

    expected_files = distributions(expected)
    actual_files = distributions(actual)
    found = [
        *(
            f"only in {expected}: {name}"
            for name in sorted(expected_files.keys() - actual_files.keys())
        ),
        *(
            f"only in {actual}: {name}"
            for name in sorted(actual_files.keys() - expected_files.keys())
        ),
    ]
    for name in sorted(expected_files.keys() & actual_files.keys()):
        found.extend(
            f"{name}: {line}"
            for line in differences(expected_files[name], actual_files[name])
        )
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("expected", type=Path, help="the newly built distributions")
    parser.add_argument("actual", type=Path, help="the distributions to check")
    args = parser.parse_args(argv)
    try:
        found = directory_differences(args.expected, args.actual)
    except (
        OSError,
        EOFError,
        tarfile.TarError,
        zipfile.BadZipFile,
        zlib.error,
        ValueError,
    ) as error:
        raise SystemExit(f"cannot compare Python distributions: {error}") from None
    if found:
        raise SystemExit(
            f"{args.actual} does not hold the Python distributions of {args.expected}:\n"
            + "\n".join(f"  {line}" for line in found)
        )
    print(f"{args.actual} holds the Python distributions of {args.expected}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
