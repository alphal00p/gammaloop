#!/usr/bin/env python3
"""Validate, version, stage and submit the repository's Typst packages.

The repository develops three Typst packages beside the Rust code that builds
their WebAssembly plugins. ``PACKAGES`` is their single description: where each
package lives, which Cargo manifest versions it, which plugin assets it ships,
which public crates release it, which standalone repository mirrors it, and
which sibling package sources it imports.

- ``validate`` checks packages against their Cargo versions and the Typst
  Universe submission rules.
- ``sync-versions`` copies every Cargo version into its ``typst.toml``.
- ``stage`` writes packages into a Typst package directory, laid out as
  ``DIR/<namespace>/<name>/<version>`` like Typst's ``--package-path`` and the
  ``packages`` directory of ``typst/packages``. A staged package leaves out the
  development directories that Typst Universe does not accept, keeps the
  documentation files that its ``exclude`` list leaves out of the downloaded
  bundle, and imports its sibling packages from the target namespace.
- ``rewrite-imports`` applies that import rewrite in place to a complete copy
  of a package, such as its standalone mirror.
- ``smoke-test`` compiles, for each package, a document that imports the
  staged package and calls its plugin.
- ``universe-plan`` stages packages into a checkout of ``typst/packages`` and
  prints, as JSON, which are ready to submit, already published or waiting for
  a dependency to be published.
- ``list`` prints the name of every package.

Usage:
  typst_packages.py validate [--root PATH] (--all | PACKAGE...)
  typst_packages.py sync-versions [--root PATH]
  typst_packages.py stage --namespace NAMESPACE --output DIR
      [--kurvst-version VERSION] [--root PATH] (--all | PACKAGE...)
  typst_packages.py rewrite-imports --package NAME --namespace NAMESPACE
      --directory DIR [--kurvst-version VERSION] [--root PATH]
  typst_packages.py smoke-test --namespace NAMESPACE --package-path DIR
      [--typst PATH] [--root PATH] (--all | PACKAGE...)
  typst_packages.py universe-plan --universe-repo PATH --source-url URL
      [--kurvst-version VERSION] [--root PATH] (--all | PACKAGE...)
  typst_packages.py list
"""

from __future__ import annotations

import argparse
import dataclasses
import filecmp
import fnmatch
import json
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path, PurePosixPath
from typing import Any

NAMESPACES = ("local", "preview")
STABLE_SEMVER = re.compile(r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)")
# Manifest fields Typst Universe requires, with the repository and minimum
# compiler that every package of this repository declares.
REQUIRED_FIELDS = (
    "entrypoint",
    "authors",
    "license",
    "description",
    "repository",
    "compiler",
)
# Files Typst Universe requires in every package, which `exclude` must keep.
REQUIRED_FILES = ("LICENSE", "README.md")
# Top-level directories that Typst Universe asks submitters not to commit.
UNPUBLISHED_DIRECTORIES = frozenset({".git", "benches", "tests"})
WASM_MAGIC = b"\0asm"
PLUGIN_LIMIT = 10 * 1024 * 1024
# Typst Universe size limits. The bundle that the compiler downloads leaves out
# the `exclude`d files; the archive holds every submitted file.
BUNDLE_LIMIT = 15 * 1024 * 1024
ARCHIVE_LIMIT = 30 * 1024 * 1024
UNIVERSE_NAMESPACE = PurePosixPath("packages/preview")
READY = "ready"
ALREADY_PUBLISHED = "already-published"
BLOCKED = "blocked-on-dependency"


class TypstPackageError(RuntimeError):
    """A Typst package does not satisfy a packaging or submission invariant."""


def _mib(size: int) -> str:
    return f"{size / 1024 / 1024:.1f} MiB"


def _load_toml(path: Path) -> dict[str, Any]:
    try:
        with path.open("rb") as source:
            return tomllib.load(source)
    except (OSError, tomllib.TOMLDecodeError) as error:
        raise TypstPackageError(f"cannot read {path}: {error}") from None


def _excluded(path: PurePosixPath, patterns: Iterable[str]) -> bool:
    """Return whether a gitignore-style `exclude` pattern matches `path`.

    As in Typst, a pattern without a slash matches a file or directory at any
    depth, a leading or inner slash anchors it to the package root, and a
    trailing slash matches only directories. Negated patterns are rejected
    rather than matched approximately.
    """
    parts = path.parts
    for pattern in patterns:
        if pattern.startswith("!"):
            raise TypstPackageError(f"unsupported exclude pattern {pattern!r}")
        directory_only = pattern.endswith("/")
        body = pattern.strip("/")
        anchored = pattern.startswith("/") or "/" in body
        for depth in range(1, len(parts) + 1):
            if directory_only and depth == len(parts):
                continue
            candidate = "/".join(parts[:depth]) if anchored else parts[depth - 1]
            if fnmatch.fnmatchcase(candidate, body):
                return True
    return False


@dataclasses.dataclass(frozen=True)
class PackageFile:
    """A file of a staged package, relative to its root."""

    path: PurePosixPath
    size: int
    # Left out of the bundle that the compiler downloads.
    excluded: bool


@dataclasses.dataclass(frozen=True)
class WorkspaceImport:
    """A package file's import of a sibling package's sources.

    The relative import only resolves inside the repository, so staging
    rewrites it to import the sibling package from the target namespace.
    """

    file: PurePosixPath
    package: str
    target: str

    @staticmethod
    def line(target: str) -> str:
        return f'#import "{target}": *'

    def spec(self, namespace: str, version: str) -> str:
        """The package import of the sibling package in `namespace`."""
        return f"@{namespace}/{self.package}:{version}"

    def rewrite(self, directory: Path, target: str) -> None:
        """Replace the relative import line in a copy of the package."""
        path = directory / self.file
        lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
        expected = self.line(self.target)
        matches = [
            index for index, line in enumerate(lines) if line.rstrip("\r\n") == expected
        ]
        if len(matches) != 1:
            raise TypstPackageError(
                f"{path} must contain the line {expected!r} exactly once"
            )
        index = matches[0]
        ending = lines[index][len(expected) :]
        lines[index] = self.line(target) + ending
        path.write_text("".join(lines), encoding="utf-8")


@dataclasses.dataclass(frozen=True)
class TypstPackage:
    name: str
    source: PurePosixPath
    # The Cargo manifest and key that hold the package version.
    version_manifest: PurePosixPath
    version_key: tuple[str, ...]
    # WebAssembly assets that the package loads, relative to its root.
    plugins: tuple[str, ...]
    # Typst code that calls the plugin, with the package imported under its name.
    smoke: str
    # The public crate that builds the plugin, if any; its release submits the package.
    crate: str | None = None
    # Other public crates whose published packages embed this package.
    embedded_by: tuple[str, ...] = ()
    # The standalone GitHub repository that mirrors the package source.
    mirror: str | None = None
    workspace_imports: tuple[WorkspaceImport, ...] = ()

    @property
    def manifest_path(self) -> PurePosixPath:
        return self.source / "typst.toml"

    def manifest(self, root: Path) -> dict[str, Any]:
        """Return the `[package]` table of the package manifest."""
        package = _load_toml(root / self.manifest_path).get("package")
        if not isinstance(package, dict):
            raise TypstPackageError(f"{self.manifest_path} has no [package] table")
        return package

    def version(self, root: Path) -> str:
        version = self.manifest(root).get("version")
        if not isinstance(version, str) or not STABLE_SEMVER.fullmatch(version):
            raise TypstPackageError(
                f"{self.manifest_path} must have a stable SemVer version, "
                f"found {version!r}"
            )
        return version

    def cargo_version(self, root: Path) -> str:
        value: Any = _load_toml(root / self.version_manifest)
        for key in self.version_key:
            value = value.get(key) if isinstance(value, dict) else None
        if not isinstance(value, str):
            raise TypstPackageError(
                f"{self.version_manifest} has no {'.'.join(self.version_key)} string"
            )
        return value

    def import_versions(
        self, root: Path, dependency_versions: Mapping[str, str]
    ) -> dict[WorkspaceImport, str]:
        """Return the sibling package version that each sibling import resolves to.

        A version in `dependency_versions` overrides the sibling's own version.
        """
        versions = {}
        for item in self.workspace_imports:
            version = dependency_versions.get(item.package) or find(
                item.package
            ).version(root)
            if not STABLE_SEMVER.fullmatch(version):
                raise TypstPackageError(
                    f"{item.package} version must be a stable SemVer, found {version!r}"
                )
            versions[item] = version
        return versions

    def rewrite_imports(
        self,
        root: Path,
        directory: Path,
        namespace: str,
        dependency_versions: Mapping[str, str],
    ) -> None:
        """Rewrite the sibling imports of a package copy to `namespace` imports."""
        if namespace not in NAMESPACES:
            raise TypstPackageError(f"unknown Typst namespace {namespace!r}")
        for item, version in self.import_versions(root, dependency_versions).items():
            item.rewrite(directory, item.spec(namespace, version))

    def files(self, directory: Path, manifest: Mapping[str, Any]) -> list[PackageFile]:
        """List the files that staging copies from a package directory."""
        exclude = manifest.get("exclude", [])
        if not isinstance(exclude, list) or not all(
            isinstance(pattern, str) for pattern in exclude
        ):
            raise TypstPackageError(f"{self.manifest_path} exclude must list strings")
        files = []
        for path in sorted(directory.rglob("*")):
            relative = PurePosixPath(path.relative_to(directory).as_posix())
            if relative.parts[0] in UNPUBLISHED_DIRECTORIES or not path.is_file():
                continue
            files.append(
                PackageFile(relative, path.stat().st_size, _excluded(relative, exclude))
            )
        return files

    def check_size(self, files: Sequence[PackageFile]) -> None:
        bundle = sum(file.size for file in files if not file.excluded)
        archive = sum(file.size for file in files)
        if bundle >= BUNDLE_LIMIT:
            raise TypstPackageError(
                f"{self.name} bundle is {_mib(bundle)}; Typst Universe accepts "
                f"less than {_mib(BUNDLE_LIMIT)}"
            )
        if archive >= ARCHIVE_LIMIT:
            raise TypstPackageError(
                f"{self.name} archive is {_mib(archive)}; Typst Universe accepts "
                f"less than {_mib(ARCHIVE_LIMIT)}"
            )

    def validate(self, root: Path) -> None:
        """Check the package source against its Cargo version and Typst Universe."""
        directory = root / self.source
        manifest = self.manifest(root)
        if manifest.get("name") != self.name:
            raise TypstPackageError(
                f"{self.manifest_path} must name the package {self.name!r}, "
                f"found {manifest.get('name')!r}"
            )
        version = self.version(root)
        cargo_version = self.cargo_version(root)
        if version != cargo_version:
            raise TypstPackageError(
                f"{self.manifest_path} has version {version}, but "
                f"{self.version_manifest} has {cargo_version}; run "
                "typst_packages.py sync-versions"
            )
        for field in REQUIRED_FIELDS:
            value = manifest.get(field)
            if field == "authors":
                present = isinstance(value, list) and bool(value)
                values = value if present else []
            else:
                present, values = True, [value]
            if not present or not all(
                isinstance(item, str) and item.strip() for item in values
            ):
                kind = "list of authors" if field == "authors" else field
                raise TypstPackageError(
                    f"{self.manifest_path} must set a non-empty {kind}"
                )

        files = self.files(directory, manifest)
        by_path = {file.path: file for file in files}
        entrypoint = PurePosixPath(manifest["entrypoint"])
        required = [
            ("typst.toml", PurePosixPath("typst.toml")),
            ("entrypoint", entrypoint),
            *((name, PurePosixPath(name)) for name in REQUIRED_FILES),
            *(("plugin", PurePosixPath(name)) for name in self.plugins),
        ]
        for role, path in required:
            if path not in by_path:
                raise TypstPackageError(f"{self.name} has no {role} {path}")
            if by_path[path].excluded:
                raise TypstPackageError(
                    f"{self.manifest_path} must not exclude its {role} {path}"
                )
        for name in self.plugins:
            path = directory / name
            size = by_path[PurePosixPath(name)].size
            if size == 0:
                raise TypstPackageError(f"{self.source / name} is empty")
            if size >= PLUGIN_LIMIT:
                raise TypstPackageError(
                    f"{self.source / name} is {_mib(size)}; every Typst plugin "
                    f"asset must stay below {_mib(PLUGIN_LIMIT)}"
                )
            if path.suffix == ".wasm":
                with path.open("rb") as asset:
                    if asset.read(len(WASM_MAGIC)) != WASM_MAGIC:
                        raise TypstPackageError(
                            f"{self.source / name} is not a WebAssembly module"
                        )
        for item in self.workspace_imports:
            path = directory / item.file
            expected = item.line(item.target)
            if not path.is_file():
                raise TypstPackageError(f"{self.name} has no {item.file}")
            lines = path.read_text(encoding="utf-8").splitlines()
            if lines.count(expected) != 1:
                raise TypstPackageError(
                    f"{self.source / item.file} must import {item.package} "
                    f"exactly once as {expected!r}"
                )
        self.check_size(files)

    def sync_version(self, root: Path) -> bool:
        """Set the manifest version to the Cargo version; return whether it changed.

        Only the `version` line of the `[package]` table changes, so formatting
        and comments elsewhere in the manifest stay as they are.
        """
        target = self.cargo_version(root)
        path = root / self.manifest_path
        lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
        table = None
        matches = []
        for index, line in enumerate(lines):
            header = re.match(r"\s*\[\[?([^\[\]]+)\]\]?\s*(#.*)?$", line)
            if header:
                table = header.group(1).strip()
                continue
            if table == "package":
                version = re.match(
                    r'(\s*version\s*=\s*)"([^"]*)"(.*)$', line, re.DOTALL
                )
                if version:
                    matches.append((index, version))
        if len(matches) != 1:
            raise TypstPackageError(
                f"{self.manifest_path} must set version exactly once in [package]"
            )
        index, version = matches[0]
        if version.group(2) == target:
            return False
        lines[index] = f'{version.group(1)}"{target}"{version.group(3)}'
        path.write_text("".join(lines), encoding="utf-8")
        if self.version(root) != target:
            raise TypstPackageError(f"failed to set {self.manifest_path} version")
        return True

    def stage(
        self,
        root: Path,
        output: Path,
        namespace: str,
        dependency_versions: Mapping[str, str],
    ) -> list[PackageFile]:
        """Validate the package and write it to the package directory `output`."""
        self.validate(root)
        if output.exists():
            raise TypstPackageError(f"{output} already exists")
        source = root / self.source
        manifest = self.manifest(root)
        for file in self.files(source, manifest):
            destination = output / file.path
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source / file.path, destination)
        self.rewrite_imports(root, output, namespace, dependency_versions)
        staged = self.files(output, manifest)
        self.check_size(staged)
        return staged

    def smoke_document(self, namespace: str, version: str) -> str:
        return (
            f'#import "@{namespace}/{self.name}:{version}" as {self.name}\n{self.smoke}'
        )

    def pull_request_body(
        self,
        root: Path,
        source_url: str,
        import_versions: Mapping[WorkspaceImport, str],
        *,
        new: bool,
    ) -> str:
        """Describe a submission in the shape of the typst/packages template."""
        manifest = self.manifest(root)
        provenance = (
            f"Submitted by the GammaLoop release automation from "
            f"[`{self.source}`]({source_url.rstrip('/')}/{self.source})"
        )
        rewrites = [
            f"`{item.file}` imports `{item.spec('preview', version)}`"
            for item, version in import_versions.items()
        ]
        if rewrites:
            provenance += f", where {', '.join(rewrites)}"
        naming = (
            "- [ ] selected a name that isn't the most obvious or canonical name "
            "for what the package does\n"
            "  - Explanation: to be completed by the maintainer before this "
            "draft is marked ready\n"
            if new
            else ""
        )
        return (
            f"Description: {manifest['description']}\n\n"
            f"{provenance}. The package was validated and its plugin was "
            "compiled in a smoke test before submission.\n\n"
            "I have read and followed the submission guidelines and, in particular, I\n"
            f"{naming}"
            "- [x] added a `typst.toml` file with all required keys\n"
            "- [x] added a `README.md` with documentation for my package\n"
            "- [x] have chosen a license and added a `LICENSE` file\n"
            "- [x] tested my package locally on my system and it worked\n"
            "- [x] `exclude`d PDFs or README images, if any, but not the LICENSE\n"
        )


PACKAGES = (
    TypstPackage(
        name="kurvst",
        source=PurePosixPath("crates/kurvst/typst"),
        version_manifest=PurePosixPath("crates/kurvst/Cargo.toml"),
        version_key=("package", "version"),
        plugins=("kurvst.wasm",),
        smoke=(
            "#let path = kurvst.from-cubic((\n"
            "  start: (0, 0), control-start: (1, 0.7), control-end: (2.2, -0.7), end: (3.3, 0),\n"
            "))\n"
            "#assert(kurvst.length(path) > 3.3)\n"
            "#kurvst.parallel(path, distance: 0.18)\n"
        ),
        crate="kurvst",
        embedded_by=("clinnet", "gammaloop-api"),
        mirror="lcnbr/kurvst",
    ),
    TypstPackage(
        name="linnest",
        source=PurePosixPath("crates/linnest/typst"),
        version_manifest=PurePosixPath("crates/linnest/Cargo.toml"),
        version_key=("package", "version"),
        plugins=("linnest.wasm", "ec-layout.wasm"),
        smoke=(
            '#for g in linnest.graph.parse("digraph { a -> b; b -> c; c -> a }") {\n'
            "  linnest.draw(linnest.layout(g))\n"
            "}\n"
        ),
        crate="linnest",
        embedded_by=("clinnet", "gammaloop-api"),
        mirror="lcnbr/linnest",
        workspace_imports=(
            WorkspaceImport(
                PurePosixPath("src/curve.typ"),
                "kurvst",
                "../../../kurvst/typst/src/lib.typ",
            ),
        ),
    ),
    TypstPackage(
        name="tydenso",
        source=PurePosixPath("tydenso/typst"),
        version_manifest=PurePosixPath("tydenso/Cargo.toml"),
        version_key=("workspace", "package", "version"),
        plugins=("tydenso-inflate.wasm", "tydenso.wasm.zlib"),
        smoke=(
            "#let V = tydenso.mink(4)\n"
            '#let p = tydenso.vector("p")\n'
            "$ #tydenso.to-typst(p(tydenso.slot(V, 1))) $\n"
        ),
    ),
)


def find(name: str) -> TypstPackage:
    for candidate in PACKAGES:
        if candidate.name == name:
            return candidate
    raise TypstPackageError(
        f"unknown Typst package {name!r}; choose from "
        f"{', '.join(candidate.name for candidate in PACKAGES)}"
    )


def select(names: Iterable[str]) -> tuple[TypstPackage, ...]:
    """Return the named packages in registry order, which lists imports first."""
    selected = {find(name).name for name in names}
    return tuple(candidate for candidate in PACKAGES if candidate.name in selected)


def checked_by(crate: str | None) -> tuple[TypstPackage, ...]:
    """Return the packages that a release validates and smoke-tests.

    A full release (`crate` None) checks every package. A single-crate release
    checks the packages that its crate builds or embeds, with the packages they
    import.
    """
    if crate is None:
        return PACKAGES
    names = {
        candidate.name
        for candidate in PACKAGES
        if crate == candidate.crate or crate in candidate.embedded_by
    }
    while True:
        imported = {
            item.package
            for candidate in select(names)
            for item in candidate.workspace_imports
        }
        if imported <= names:
            return select(names)
        names |= imported


def submitted_by(crate: str | None) -> tuple[TypstPackage, ...]:
    """Return the packages that a release submits to Typst Universe.

    A full release submits every package; a single-crate release submits the
    package whose plugin its crate builds.
    """
    if crate is None:
        return PACKAGES
    return tuple(candidate for candidate in PACKAGES if candidate.crate == crate)


def stage(
    root: Path,
    packages: Iterable[TypstPackage],
    output: Path,
    namespace: str,
    dependency_versions: Mapping[str, str],
) -> list[Path]:
    """Stage packages into `output/<namespace>/<name>/<version>`."""
    staged = []
    for candidate in packages:
        destination = output / namespace / candidate.name / candidate.version(root)
        candidate.stage(root, destination, namespace, dependency_versions)
        staged.append(destination)
    return staged


def smoke_test(
    root: Path,
    packages: Iterable[TypstPackage],
    namespace: str,
    package_path: Path,
    typst: str,
) -> None:
    """Compile a document that imports each staged package and calls its plugin."""
    with tempfile.TemporaryDirectory() as directory:
        workdir = Path(directory)
        for candidate in packages:
            document = workdir / f"{candidate.name}.typ"
            document.write_text(
                candidate.smoke_document(namespace, candidate.version(root)),
                encoding="utf-8",
            )
            result = subprocess.run(
                [
                    typst,
                    "compile",
                    "--package-path",
                    str(package_path.resolve()),
                    "--root",
                    str(workdir),
                    str(document),
                    str(document.with_suffix(".pdf")),
                ],
                check=False,
                capture_output=True,
                text=True,
            )
            if result.returncode:
                raise TypstPackageError(
                    f"@{namespace}/{candidate.name} smoke test failed:\n"
                    f"{result.stderr.strip()}"
                )


def _same_tree(left: Path, right: Path) -> bool:
    def paths(directory: Path) -> list[PurePosixPath]:
        return sorted(
            PurePosixPath(path.relative_to(directory).as_posix())
            for path in directory.rglob("*")
            if path.is_file()
        )

    files = paths(left)
    return files == paths(right) and all(
        filecmp.cmp(left / file, right / file, shallow=False) for file in files
    )


def universe_plan(
    root: Path,
    packages: Iterable[TypstPackage],
    universe: Path,
    dependency_versions: Mapping[str, str],
    source_url: str,
) -> list[dict[str, Any]]:
    """Stage packages into a typst/packages checkout and return the submission plan.

    A version that typst/packages already contains must match the staged
    package exactly. A package whose sibling import names a version that
    typst/packages does not contain yet waits until that dependency's
    submission merges, so no submission can import an unpublished package.
    """
    plan: list[dict[str, Any]] = []
    # Versions staged by this plan, which typst/packages does not contain yet.
    submitted: dict[str, str] = {}
    for candidate in packages:
        version = candidate.version(root)
        relative = UNIVERSE_NAMESPACE / candidate.name / version
        target = universe / relative
        import_versions = candidate.import_versions(root, dependency_versions)
        entry: dict[str, Any] = {
            "name": candidate.name,
            "version": version,
            "path": relative.as_posix(),
            "branch": f"gammaloop-release/{candidate.name}-{version}",
            "title": f"{candidate.name}:{version}",
        }
        missing = {
            item: dependency
            for item, dependency in import_versions.items()
            if submitted.get(item.package) == dependency
            or not (
                universe / UNIVERSE_NAMESPACE / item.package / dependency / "typst.toml"
            ).is_file()
        }
        if target.exists():
            with tempfile.TemporaryDirectory() as directory:
                staged = Path(directory) / "package"
                candidate.stage(root, staged, "preview", dependency_versions)
                if not _same_tree(staged, target):
                    raise TypstPackageError(
                        f"typst/packages already contains {relative} with other "
                        f"contents; advance the {candidate.name} version"
                        + (
                            " or pass the dependency version it was published with"
                            if import_versions
                            else ""
                        )
                    )
            entry["status"] = ALREADY_PUBLISHED
            entry["message"] = f"typst/packages already contains {relative}"
        elif missing:
            reasons = []
            for item, dependency in missing.items():
                reason = (
                    f"imports {item.spec('preview', dependency)}, which "
                    "typst/packages does not contain yet"
                )
                if submitted.get(item.package) == dependency:
                    reason += " (submitted by this run)"
                reasons.append(reason)
            entry["status"] = BLOCKED
            entry["message"] = (
                f"{candidate.name} {version} {'; '.join(reasons)}. Once that "
                f"submission merges, rerun publish-typst.yml with "
                f"packages={candidate.name}"
            )
        else:
            new = not (universe / UNIVERSE_NAMESPACE / candidate.name).exists()
            candidate.stage(root, target, "preview", dependency_versions)
            submitted[candidate.name] = version
            entry["status"] = READY
            entry["message"] = f"staged {relative}"
            # A first submission needs the maintainer to explain the package
            # name, so it opens as a draft.
            entry["draft"] = new
            entry["body"] = candidate.pull_request_body(
                root, source_url, import_versions, new=new
            )
        plan.append(entry)
    return plan


def _packages(arguments: argparse.Namespace) -> tuple[TypstPackage, ...]:
    if arguments.all == bool(arguments.packages):
        raise TypstPackageError("name the packages or pass --all, but not both")
    return PACKAGES if arguments.all else select(arguments.packages)


def _dependency_versions(arguments: argparse.Namespace) -> dict[str, str]:
    return {"kurvst": arguments.kurvst_version} if arguments.kurvst_version else {}


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)

    def command(
        name: str, summary: str, *, selection: bool = True
    ) -> argparse.ArgumentParser:
        subparser = commands.add_parser(name, help=summary)
        subparser.add_argument("--root", type=Path, default=Path("."))
        if selection:
            subparser.add_argument("--all", action="store_true")
            subparser.add_argument("packages", nargs="*", metavar="PACKAGE")
        return subparser

    def dependency_version(subparser: argparse.ArgumentParser) -> None:
        subparser.add_argument(
            "--kurvst-version",
            default="",
            help="Kurvst version that Linnest imports; defaults to Kurvst's own version",
        )

    command("validate", "validate package sources")
    command("sync-versions", "copy Cargo versions into typst.toml", selection=False)
    stage_command = command("stage", "stage packages into a package directory")
    stage_command.add_argument("--namespace", choices=NAMESPACES, required=True)
    stage_command.add_argument("--output", type=Path, required=True)
    dependency_version(stage_command)
    rewrite_command = command(
        "rewrite-imports",
        "rewrite sibling imports in a complete package copy",
        selection=False,
    )
    rewrite_command.add_argument("--package", required=True)
    rewrite_command.add_argument("--namespace", choices=NAMESPACES, required=True)
    rewrite_command.add_argument("--directory", type=Path, required=True)
    dependency_version(rewrite_command)
    smoke_command = command("smoke-test", "compile staged packages")
    smoke_command.add_argument("--namespace", choices=NAMESPACES, required=True)
    smoke_command.add_argument("--package-path", type=Path, required=True)
    smoke_command.add_argument("--typst", default="typst")
    plan_command = command("universe-plan", "stage Typst Universe submissions")
    plan_command.add_argument("--universe-repo", type=Path, required=True)
    plan_command.add_argument(
        "--source-url",
        required=True,
        help="URL of the source tree, such as a GitHub tree URL of the release commit",
    )
    dependency_version(plan_command)
    command("list", "print every package name", selection=False)
    return parser


def main(argv: list[str] | None = None) -> int:
    arguments = _parser().parse_args(argv)
    root = arguments.root
    try:
        if arguments.command == "validate":
            for candidate in _packages(arguments):
                candidate.validate(root)
        elif arguments.command == "sync-versions":
            for candidate in PACKAGES:
                if candidate.sync_version(root):
                    print(candidate.manifest_path)
        elif arguments.command == "stage":
            for path in stage(
                root,
                _packages(arguments),
                arguments.output,
                arguments.namespace,
                _dependency_versions(arguments),
            ):
                print(path)
        elif arguments.command == "rewrite-imports":
            find(arguments.package).rewrite_imports(
                root,
                arguments.directory,
                arguments.namespace,
                _dependency_versions(arguments),
            )
        elif arguments.command == "smoke-test":
            smoke_test(
                root,
                _packages(arguments),
                arguments.namespace,
                arguments.package_path,
                arguments.typst,
            )
        elif arguments.command == "universe-plan":
            plan = universe_plan(
                root,
                _packages(arguments),
                arguments.universe_repo,
                _dependency_versions(arguments),
                arguments.source_url,
            )
            print(json.dumps(plan, indent=2))
        elif arguments.command == "list":
            for candidate in PACKAGES:
                print(candidate.name)
    except (TypstPackageError, OSError) as error:
        print(f"typst_packages: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
