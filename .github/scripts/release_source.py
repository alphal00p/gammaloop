#!/usr/bin/env python3
"""Select and validate the source of a release.

The Release workflow accepts two kinds of release:

- A full release, tagged ``vX.Y.Z``, publishes every crate of
  ``PUBLISH_CRATES``, the ``gammaloop`` Python distribution and the Zenodo
  families.
- A single-crate release, tagged ``<crate>-vX.Y.Z``, publishes one crate of
  ``PUBLISH_CRATES``. Its workspace dependencies must already be on crates.io.

``select`` turns a pushed tag or the dispatch inputs into a release and prints
the workflow outputs as ``key=value`` lines. A pushed tag that names no crate of
``PUBLISH_CRATES``, such as a documentation-only tag, selects nothing. Invalid
dispatch inputs and malformed release tags fail.

``validate`` checks the checked-out release commit before anything is built,
including the Typst packages that the release carries.

``integration-features`` prints, comma-separated, the optional features of a
crate that enable optional dependencies on other crates of ``PUBLISH_CRATES``.
A single-crate release also checks its packaged archive with them.

Usage:
  release_source.py select --event EVENT --ref-name REF [--version VERSION]
      [--crate CRATE] --publish-crates CRATES --docs-workflow PATH
  release_source.py validate --mode MODE --version VERSION [--crate CRATE]
      --publish-crates CRATES [--user-agent AGENT] [--root PATH]
  release_source.py integration-features --crate CRATE --publish-crates CRATES
      [--root PATH]
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import re
import subprocess
import sys
import tomllib
import urllib.error
import urllib.request
from collections.abc import Callable, Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any

import typst_packages
import zenodo

MONOREPO = "monorepo"
SINGLE_CRATE = "single-crate"
STABLE_SEMVER = re.compile(r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)")
WORKSPACE_HACK = "gammaloop-workspace-hack"
# Workspace packages that are never published. The validator checks this set
# against `publish = false` in the manifests and `release = false` in
# release-plz.toml.
PRIVATE_CRATES = frozenset(
    {
        "alphal00p-docs-builder",
        "alphal00p-docs-catalogs",
        "alphal00p-docs-examples",
        "alphal00p-docs-macros",
        "alphal00p-docs-python-exporter",
        "alphal00p-docs-schema",
        "feynkit-py",
        "gammaloop-integration-tests",
        WORKSPACE_HACK,
        "linnet-py",
    }
)
DEPENDENCY_KINDS = ("dependencies", "build-dependencies", "dev-dependencies")
CRATES_IO_API = "https://crates.io/api/v1/crates"


class ReleaseSourceError(RuntimeError):
    """The release source or request does not satisfy a release invariant."""


@dataclasses.dataclass(frozen=True)
class Selection:
    """The release a tag or dispatch requests."""

    mode: str
    version: str
    crate: str
    target_crates: tuple[str, ...]
    docs_snapshot: bool
    # Typst packages that the release checks, and those it submits to Typst Universe.
    typst_packages: tuple[str, ...] = ()
    typst_submissions: tuple[str, ...] = ()

    @property
    def tag(self) -> str:
        if self.mode == MONOREPO:
            return f"v{self.version}"
        return f"{self.crate}-v{self.version}"

    @property
    def release_name(self) -> str:
        """The tag message and GitHub release title."""
        if self.mode == MONOREPO:
            return f"GammaLoop {self.version}"
        return f"{self.crate} {self.version}"

    def outputs(self) -> dict[str, str]:
        return {
            "should-run": "true",
            "mode": self.mode,
            "crate": self.crate,
            "tag": self.tag,
            "version": self.version,
            "target-crates": " ".join(self.target_crates),
            "release-name": self.release_name,
            "docs-snapshot": "true" if self.docs_snapshot else "false",
            "typst-packages": " ".join(self.typst_packages),
            "typst-submissions": " ".join(self.typst_submissions),
        }


@dataclasses.dataclass(frozen=True)
class Package:
    """A workspace package manifest; `path` is relative to the workspace root."""

    path: Path
    manifest: dict[str, Any]

    @property
    def name(self) -> str:
        return self.manifest["package"]["name"]

    @property
    def version(self) -> str:
        return self.manifest["package"]["version"]


@dataclasses.dataclass(frozen=True)
class Workspace:
    root: Path
    manifest: dict[str, Any]
    packages: dict[str, Package]

    @property
    def dependencies(self) -> dict[str, Any]:
        return self.manifest["workspace"]["dependencies"]

    def versions(self) -> dict[str, str]:
        return {name: package.version for name, package in self.packages.items()}


@dataclasses.dataclass(frozen=True)
class RegistryVersion:
    """Whether crates.io lists a crate version, and whether it is yanked."""

    published: bool
    yanked: bool = False


RegistryLookup = Callable[[str, str], RegistryVersion]


def parse_publish_crates(value: str) -> tuple[str, ...]:
    """Return the crates of a whitespace-separated PUBLISH_CRATES list."""
    crates = tuple(value.split())
    if not crates:
        raise ReleaseSourceError("PUBLISH_CRATES is empty")
    if len(crates) != len(set(crates)):
        raise ReleaseSourceError("PUBLISH_CRATES lists a crate twice")
    return crates


def docs_tag_filters(workflow: str) -> list[str]:
    """Return the tag filters of a workflow's block-style `on.push.tags` trigger.

    This reads the plain YAML subset the documentation workflow uses, without a
    YAML parser: nested block mappings and one list item per line.
    """
    keys: list[tuple[int, str]] = []
    filters = []
    for line in workflow.splitlines():
        content = line.strip()
        if not content or content.startswith("#"):
            continue
        indent = len(line) - len(line.lstrip(" "))
        if content.startswith("- "):
            # A list may be indented at its key's level.
            while keys and keys[-1][0] > indent:
                keys.pop()
            if [key for _, key in keys] == ["on", "push", "tags"]:
                filters.append(_unquote(content[2:].strip()))
            continue
        while keys and keys[-1][0] >= indent:
            keys.pop()
        key, separator, value = content.partition(":")
        if not separator:
            continue
        key = _unquote(key.strip())
        if (
            [name for _, name in keys] == ["on", "push"]
            and key == "tags"
            and value.strip()
        ):
            raise ReleaseSourceError("tag filters must be listed one per line")
        if not value.strip():
            keys.append((indent, key))
    return filters


def _unquote(value: str) -> str:
    if len(value) >= 2 and value[0] == value[-1] and value[0] in "'\"":
        return value[1:-1]
    return value


def matches_tag_filter(tag: str, pattern: str) -> bool:
    """Return whether GitHub's push filter `pattern` matches `tag`.

    Supports literal characters, `*` (no `/`) and `**`; other filter syntax is
    rejected rather than matched approximately.
    """
    if pattern.startswith("!") or any(character in pattern for character in "?+[]"):
        raise ReleaseSourceError(f"unsupported tag filter {pattern!r}")
    expression = "".join(
        ".*" if part == "**" else "[^/]*" if part == "*" else re.escape(part)
        for part in re.split(r"(\*\*|\*)", pattern)
    )
    return re.fullmatch(expression, tag) is not None


def select(
    *,
    event: str,
    ref_name: str,
    requested_version: str,
    requested_crate: str,
    publish_crates: Sequence[str],
    docs_filters: Sequence[str],
) -> Selection | None:
    """Return the release that a workflow event requests, or None for no release."""

    def selection(mode: str, version: str, crate: str) -> Selection:
        target = tuple(publish_crates) if mode == MONOREPO else (crate,)
        released = None if mode == MONOREPO else crate
        partial = Selection(
            mode,
            version,
            crate,
            target,
            docs_snapshot=False,
            typst_packages=_names(typst_packages.checked_by(released)),
            typst_submissions=_names(typst_packages.submitted_by(released)),
        )
        docs = any(matches_tag_filter(partial.tag, pattern) for pattern in docs_filters)
        return dataclasses.replace(partial, docs_snapshot=docs)

    if event == "workflow_dispatch":
        version = requested_version.strip()
        if not STABLE_SEMVER.fullmatch(version):
            raise ReleaseSourceError(
                "version must be a stable SemVer such as 1.2.3, without the leading v"
            )
        crate = requested_crate.strip()
        if not crate:
            return selection(MONOREPO, version, "")
        if crate not in publish_crates:
            raise ReleaseSourceError(
                f"crate {crate!r} is not in PUBLISH_CRATES; leave it blank for a full "
                f"release or choose one of: {', '.join(publish_crates)}"
            )
        return selection(SINGLE_CRATE, version, crate)
    if event != "push":
        raise ReleaseSourceError(
            f"releases start from a tag push or a dispatch, not {event}"
        )

    tag = ref_name
    if re.match(r"v[0-9]", tag):
        version = tag.removeprefix("v")
        if not STABLE_SEMVER.fullmatch(version):
            raise ReleaseSourceError(
                "release tags must be stable SemVer tags such as v1.2.3"
            )
        return selection(MONOREPO, version, "")
    # The crate is everything before the final -v, as the documentation builder
    # reads snapshot tags: feynkit-viewer-v0.1.0 names feynkit-viewer, an
    # unknown prefix, not a malformed feynkit release.
    crate, separator, version = tag.rpartition("-v")
    if not separator or crate not in publish_crates:
        return None
    if not STABLE_SEMVER.fullmatch(version):
        raise ReleaseSourceError(
            f"{crate} release tags must be stable SemVer tags such as {crate}-v1.2.3"
        )
    return selection(SINGLE_CRATE, version, crate)


def _names(packages: Iterable[typst_packages.TypstPackage]) -> tuple[str, ...]:
    return tuple(package.name for package in packages)


def _load_toml(path: Path) -> dict[str, Any]:
    with path.open("rb") as source:
        return tomllib.load(source)


def load_workspace(root: Path) -> Workspace:
    """Read the root manifest and every workspace package manifest."""
    manifest_paths = sorted((root / "crates").glob("*/Cargo.toml"))
    manifest_paths.append(root / "tests/Cargo.toml")
    packages: dict[str, Package] = {}
    for path in manifest_paths:
        package = Package(path.relative_to(root), _load_toml(path))
        if package.name in packages:
            raise ReleaseSourceError(
                f"duplicate workspace package name: {package.name}"
            )
        packages[package.name] = package
    return Workspace(root, _load_toml(root / "Cargo.toml"), packages)


def publishes_to_crates_io(value: Any) -> bool:
    """Interpret a manifest's `publish` field for crates.io."""
    if value is False or value == []:
        return False
    return not isinstance(value, list) or "crates-io" in value


def check_package_sets(workspace: Workspace, publish_order: Sequence[str]) -> None:
    """Check PUBLISH_CRATES, the private crates and release-plz against the manifests."""
    actual_publish = {
        name
        for name, package in workspace.packages.items()
        if publishes_to_crates_io(package.manifest["package"].get("publish", True))
    }
    expected_publish = set(publish_order)
    if actual_publish != expected_publish:
        raise ReleaseSourceError(
            "crates.io allowlist mismatch; "
            f"missing={sorted(expected_publish - actual_publish)}, "
            f"unexpected={sorted(actual_publish - expected_publish)}"
        )
    actual_private = set(workspace.packages) - actual_publish
    if actual_private != PRIVATE_CRATES:
        raise ReleaseSourceError(
            f"private package set changed: expected={sorted(PRIVATE_CRATES)}, "
            f"actual={sorted(actual_private)}"
        )
    release_plz = _load_toml(workspace.root / "release-plz.toml")
    unreleased = {
        package["name"]
        for package in release_plz.get("package", [])
        if package.get("release") is False
    }
    if unreleased != PRIVATE_CRATES:
        raise ReleaseSourceError(
            "release-plz.toml must set release = false for exactly the private crates; "
            f"missing={sorted(PRIVATE_CRATES - unreleased)}, "
            f"unexpected={sorted(unreleased - PRIVATE_CRATES)}"
        )


def check_stable_versions(workspace: Workspace, crates: Iterable[str]) -> None:
    for name in crates:
        version = workspace.packages[name].version
        if not STABLE_SEMVER.fullmatch(version):
            raise ReleaseSourceError(
                f"{name} must have a stable Cargo SemVer, found {version!r}"
            )


def check_workspace_dependency_versions(workspace: Workspace) -> None:
    """Require a matching `version` beside every internal workspace dependency path."""
    versions = workspace.versions()
    for name, dependency in workspace.dependencies.items():
        if isinstance(dependency, dict) and "path" in dependency:
            target = dependency.get("package", name)
            if (
                target in versions
                and target != WORKSPACE_HACK
                and dependency.get("version") != versions[target]
            ):
                raise ReleaseSourceError(
                    f"workspace dependency {name} must carry "
                    f"version = {versions[target]!r} beside its path"
                )


def _dependency_tables(
    manifest: Mapping[str, Any],
) -> list[tuple[str, Mapping[str, Any]]]:
    tables = [(kind, manifest.get(kind, {})) for kind in DEPENDENCY_KINDS]
    for target in manifest.get("target", {}).values():
        if isinstance(target, dict):
            tables.extend((kind, target.get(kind, {})) for kind in DEPENDENCY_KINDS)
    return tables


def wildcard_requirement(requirement: str) -> bool:
    """Return whether a requirement accepts every version, which crates.io rejects."""
    comparators = [
        part.strip().lstrip("^~=<>").strip() for part in requirement.split(",")
    ]
    return all(
        not comparator
        or all(field in {"*", "x", "X"} for field in comparator.split("."))
        for comparator in comparators
    )


def check_dependencies(
    workspace: Workspace,
    crates: Iterable[str],
    publish_order: Sequence[str] | None = None,
) -> dict[str, dict[str, str]]:
    """Check what crates.io receives of each crate's dependencies.

    Returns each crate's internal path dependencies that stay in its published
    manifest, with the workspace version they require. With `publish_order`,
    also require every internal dependency to be published before its dependant.
    """
    versions = workspace.versions()
    position = {name: index for index, name in enumerate(publish_order or ())}
    internal: dict[str, dict[str, str]] = {}
    for name in crates:
        package = workspace.packages[name]
        path = package.path
        internal[name] = {}
        for kind, table in _dependency_tables(package.manifest):
            for dependency_name, dependency in table.items():
                if isinstance(dependency, str):
                    dependency = {"version": dependency}
                if not isinstance(dependency, dict):
                    raise ReleaseSourceError(
                        f"{path}: cannot read dependency {dependency_name}"
                    )
                inherited = dependency.get("workspace") is True
                source = (
                    workspace.dependencies.get(dependency_name)
                    if inherited
                    else dependency
                )
                if isinstance(source, str):
                    source = {"version": source}
                if not isinstance(source, dict):
                    raise ReleaseSourceError(
                        f"{path}: {dependency_name} has no workspace definition"
                    )
                versioned = "version" in source
                if (
                    kind == "dev-dependencies"
                    and not versioned
                    and ("path" in source or "git" in source)
                ):
                    # Cargo strips unversioned path and Git dev-dependencies on publish.
                    continue
                actual_name = dependency.get(
                    "package", source.get("package", dependency_name)
                )
                if actual_name in PRIVATE_CRATES and actual_name != WORKSPACE_HACK:
                    raise ReleaseSourceError(
                        f"{path}: published crate depends on private crate {actual_name}"
                    )
                if not versioned:
                    raise ReleaseSourceError(
                        f"{path}: {dependency_name} needs a registry version requirement"
                    )
                if wildcard_requirement(source["version"]):
                    raise ReleaseSourceError(
                        f"{path}: {dependency_name} has the wildcard requirement "
                        f"{source['version']!r}, which crates.io rejects"
                    )
                if actual_name not in versions or actual_name == WORKSPACE_HACK:
                    continue
                if "path" not in source:
                    continue
                if source["version"] != versions[actual_name]:
                    raise ReleaseSourceError(
                        f"{path}: {dependency_name} must require "
                        f"{actual_name} {versions[actual_name]}"
                    )
                if actual_name == name:
                    continue
                internal[name][actual_name] = versions[actual_name]
                if publish_order is not None and position[actual_name] > position[name]:
                    raise ReleaseSourceError(
                        f"PUBLISH_CRATES must list {actual_name} before its dependant {name}"
                    )
    return internal


def check_package_metadata(workspace: Workspace, crates: Iterable[str]) -> None:
    """Check the lock file, the MIT license and the published crates' metadata."""
    root = workspace.root
    if not (root / "Cargo.lock").is_file():
        raise ReleaseSourceError("Cargo.lock is required for a release")
    if workspace.manifest["workspace"]["package"].get("license") != "MIT":
        raise ReleaseSourceError("the workspace license must be MIT")
    for name, package in workspace.packages.items():
        package_license = package.manifest["package"].get("license")
        if package_license != "MIT" and package_license != {"workspace": True}:
            raise ReleaseSourceError(
                f"{package.path}: {name} must declare or inherit the MIT license"
            )
    for name in crates:
        package = workspace.packages[name]
        for field in ("description", "repository"):
            if not package.manifest["package"].get(field):
                raise ReleaseSourceError(
                    f"{package.path}: {name} must declare or inherit a {field}"
                )
    license_text = (root / "LICENSE").read_text(encoding="utf-8")
    if not license_text.startswith("MIT License") or (
        "Permission is hereby granted, free of charge" not in license_text
    ):
        raise ReleaseSourceError("LICENSE must contain the MIT license text")


def check_typst_packages(
    root: Path, packages: Iterable[typst_packages.TypstPackage]
) -> None:
    """Validate the Typst packages that a release carries, as staging them will."""
    for package in packages:
        try:
            package.validate(root)
        except typst_packages.TypstPackageError as error:
            raise ReleaseSourceError(str(error)) from None


def check_python_distribution(workspace: Workspace, release_version: str) -> None:
    config = _load_toml(workspace.root / "pyproject.toml")
    project = config["project"]
    if project["name"] != "gammaloop" or "version" not in project.get("dynamic", []):
        raise ReleaseSourceError(
            "pyproject.toml must derive the gammaloop version from Cargo"
        )
    if "version" in project:
        raise ReleaseSourceError("pyproject.toml must not also pin a static version")
    if project.get("license") != {"file": "LICENSE"}:
        raise ReleaseSourceError(
            "pyproject.toml must take the gammaloop license from LICENSE"
        )
    maturin = config.get("tool", {}).get("maturin", {})
    if maturin.get("manifest-path") != "crates/gammaloop-api/Cargo.toml":
        raise ReleaseSourceError("pyproject.toml must build the gammaloop-api manifest")
    versions = workspace.versions()
    if (
        versions["gammaloop-api"] != release_version
        or versions["gammalooprs"] != release_version
    ):
        raise ReleaseSourceError(
            "gammaloop-api and gammalooprs must share the release tag version"
        )


def semver(value: str, context: str) -> tuple[int, int, int]:
    match = STABLE_SEMVER.fullmatch(value)
    if not match:
        raise ReleaseSourceError(f"{context} must be a stable SemVer, found {value!r}")
    major, minor, patch = map(int, match.groups())
    return major, minor, patch


def _git(
    root: Path, *arguments: str, check: bool = True
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", *arguments],
        cwd=root,
        check=check,
        capture_output=True,
        text=True,
    )


def load_zenodo_families(root: Path, publish_crates: Iterable[str]) -> dict[str, Any]:
    """Validate the Zenodo registry as the Zenodo stage will, and return its families."""
    registry = root / ".zenodo/records.json"
    try:
        zenodo.load_registry(registry)
    except zenodo.ReleaseError as error:
        raise ReleaseSourceError(f".zenodo/records.json: {error}") from None
    families = json.loads(registry.read_text(encoding="utf-8"))["families"]
    published = set(publish_crates)
    for family in families.values():
        # A null baseline marks a family without releases before this automation.
        if family["production_baseline_version"] is not None:
            semver(
                family["production_baseline_version"],
                f"{family['title']} production baseline",
            )
        for crate in family["crates"]:
            if crate not in published:
                raise ReleaseSourceError(
                    f"{family['title']} archives unpublished crate {crate}"
                )
    return families


def component_families(families: Mapping[str, Any]) -> list[str]:
    """Families that are versioned by, and tagged after, their core crate."""
    return [
        name
        for name, family in families.items()
        if family["version_source"] != "release" and name != "gammaloop"
    ]


def check_release_version(
    root: Path, families: Mapping[str, Any], release_version: str
) -> None:
    """Require a full release to advance past the baselines and every global tag."""
    release_order = semver(release_version, "GammaLoop release version")
    for family_name in ("gammaloop-monorepo", "gammaloop"):
        baseline = families[family_name]["production_baseline_version"]
        if release_order <= semver(baseline, f"{family_name} production baseline"):
            raise ReleaseSourceError(
                f"automated GammaLoop versions must be newer than {baseline}"
            )
    stable_global_versions = [
        semver(tag[1:], f"global release tag {tag}")
        for tag in _git(root, "tag", "--list", "v[0-9]*").stdout.splitlines()
        if STABLE_SEMVER.fullmatch(tag[1:])
    ]
    if stable_global_versions and release_order < max(stable_global_versions):
        raise ReleaseSourceError(
            "GammaLoop release version regresses from an existing global tag"
        )


def check_component_families(
    root: Path,
    families: Mapping[str, Any],
    versions: Mapping[str, str],
    family_names: Iterable[str],
) -> None:
    """Check each component family's core version against its earlier package tags.

    A family may not regress, and its content may not change under a version that
    an earlier package tag already released.
    """
    release_commit = _git(root, "rev-parse", "HEAD").stdout.strip()
    for family_name in family_names:
        family = families[family_name]
        manifest = Path(family["version_source"])
        if family["tag"] != f"{family_name}-v{{version}}":
            raise ReleaseSourceError(
                f"{family_name} must use its core package tag as the Zenodo tag"
            )
        if manifest.parent.as_posix() not in family["archive_paths"]:
            raise ReleaseSourceError(
                f"{family_name} archive paths must contain its core package"
            )
        comparison_paths = [
            *family["archive_paths"],
            family["metadata_file"],
            family["citation_file"],
        ]
        for archive_path in comparison_paths:
            path = Path(archive_path)
            if path.is_absolute() or ".." in path.parts or not path.parts:
                raise ReleaseSourceError(
                    f"{family_name} has unsafe release path {archive_path!r}"
                )

        core = _load_toml(root / manifest)["package"]
        if core["name"] != family_name or core["version"] != versions[family_name]:
            raise ReleaseSourceError(
                f"{family_name} version source does not identify its core package"
            )
        current_version = semver(core["version"], f"{family_name} core version")
        tag_pattern = re.compile(rf"{re.escape(family_name)}-v{STABLE_SEMVER.pattern}")
        tagged_versions = []
        for tag in _git(root, "tag", "--list", f"{family_name}-v*").stdout.splitlines():
            # As in select: feynkit-viewer-v0.1.0 matches feynkit-v* but tags
            # feynkit-viewer, not a malformed feynkit release.
            prefix, separator, _ = tag.rpartition("-v")
            if not separator or prefix != family_name:
                continue
            match = tag_pattern.fullmatch(tag)
            if not match:
                raise ReleaseSourceError(
                    f"{family_name} has non-stable package tag {tag!r}"
                )
            if _git(root, "cat-file", "-t", f"refs/tags/{tag}").stdout.strip() != "tag":
                raise ReleaseSourceError(f"{tag} must be an annotated tag")
            tagged_manifest = tomllib.loads(
                _git(root, "show", f"{tag}:{manifest.as_posix()}").stdout
            )
            tagged_version = tagged_manifest["package"]["version"]
            if tagged_version != ".".join(match.groups()):
                raise ReleaseSourceError(
                    f"{tag} has core manifest version {tagged_version!r}"
                )
            tagged_commit = _git(
                root, "rev-parse", f"refs/tags/{tag}^{{}}"
            ).stdout.strip()
            ancestor = _git(
                root,
                "merge-base",
                "--is-ancestor",
                tagged_commit,
                release_commit,
                check=False,
            )
            if ancestor.returncode:
                raise ReleaseSourceError(
                    f"{tag} is not an ancestor of the release commit"
                )
            tagged_versions.append(
                (tuple(map(int, match.groups())), tag, tagged_commit)
            )

        # Every version must pass the baseline, whatever the tag history: a
        # pushed release tag is listed with the others, so it would otherwise
        # count as its own predecessor and skip this check.
        if family["production_baseline_version"] is not None:
            baseline = semver(
                family["production_baseline_version"],
                f"{family_name} production baseline",
            )
            if current_version <= baseline:
                raise ReleaseSourceError(
                    f"automated {family_name} versions must be newer than "
                    f"{family['production_baseline_version']}"
                )
        if not tagged_versions:
            continue

        previous_version, previous_tag, previous_commit = max(tagged_versions)
        if current_version < previous_version:
            raise ReleaseSourceError(
                f"{family_name} {core['version']} regresses from {previous_tag}"
            )
        if current_version == previous_version and previous_commit != release_commit:
            family_diff = _git(
                root,
                "diff",
                "--quiet",
                previous_commit,
                release_commit,
                "--",
                *comparison_paths,
                check=False,
            )
            if family_diff.returncode not in (0, 1):
                family_diff.check_returncode()
            # Compare only this family's registry entry: recording another
            # family's concept record must not force a version bump here.
            tagged_registry = json.loads(
                _git(root, "show", f"{previous_commit}:.zenodo/records.json").stdout
            )
            registry_changed = tagged_registry["families"].get(family_name) != family
            if family_diff.returncode == 1 or registry_changed:
                raise ReleaseSourceError(
                    f"{family_name} family content changed since {previous_tag}; "
                    "advance its core version"
                )


def integration_features(
    workspace: Workspace, crate: str, publish_crates: Iterable[str]
) -> list[str]:
    """Return the features of `crate` that enable an optional public workspace crate.

    A feature qualifies when one of its own entries enables such a dependency:
    `dep:name` or `name/feature`, or when it is Cargo's implicit feature of a
    dependency that no `dep:` entry names. A weak `name?/feature` enables
    nothing. Default features are left out, since a default build already
    checks them.
    """
    manifest = workspace.packages[crate].manifest
    published = set(publish_crates)
    optional = set()
    for kind, table in _dependency_tables(manifest):
        if kind == "dev-dependencies":
            continue
        for key, dependency in table.items():
            if not isinstance(dependency, dict) or not dependency.get("optional"):
                continue
            source = (
                workspace.dependencies.get(key, {})
                if dependency.get("workspace") is True
                else dependency
            )
            if not isinstance(source, dict):
                source = {}
            if dependency.get("package", source.get("package", key)) in published:
                optional.add(key)
    features: dict[str, list[str]] = manifest.get("features", {})
    explicit = {
        entry.removeprefix("dep:")
        for entries in features.values()
        for entry in entries
        if entry.startswith("dep:")
    }
    selected = {key for key in optional - explicit if key not in features}
    for feature, entries in features.items():
        for entry in entries:
            # A weak entry's name keeps its "?", so it matches no dependency.
            if entry.removeprefix("dep:").split("/", 1)[0] in optional:
                selected.add(feature)
    return sorted(selected - {"default", *features.get("default", [])})


def crates_io_version(name: str, version: str, *, user_agent: str) -> RegistryVersion:
    """Look up one crate version through the crates.io API."""
    request = urllib.request.Request(
        f"{CRATES_IO_API}/{name}/{version}", headers={"User-Agent": user_agent}
    )
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            record = json.load(response)
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return RegistryVersion(published=False)
        raise ReleaseSourceError(
            f"crates.io lookup for {name} {version} returned HTTP {error.code}"
        ) from None
    except OSError as error:
        raise ReleaseSourceError(
            f"crates.io lookup for {name} {version} failed: {error}"
        ) from None
    return RegistryVersion(published=True, yanked=record["version"]["yanked"] is True)


def check_published_dependencies(
    crate: str,
    version: str,
    dependencies: Mapping[str, str],
    *,
    lookup: RegistryLookup,
    full_release_version: str,
) -> None:
    """Require every internal dependency of a single crate to be usable from crates.io."""
    problems = []
    for name, required in sorted(dependencies.items()):
        state = lookup(name, required)
        if state.published and not state.yanked:
            continue
        status = "is yanked" if state.published else "is not published"
        problems.append(
            f"{crate} {version} depends on {name} {required}, which {status} on "
            f"crates.io; release {name}-v{required} first or run a full "
            f"v{full_release_version} release"
        )
    if problems:
        raise ReleaseSourceError("\n".join(problems))


def validate_monorepo(
    root: Path, release_version: str, publish_order: Sequence[str]
) -> None:
    """Validate a full release of every public crate, Python and Zenodo."""
    workspace = load_workspace(root)
    check_package_sets(workspace, publish_order)
    check_stable_versions(workspace, publish_order)
    check_workspace_dependency_versions(workspace)
    check_dependencies(workspace, publish_order, publish_order)
    check_python_distribution(workspace, release_version)
    families = load_zenodo_families(root, publish_order)
    check_release_version(root, families, release_version)
    check_component_families(
        root, families, workspace.versions(), component_families(families)
    )
    check_package_metadata(workspace, publish_order)
    check_typst_packages(root, typst_packages.checked_by(None))


def validate_single_crate(
    root: Path,
    crate: str,
    release_version: str,
    publish_order: Sequence[str],
    *,
    lookup: RegistryLookup,
) -> None:
    """Validate a release of one public crate against crates.io."""
    workspace = load_workspace(root)
    if crate not in publish_order:
        raise ReleaseSourceError(f"{crate} is not in PUBLISH_CRATES")
    check_package_sets(workspace, publish_order)
    package = workspace.packages[crate]
    if package.version != release_version:
        raise ReleaseSourceError(
            f"{package.path}: {crate} has version {package.version}, "
            f"not the tag version {release_version}"
        )
    check_stable_versions(workspace, [crate])
    check_workspace_dependency_versions(workspace)
    dependencies = check_dependencies(workspace, [crate])[crate]
    check_package_metadata(workspace, [crate])
    check_typst_packages(root, typst_packages.checked_by(crate))
    families = json.loads((root / ".zenodo/records.json").read_text(encoding="utf-8"))[
        "families"
    ]
    if crate in component_families(families):
        # A family's core crate keeps the family's version rules between full releases.
        families = load_zenodo_families(root, publish_order)
        check_component_families(root, families, workspace.versions(), [crate])
    check_published_dependencies(
        crate,
        release_version,
        dependencies,
        lookup=lookup,
        full_release_version=workspace.packages["gammaloop-api"].version,
    )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)

    select_command = commands.add_parser("select", help="select the requested release")
    select_command.add_argument("--event", required=True)
    select_command.add_argument("--ref-name", default="")
    select_command.add_argument("--version", default="")
    select_command.add_argument("--crate", default="")
    select_command.add_argument("--publish-crates", required=True)
    select_command.add_argument("--docs-workflow", type=Path, required=True)

    validate_command = commands.add_parser(
        "validate", help="validate the release source"
    )
    validate_command.add_argument(
        "--mode", choices=(MONOREPO, SINGLE_CRATE), required=True
    )
    validate_command.add_argument("--version", required=True)
    validate_command.add_argument("--crate", default="")
    validate_command.add_argument("--publish-crates", required=True)
    validate_command.add_argument("--user-agent", default="gammaloop-release-ci")
    validate_command.add_argument("--root", type=Path, default=Path("."))

    features_command = commands.add_parser(
        "integration-features",
        help="list the optional features that enable other public crates",
    )
    features_command.add_argument("--crate", required=True)
    features_command.add_argument("--publish-crates", required=True)
    features_command.add_argument("--root", type=Path, default=Path("."))
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        publish_crates = parse_publish_crates(args.publish_crates)
        if args.command == "select":
            filters = docs_tag_filters(args.docs_workflow.read_text(encoding="utf-8"))
            selection = select(
                event=args.event,
                ref_name=args.ref_name,
                requested_version=args.version,
                requested_crate=args.crate,
                publish_crates=publish_crates,
                docs_filters=filters,
            )
            if selection is None:
                print(
                    f"{args.ref_name} names no crate of PUBLISH_CRATES; nothing to release",
                    file=sys.stderr,
                )
                print("should-run=false")
                return 0
            for key, value in selection.outputs().items():
                print(f"{key}={value}")
            return 0
        if args.command == "integration-features":
            if args.crate not in publish_crates:
                raise ReleaseSourceError(f"{args.crate} is not in PUBLISH_CRATES")
            workspace = load_workspace(args.root)
            print(",".join(integration_features(workspace, args.crate, publish_crates)))
            return 0
        if args.mode == MONOREPO:
            if args.crate:
                raise ReleaseSourceError("a full release does not take a crate")
            validate_monorepo(args.root, args.version, publish_crates)
        else:
            if not args.crate:
                raise ReleaseSourceError("a single-crate release needs --crate")
            validate_single_crate(
                args.root,
                args.crate,
                args.version,
                publish_crates,
                lookup=lambda name, version: crates_io_version(
                    name, version, user_agent=args.user_agent
                ),
            )
    except ReleaseSourceError as error:
        raise SystemExit(str(error)) from None
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
