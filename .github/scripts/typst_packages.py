#!/usr/bin/env python3
"""Validate, version, stage and submit the repository's Typst packages.

The repository develops three Typst packages beside the Rust code that builds
their WebAssembly plugins. ``PACKAGES`` is their single description: where each
package lives, which Cargo manifest versions it, which plugin assets it ships,
which public crates release it, which standalone repository mirrors it, and
which sibling package sources it imports.

- ``validate`` checks packages against their Cargo versions and the Typst
  Universe submission rules, that every ``README.md`` shows an import of the
  current version and links only to files that the submission keeps, and that
  every ``manual.pdf`` was compiled for the current version.
- ``sync-versions`` copies every Cargo version into its ``typst.toml`` and
  into the files that import the package by its own version, such as its
  ``README.md``, and prints the changed paths.
- ``stage`` writes packages into a Typst package directory, laid out as
  ``DIR/<namespace>/<name>/<version>`` like Typst's ``--package-path`` and the
  ``packages`` directory of ``typst/packages``. A staged package leaves out the
  development directories that Typst Universe does not accept, keeps the
  documentation files that its ``exclude`` list leaves out of the downloaded
  bundle, and imports its sibling packages from the target namespace.
- ``rewrite-imports`` applies that import rewrite in place to a complete copy
  of a package, such as its standalone mirror.
- ``smoke-test`` compiles, for each package, a document that imports the
  staged package and calls its plugin, and every quickstart of its
  ``README.md``, once with the staged files and once with only the files of
  the bundle that the compiler downloads. It also compiles the staged manual
  with the package directory as the project root.
- ``universe-plan`` stages packages into a checkout of ``typst/packages`` and
  prints, as JSON, which are ready to submit, already published or waiting for
  a dependency to be published, with the digest of every staged file.
- ``verify-submission`` checks a downloaded submission against its plan, the
  plan's digest, the source commit and the requested packages, and prints the
  submissions that are ready, one JSON object per line.
- ``list`` prints the name of every package.

Typst Universe rejects symbolic links, so every command refuses a package tree
that contains one, and refuses to read or write through one.

Usage:
  typst_packages.py validate [--root PATH] (--all | PACKAGE...)
  typst_packages.py sync-versions [--root PATH]
  typst_packages.py stage --namespace NAMESPACE --output DIR
      [--kurvst-version VERSION] [--root PATH] (--all | PACKAGE...)
  typst_packages.py rewrite-imports --package NAME --namespace NAMESPACE
      --directory DIR [--kurvst-version VERSION] [--root PATH]
  typst_packages.py smoke-test --namespace NAMESPACE --package-path DIR
      [--typst PATH] [--root PATH] (--all | PACKAGE...)
  typst_packages.py universe-plan --universe-repo PATH --repository-url URL
      --commit SHA [--kurvst-version VERSION] [--root PATH] (--all | PACKAGE...)
  typst_packages.py verify-submission --submission DIR --plan-sha256 DIGEST
      --commit SHA (--all | PACKAGE...)
  typst_packages.py list
"""

from __future__ import annotations

import argparse
import dataclasses
import filecmp
import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import tomllib
from collections.abc import Iterable, Iterator, Mapping, Sequence
from pathlib import Path, PurePosixPath
from typing import Any
from urllib.parse import unquote
from xml.etree import ElementTree

NAMESPACES = ("local", "preview")
STABLE_SEMVER = re.compile(r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)")
COMMIT = re.compile(r"[0-9a-f]{40}|[0-9a-f]{64}")
SHA256 = re.compile(r"[0-9a-f]{64}")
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
README = PurePosixPath("README.md")
# Files Typst Universe requires in every package, which `exclude` must keep.
REQUIRED_FILES = ("LICENSE", README.name)
# Info strings of the README code blocks that hold Typst documents.
TYPST_LANGUAGES = frozenset({"typ", "typst"})
# Top-level directories that Typst Universe asks submitters not to commit.
UNPUBLISHED_DIRECTORIES = frozenset({".git", "benches", "tests"})
# Files that the typst/packages bundler reads as further exclude patterns.
IGNORE_FILES = frozenset({".gitignore", ".ignore"})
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
PLAN = "plan.json"
# The XMP metadata that Typst writes uncompressed into every PDF.
XMP_METADATA = re.compile(rb"<x:xmpmeta\b.*?</x:xmpmeta>", re.DOTALL)
XMP_TITLE = (
    ".//{http://purl.org/dc/elements/1.1/}title"
    "//{http://www.w3.org/1999/02/22-rdf-syntax-ns#}li"
)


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


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


PDF_HEADER = re.compile(rb"^%PDF-\d+\.\d+[\r\n]")
PDF_XREF_OBJECT = re.compile(rb"xref[\r\n]|\d+\s+\d+\s+obj\b")
PDF_TRAILER = re.compile(rb"startxref\s+(\d+)\s+%%EOF\s*$")


def pdf_title(path: Path) -> str:
    """Return the document title in the XMP metadata of a valid Typst PDF."""
    data = path.read_bytes()
    if not PDF_HEADER.match(data):
        raise TypstPackageError(f"{path} is not a valid PDF (missing %PDF header)")
    trailer = PDF_TRAILER.search(data)
    if not trailer:
        raise TypstPackageError(
            f"{path} is truncated or malformed (missing startxref/%%EOF trailer)"
        )
    xref_offset = int(trailer[1])
    if xref_offset <= 0 or xref_offset >= trailer.start():
        raise TypstPackageError(
            f"{path} has an out-of-range PDF xref offset {xref_offset}"
        )
    if not PDF_XREF_OBJECT.match(data, xref_offset):
        raise TypstPackageError(
            f"{path} has no PDF cross-reference table or stream at offset {xref_offset}"
        )
    metadata = XMP_METADATA.findall(data)
    try:
        titles = [
            title.text or ""
            for packet in metadata
            for title in ElementTree.fromstring(packet).iterfind(XMP_TITLE)
        ]
    except ElementTree.ParseError as error:
        raise TypstPackageError(
            f"cannot read the metadata of {path}: {error}"
        ) from None
    if len(titles) != 1:
        raise TypstPackageError(f"{path} must have one title in its XMP metadata")
    return titles[0]


@dataclasses.dataclass(frozen=True)
class PackageFile:
    """A file of a staged package, relative to its root."""

    path: PurePosixPath
    size: int
    # Left out of the bundle that the compiler downloads.
    excluded: bool


def _glob_component(component: str, pattern: str) -> str:
    """Translate one path component of a glob into a regular expression."""
    unsupported = TypstPackageError(f"unsupported exclude pattern {pattern!r}")
    translated = []
    index = 0
    while index < len(component):
        character = component[index]
        if character == "*":
            # A `**` that is not a whole component matches like `*`.
            while component[index + 1 : index + 2] == "*":
                index += 1
            translated.append("[^/]*")
        elif character == "?":
            translated.append("[^/]")
        elif character == "[":
            start = index + 1
            negated = component[start : start + 1] in ("!", "^")
            if negated:
                start += 1
            # A `]` that opens the class is one of its members.
            end = component.find("]", start + 1)
            if end == -1:
                raise unsupported
            members = "".join(
                member if member == "-" else re.escape(member)
                for member in component[start:end]
            )
            translated.append(f"[{'^' if negated else ''}{members}]")
            index = end
        elif character == "\\":
            index += 1
            if index == len(component):
                raise unsupported
            translated.append(re.escape(component[index]))
        elif character in "{}":
            # The bundler's glob syntax would read these as alternatives.
            raise unsupported
        else:
            translated.append(re.escape(character))
        index += 1
    return "".join(translated)


@dataclasses.dataclass(frozen=True)
class ExcludePattern:
    """A pattern of a manifest's `exclude` list, matched as Typst Universe does.

    The bundler of typst/packages (`build_archive` in `bundler/src/main.rs`)
    drops a leading `./` and adds the pattern to a gitignore-style override set
    of the `ignore` crate. A pattern without a slash matches a name at any
    depth, a leading or inner slash anchors it to the package root, and a
    trailing slash matches only directories. `*`, `?` and classes match within
    one path component, while a `**` component matches any number of them. The
    bundler's walk skips an excluded directory with everything in it. As in a
    gitignore line, trailing whitespace is dropped unless the pattern ends with
    a backslash-escaped space. Negated patterns, which the bundler rejects,
    and brace alternatives are refused.
    """

    pattern: str
    regex: re.Pattern[str]
    directory_only: bool

    @classmethod
    def parse(cls, pattern: str) -> ExcludePattern:
        if pattern.startswith("!"):
            raise TypstPackageError(f"unsupported exclude pattern {pattern!r}")
        body = pattern
        while body.startswith("./"):
            body = body[2:]
        # The `ignore` crate keeps the whitespace only after an escaped space.
        if not body.endswith("\\ "):
            body = body.rstrip()
        anchored = body.startswith("/")
        body = body.removeprefix("/")
        directory_only = body.endswith("/")
        body = body.removesuffix("/")
        if not body:
            raise TypstPackageError(f"unsupported exclude pattern {pattern!r}")
        if not anchored and "/" not in body:
            body = f"**/{body}"
        if body.endswith("/**"):
            # Everything inside the directory, as the `ignore` crate reads it.
            body += "/*"
        components = body.split("/")
        translated = []
        for index, component in enumerate(components):
            last = index == len(components) - 1
            if component == "**":
                translated.append(".*" if last else "(?:.*/)?")
            else:
                translated.append(_glob_component(component, pattern))
                if not last:
                    translated.append("/")
        return cls(pattern, re.compile("".join(translated), re.DOTALL), directory_only)

    def matches(self, path: PurePosixPath, *, directory: bool) -> bool:
        """Return whether the pattern matches `path`, relative to the package root."""
        if self.directory_only and not directory:
            return False
        return self.regex.fullmatch(path.as_posix()) is not None


def _excluded(path: PurePosixPath, patterns: Sequence[ExcludePattern]) -> bool:
    """Return whether the downloaded bundle leaves out the file `path`.

    The bundler skips hidden files and directories, and excluded directories
    with everything in them.
    """
    for depth in range(1, len(path.parts) + 1):
        prefix = PurePosixPath(*path.parts[:depth])
        if prefix.name.startswith(".") or any(
            pattern.matches(prefix, directory=depth < len(path.parts))
            for pattern in patterns
        ):
            return True
    return False


def _link_error(path: Path) -> TypstPackageError:
    return TypstPackageError(
        f"{path} is a symbolic link, which Typst Universe does not accept"
    )


def _reject_links(base: Path, path: Path) -> None:
    """Refuse a symbolic link at `base`, at `path` or between them.

    Reading or writing through such a link would leave the directory tree it
    names.
    """
    current = base
    if current.is_symlink():
        raise _link_error(current)
    for part in path.relative_to(base).parts:
        current = current / part
        if current.is_symlink():
            raise _link_error(current)


def _checked(base: Path, relative: PurePosixPath | str) -> Path:
    """Return `base / relative` after refusing every symbolic link on the way."""
    path = base / relative
    _reject_links(base, path)
    return path


def _walk(directory: Path) -> Iterator[Path]:
    """Yield every file below `directory`.

    Typst Universe rejects symbolic links, so a link anywhere in the tree,
    including the directory itself and broken links, fails, as does any file
    that is neither a regular file nor a directory.
    """
    if directory.is_symlink():
        raise _link_error(directory)
    if not directory.is_dir():
        raise TypstPackageError(f"{directory} is not a directory")

    def fail(error: OSError) -> None:
        raise error

    for current, directories, files in os.walk(
        directory, onerror=fail, followlinks=False
    ):
        base = Path(current)
        directories.sort()
        for name in [*directories, *files]:
            if (base / name).is_symlink():
                raise _link_error(base / name)
        for name in sorted(files):
            path = base / name
            if not stat.S_ISREG(path.stat().st_mode):
                raise TypstPackageError(f"{path} is not a regular file")
            yield path


def package_files(
    directory: Path, patterns: Sequence[ExcludePattern]
) -> list[PackageFile]:
    """List the files of a package directory that a submission carries.

    The bundler would read an ignore file as further exclude patterns, so a
    submitted ignore file is refused.
    """
    files = []
    for path in _walk(directory):
        relative = PurePosixPath(path.relative_to(directory).as_posix())
        if relative.parts[0] in UNPUBLISHED_DIRECTORIES:
            continue
        if relative.name in IGNORE_FILES:
            raise TypstPackageError(
                f"{path} would change which files the typst/packages bundler "
                "keeps; list its patterns in the exclude list of typst.toml"
            )
        files.append(
            PackageFile(relative, path.stat().st_size, _excluded(relative, patterns))
        )
    return sorted(files, key=lambda file: file.path)


def exclude_patterns(
    manifest: Mapping[str, Any], manifest_path: PurePosixPath | Path
) -> tuple[ExcludePattern, ...]:
    """Parse the `exclude` list of a manifest's `[package]` table."""
    exclude = manifest.get("exclude", [])
    if not isinstance(exclude, list) or not all(
        isinstance(pattern, str) for pattern in exclude
    ):
        raise TypstPackageError(f"{manifest_path} exclude must list strings")
    return tuple(ExcludePattern.parse(pattern) for pattern in exclude)


CODE_FENCE = re.compile(r"(?P<indent>\s*)(?P<fence>`{3,}|~{3,})(?P<info>.*)")
# A code span cannot contain a blank line.
CODE_SPAN = re.compile(r"(?<![`\\])(`+)(?!`)(?:(?!\n\s*\n).)+?(?<!`)\1(?!`)", re.DOTALL)
INLINE_LINK = re.compile(r"\]\(\s*")
# The optional title and the end of an inline link or image.
INLINE_LINK_END = re.compile(
    r"""(?:\s+(?:"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|\((?:\\.|[^()\\])*\)))?\s*\)""",
)
ANGLE_DESTINATION = re.compile(r"<((?:\\.|[^<>\\\n])*)>")
# A run of a bare destination without parentheses, which must balance.
BARE_DESTINATION = re.compile(r"(?:\\[!-/:-@\[-`{-~]|[^\s()])+")
BACKSLASH_ESCAPE = re.compile(r"\\([!-/:-@\[-`{-~])")
REFERENCE_DEFINITION = re.compile(
    r"^ {0,3}\[[^\]\n]+\]:\s*(?:<([^<>\n]*)>|(\S+))", re.MULTILINE
)
HTML_TAG = re.compile(
    r"""<[a-z][a-z0-9-]*(?=\s)((?:"[^"]*"|'[^']*'|[^"'<>])*)>""", re.IGNORECASE
)
# An attribute with a double-quoted, single-quoted or unquoted value, if any.
HTML_ATTRIBUTE = re.compile(
    r"""([^\s"'<>/=]+)(?:\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"'=<>`]+)))?"""
)
LINK_ATTRIBUTES = frozenset({"href", "src"})
EXTERNAL_LINK = re.compile(r"(?:https?://|mailto:)", re.IGNORECASE)


def _inline_destination(text: str, position: int) -> str | None:
    """Return the destination of an inline link that starts at `position`.

    The parentheses of a bare destination must balance unless a backslash
    escapes them. Text that Markdown does not read as a link has none.
    """
    if angle := ANGLE_DESTINATION.match(text, position):
        destination, position = angle[1], angle.end()
    else:
        start, depth = position, 0
        while position < len(text):
            if run := BARE_DESTINATION.match(text, position):
                position = run.end()
                continue
            if text[position] == "(":
                depth += 1
            elif text[position] == ")" and depth:
                depth -= 1
            else:
                break
            position += 1
        if depth:
            return None
        destination = text[start:position]
    if not INLINE_LINK_END.match(text, position):
        return None
    return BACKSLASH_ESCAPE.sub(r"\1", destination)


def _link_targets(prose: str) -> Iterator[str]:
    """Yield the link targets of Markdown text without code."""
    for opening in INLINE_LINK.finditer(prose):
        destination = _inline_destination(prose, opening.end())
        if destination is not None:
            yield destination
    for destination in REFERENCE_DEFINITION.findall(prose):
        yield BACKSLASH_ESCAPE.sub(r"\1", "".join(destination))
    for tag in HTML_TAG.finditer(prose):
        for name, *values in HTML_ATTRIBUTE.findall(tag[1]):
            if name.lower() in LINK_ATTRIBUTES:
                yield "".join(values)


# The parts of Typst markup that may hold the text of an import without
# importing anything, and escapes/strings that may hold their delimiters.
TYPST_TOKEN = re.compile(
    r"""(?P<escape>\\.)"""
    r'|(?P<quote>")'
    r"|//[^\n]*"
    r"|(?P<comment>/\*)"
    r"|``(?!`)|`(?!`)[^`]*`|(?P<raw>`{3,}).*?(?P=raw)",
    re.DOTALL,
)
TYPST_STRING_END = re.compile(r'(?:\\.|[^"\\\n])*"')
BLOCK_COMMENT_EDGE = re.compile(r"/\*|\*/")
HTML_COMMENT_START = re.compile(r"^ {0,3}<!--")
HTML_COMMENT_INLINE = re.compile(r"<!--.*?-->", re.DOTALL)


def typst_code(source: str) -> str:
    """Return Typst markup without its comments and raw text.

    Block comments nest, and an unterminated one extends to the end.
    Double quotes start a string literal only inside a `#`-prefixed code line;
    in plain markup text they are ordinary punctuation, so a `/*` or `//`
    following them still starts a comment.
    """
    kept: list[str] = []
    position = 0
    while token := TYPST_TOKEN.search(source, position):
        chunk = source[position : token.start()]
        kept.append(chunk)
        position = token.end()
        if token["escape"]:
            kept.append(token["escape"])
        elif token["quote"]:
            # Determine whether we are on a `#`-introduced code line.
            line_prefix = "".join(kept).rsplit("\n", 1)[-1]
            if "#" in line_prefix and (
                string_end := TYPST_STRING_END.match(source, position)
            ):
                kept.append('"' + string_end[0])
                position = string_end.end()
            else:
                kept.append('"')
        elif token["comment"]:
            depth = 1
            while depth:
                edge = BLOCK_COMMENT_EDGE.search(source, position)
                if not edge:
                    return "".join(kept)
                depth += 1 if edge[0] == "/*" else -1
                position = edge.end()
    kept.append(source[position:])
    return "".join(kept)


@dataclasses.dataclass(frozen=True)
class Markdown:
    """The link targets and fenced code blocks of a Markdown document.

    The targets are those of inline links and images, reference definitions
    and HTML `href` and `src` attributes, outside code blocks, code spans and
    HTML comments.
    """

    links: tuple[str, ...]
    # The language, in lower case, and the content of each fenced code block.
    blocks: tuple[tuple[str, str], ...]

    @classmethod
    def parse(cls, text: str) -> Markdown:
        prose: list[str] = []
        blocks = []
        lines = iter(text.splitlines())
        for line in lines:
            if HTML_COMMENT_START.match(line):
                if "-->" not in line[line.index("<!--") + 4 :]:
                    for comment_line in lines:
                        if "-->" in comment_line:
                            break
                prose.append("")
                continue
            opening = CODE_FENCE.fullmatch(line)
            # The info string of a backtick fence cannot contain a backtick.
            if not opening or (
                opening["fence"].startswith("`") and "`" in opening["info"]
            ):
                prose.append(line)
                continue
            closing = re.compile(
                rf"\s*{opening['fence'][0]}{{{len(opening['fence'])},}}\s*"
            )
            code = []
            # An unclosed block extends to the end of the document.
            for code_line in lines:
                if closing.fullmatch(code_line):
                    break
                # A block inside a list item is indented like its fence.
                code.append(code_line.removeprefix(opening["indent"]))
            language = re.match(r"[\w+-]*", opening["info"].strip())
            blocks.append((language.group().lower(), "\n".join(code) + "\n"))
            prose.append("")
        cleaned_prose = HTML_COMMENT_INLINE.sub("", CODE_SPAN.sub("", "\n".join(prose)))
        links = tuple(_link_targets(cleaned_prose))
        return cls(links, tuple(blocks))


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
        path = _checked(directory, self.file)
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
    # The manual, relative to the package root. Its PDF lies beside it.
    manual: PurePosixPath
    # The public crate that builds the plugin, if any; its release submits the package.
    crate: str | None = None
    # Other public crates whose published packages embed this package.
    embedded_by: tuple[str, ...] = ()
    # The standalone GitHub repository that mirrors the package source.
    mirror: str | None = None
    workspace_imports: tuple[WorkspaceImport, ...] = ()
    # Files besides the README, relative to the package root, that import the
    # package itself by its version, such as an example of the installed package.
    self_imports: tuple[PurePosixPath, ...] = ()

    @property
    def manifest_path(self) -> PurePosixPath:
        return self.source / "typst.toml"

    @property
    def manual_pdf(self) -> PurePosixPath:
        return self.manual.with_suffix(".pdf")

    @property
    def manual_command(self) -> str:
        """The command that compiles the committed manual from the repository root."""
        return (
            "typst compile --ignore-system-fonts --font-path docs/assets/fonts "
            "--creation-timestamp 0 --root . "
            f"{self.source / self.manual}"
        )

    @property
    def unversioned(self) -> str:
        """A pattern of this package's specification up to its version."""
        return rf"@(?:{'|'.join(NAMESPACES)})/{re.escape(self.name)}:"

    @property
    def self_import(self) -> re.Pattern[str]:
        """A quoted package specification of this package, with its version."""
        return re.compile(
            rf'(?P<spec>"{self.unversioned})(?P<version>{STABLE_SEMVER.pattern})"'
        )

    def self_import_versions(self, root: Path) -> dict[PurePosixPath, list[str]]:
        """Return the versions that each self-importing file names.

        Every specification of the package must be complete, so that updating
        its version cannot change any text after an unterminated one.
        """
        versions = {}
        for name in (README, *self.self_imports):
            path = _checked(root, self.source / name)
            if not path.is_file():
                raise TypstPackageError(f"{self.name} has no {name}")
            text = path.read_text(encoding="utf-8")
            imports = list(self.self_import.finditer(text))
            # A specification starts with a quote, one character before its `@`.
            complete = {match.start() + 1 for match in imports}
            for match in re.finditer(rf'{self.unversioned}[^\s"]*', text):
                if match.start() not in complete:
                    line = text.count("\n", 0, match.start()) + 1
                    raise TypstPackageError(
                        f"{self.source / name}:{line} has the malformed package "
                        f'specification {match[0]!r}; write "@preview/{self.name}:X.Y.Z" '
                        "with both quotes"
                    )
            versions[name] = [match["version"] for match in imports]
        return versions

    def quickstarts(self, readme: Markdown, namespace: str) -> list[str]:
        """Return the Typst code blocks of the README that import the package.

        An import in a comment or in raw text does not count. The blocks
        import the repository's packages from `@preview`, as users do.
        Those imports change to `namespace`, while other packages, such as
        CeTZ, keep their `@preview` import.
        """
        names = "|".join(re.escape(candidate.name) for candidate in PACKAGES)
        own_import = re.compile(
            rf'#import\s+"@{re.escape(namespace)}/{re.escape(self.name)}:'
            rf'{STABLE_SEMVER.pattern}"'
        )
        blocks = [
            re.sub(rf'(?<="@)preview(?=/(?:{names}):)', namespace, code)
            for language, code in readme.blocks
            if language in TYPST_LANGUAGES
        ]
        return [code for code in blocks if own_import.search(typst_code(code))]

    def check_links(self, readme: Markdown, files: Iterable[PurePosixPath]) -> None:
        """Require every relative README link to name one of the staged `files`.

        Files that `exclude` leaves out of the downloaded bundle stay in the
        submitted archive, where Typst Universe resolves the links.
        """
        file_paths = set(files)
        directories = {parent for path in file_paths for parent in path.parents}
        for link in readme.links:
            if link.startswith("#") or EXTERNAL_LINK.match(link):
                continue
            raw_target = unquote(re.split(r"[?#]", link, maxsplit=1)[0])
            path = PurePosixPath(raw_target)
            if path.is_absolute() or ".." in path.parts:
                problem = "outside the package"
            elif path.parts and path.parts[0] in UNPUBLISHED_DIRECTORIES:
                problem = f"in {path.parts[0]}/, which is not submitted"
            elif not raw_target or (path not in file_paths and path not in directories):
                problem = "missing from the submitted package"
            elif raw_target.endswith("/") and path not in directories:
                problem = "not a directory in the submitted package"
            else:
                continue
            raise TypstPackageError(
                f"{self.source / README} links to {link!r}, which is {problem}"
            )

    def manifest(self, root: Path) -> dict[str, Any]:
        """Return the `[package]` table of the package manifest."""
        package = _load_toml(_checked(root, self.manifest_path)).get("package")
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
        value: Any = _load_toml(_checked(root, self.version_manifest))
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
        return package_files(directory, exclude_patterns(manifest, self.manifest_path))

    def check_manual(self, directory: Path, version: str) -> None:
        """Require a manual PDF that was compiled for the package version."""
        path = _checked(directory, self.manual_pdf)
        title, expected = pdf_title(path), f"{self.name.capitalize()} Manual {version}"
        if title != expected:
            raise TypstPackageError(
                f"{self.source / self.manual_pdf} has the title {title!r}, not "
                f"{expected!r}; run `{self.manual_command}`"
            )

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
        directory = _checked(root, self.source)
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
        for path in (self.manual, self.manual_pdf):
            if path not in by_path:
                raise TypstPackageError(f"{self.name} has no manual {path}")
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
            path = _checked(directory, item.file)
            expected = item.line(item.target)
            if not path.is_file():
                raise TypstPackageError(f"{self.name} has no {item.file}")
            lines = path.read_text(encoding="utf-8").splitlines()
            if lines.count(expected) != 1:
                raise TypstPackageError(
                    f"{self.source / item.file} must import {item.package} "
                    f"exactly once as {expected!r}"
                )
        for name, versions in self.self_import_versions(root).items():
            if not versions or set(versions) != {version}:
                raise TypstPackageError(
                    f"{self.source / name} must import {self.name} {version}; "
                    "run typst_packages.py sync-versions"
                )
        text = _checked(directory, README).read_text(encoding="utf-8")
        readme = Markdown.parse(text)
        if not self.quickstarts(readme, "preview"):
            raise TypstPackageError(
                f"{self.source / README} must show a Typst code block with "
                f'#import "@preview/{self.name}:{version}"'
            )
        self.check_links(readme, by_path)
        self.check_manual(directory, version)
        self.check_size(files)

    def sync_versions(self, root: Path) -> list[PurePosixPath]:
        """Set the package version to the Cargo version; return the changed files.

        The manifest and the files that import the package by its version
        change. Only the `version` line of the manifest's `[package]` table
        changes, so formatting and comments elsewhere stay as they are. A file
        that does not import the package correctly fails before any change.
        """
        target = self.cargo_version(root)
        imports = self.self_import_versions(root)
        for name, versions in imports.items():
            if not versions:
                raise TypstPackageError(
                    f"{self.source / name} must import {self.name} by its version"
                )
        changed = [self.manifest_path] if self._sync_manifest(root, target) else []
        for name, versions in imports.items():
            if set(versions) == {target}:
                continue
            path = _checked(root, self.source / name)
            text = path.read_text(encoding="utf-8")
            path.write_text(
                self.self_import.sub(rf'\g<spec>{target}"', text), encoding="utf-8"
            )
            changed.append(self.source / name)
        return changed

    def _sync_manifest(self, root: Path, target: str) -> bool:
        """Set the manifest version to `target`; return whether it changed."""
        path = _checked(root, self.manifest_path)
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
        """Validate the package and write it to the package directory `output`.

        `output` must not exist; the caller checks its parents for links.
        """
        self.validate(root)
        if output.exists() or output.is_symlink():
            raise TypstPackageError(f"{output} already exists")
        source = _checked(root, self.source)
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
        manual=PurePosixPath("docs/manual.typ"),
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
        manual=PurePosixPath("docs/manual.typ"),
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
        manual=PurePosixPath("manual.typ"),
        self_imports=(PurePosixPath("examples/local-package.typ"),),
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
        _reject_links(output, destination)
        candidate.stage(root, destination, namespace, dependency_versions)
        staged.append(destination)
    return staged


def bundle(package_path: Path, namespace: str, output: Path) -> None:
    """Copy the packages of a namespace as the compiler downloads them.

    Each package of `package_path/<namespace>` keeps only the files of its
    bundle, without those that its own `exclude` list leaves out.
    """
    packages = package_path / namespace
    _reject_links(package_path, packages)
    for manifest_path in sorted(packages.glob("*/*/typst.toml")):
        directory = manifest_path.parent
        manifest = _load_toml(
            _checked(package_path, manifest_path.relative_to(package_path))
        ).get("package")
        if not isinstance(manifest, dict):
            raise TypstPackageError(f"{manifest_path} has no [package] table")
        patterns = exclude_patterns(manifest, manifest_path)
        target = output / directory.relative_to(package_path)
        for file in package_files(directory, patterns):
            if file.excluded:
                continue
            destination = target / file.path
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(directory / file.path, destination)


def smoke_test(
    root: Path,
    packages: Iterable[TypstPackage],
    namespace: str,
    package_path: Path,
    typst: str,
) -> None:
    """Compile each staged package's plugin call, README quickstarts and manual.

    Each document compiles against the staged files, as submitted, and again
    against their bundles. A package that excludes a file it needs from its
    bundle therefore fails here instead of for the users who download it. The
    manual, which the bundle leaves out, compiles inside the staged package,
    so it cannot depend on files elsewhere in the repository.
    """
    with tempfile.TemporaryDirectory() as directory:
        workdir = Path(directory)
        bundles = workdir / "bundles"
        bundle(package_path, namespace, bundles)
        documents = workdir / "documents"
        documents.mkdir()
        trees = (("staged files", package_path.resolve()), ("bundle", bundles))

        def compile_source(
            source: Path, project: Path, packages: Path, label: str
        ) -> None:
            result = subprocess.run(
                [
                    typst,
                    "compile",
                    "--package-path",
                    str(packages),
                    "--root",
                    str(project),
                    str(source),
                    str(documents / f"{source.stem}.pdf"),
                ],
                check=False,
                capture_output=True,
                text=True,
            )
            if result.returncode:
                raise TypstPackageError(f"{label}:\n{result.stderr.strip()}")

        def compile_document(name: str, label: str, text: str) -> None:
            document = documents / f"{name}.typ"
            document.write_text(text, encoding="utf-8")
            for tree, path in trees:
                compile_source(
                    document, documents, path, f"{label} failed with its {tree}"
                )

        for candidate in packages:
            specification = f"@{namespace}/{candidate.name}"
            version = candidate.version(root)
            compile_document(
                candidate.name,
                f"{specification} smoke test",
                candidate.smoke_document(namespace, version),
            )
            staged = PurePosixPath(namespace, candidate.name, version)
            readme = _checked(package_path, staged / README).read_text(encoding="utf-8")
            snippets = candidate.quickstarts(Markdown.parse(readme), namespace)
            for number, snippet in enumerate(snippets, 1):
                compile_document(
                    f"{candidate.name}-readme-{number}",
                    f"{specification} {README} quickstart {number}",
                    snippet,
                )
            directory = package_path.resolve() / staged
            compile_source(
                _checked(directory, candidate.manual),
                directory,
                package_path.resolve(),
                f"{specification} {candidate.manual} failed in its staged package",
            )


def _tree_paths(directory: Path) -> list[PurePosixPath]:
    """Return every file below `directory`, relative to it, refusing links."""
    return sorted(
        PurePosixPath(path.relative_to(directory).as_posix())
        for path in _walk(directory)
    )


def _same_tree(left: Path, right: Path) -> bool:
    files = _tree_paths(left)
    return files == _tree_paths(right) and all(
        filecmp.cmp(left / file, right / file, shallow=False) for file in files
    )


def universe_plan(
    root: Path,
    packages: Iterable[TypstPackage],
    universe: Path,
    dependency_versions: Mapping[str, str],
    repository_url: str,
    commit: str,
) -> dict[str, Any]:
    """Stage packages into a typst/packages checkout and return the submission plan.

    `commit` is the commit of the repository at `repository_url` that `root`
    holds. The plan records it, the requested packages and, for each staged
    submission, the SHA-256 digest of every file, which `verify_submission`
    checks before anything is submitted. A version that typst/packages
    already contains must match the staged package exactly. A package whose
    sibling import names a version that typst/packages does not contain yet
    waits until that dependency's submission merges, so no submission can
    import an unpublished package. Its retry instructions name the same commit
    and dependency versions.
    """
    if not COMMIT.fullmatch(commit):
        raise TypstPackageError(f"commit must be a full commit ID, found {commit!r}")
    packages = tuple(packages)
    source_url = f"{repository_url.rstrip('/')}/tree/{commit}"
    submissions: list[dict[str, Any]] = []
    # Versions staged by this plan, which typst/packages does not contain yet.
    submitted: dict[str, str] = {}
    for candidate in packages:
        version = candidate.version(root)
        relative = UNIVERSE_NAMESPACE / candidate.name / version
        target = universe / relative
        _reject_links(universe, target)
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
            # The retry submits the same sources with the same imports.
            retry = [f"packages={candidate.name}", f"ref={commit}"] + [
                f"{item.package}_preview_version={dependency}"
                for item, dependency in import_versions.items()
            ]
            entry["status"] = BLOCKED
            entry["message"] = (
                f"{candidate.name} {version} {'; '.join(reasons)}. Once that "
                f"submission merges, rerun publish-typst.yml with {' '.join(retry)}"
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
            entry["files"] = {
                path.as_posix(): _sha256(target / path) for path in _tree_paths(target)
            }
        submissions.append(entry)
    return {
        "source_commit": commit,
        "packages": [candidate.name for candidate in packages],
        "submissions": submissions,
    }


def verify_submission(
    submission: Path,
    plan_sha256: str,
    commit: str,
    packages: Sequence[TypstPackage],
) -> list[dict[str, Any]]:
    """Check a downloaded submission and return its ready entries.

    `submission` holds `plan.json` and, for each ready entry, the staged
    package at its `path`. The plan must have the digest `plan_sha256`, name
    `commit` and the requested `packages`, and list one entry per package. A
    ready entry must describe a staged `typst.toml` of its name and version,
    and the submission must hold exactly the files that the ready entries
    list, with their digests and without symbolic links.
    """
    if not SHA256.fullmatch(plan_sha256):
        raise TypstPackageError(f"plan digest must be a SHA-256, found {plan_sha256!r}")
    if not COMMIT.fullmatch(commit):
        raise TypstPackageError(f"commit must be a full commit ID, found {commit!r}")
    plan_path = _checked(submission, PLAN)
    data = plan_path.read_bytes()
    if hashlib.sha256(data).hexdigest() != plan_sha256:
        raise TypstPackageError(f"{plan_path} does not have the digest {plan_sha256}")
    try:
        plan = json.loads(data)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise TypstPackageError(f"cannot read {plan_path}: {error}") from None
    names = [candidate.name for candidate in packages]
    if not isinstance(plan, dict) or not isinstance(plan.get("submissions"), list):
        raise TypstPackageError(f"{plan_path} is not a submission plan")
    if plan.get("source_commit") != commit:
        raise TypstPackageError(
            f"{plan_path} names the commit {plan.get('source_commit')!r}, not {commit}"
        )
    if plan.get("packages") != names:
        raise TypstPackageError(
            f"{plan_path} names the packages {plan.get('packages')!r}, not {names}"
        )
    entries = plan["submissions"]
    if [
        entry.get("name") if isinstance(entry, dict) else None for entry in entries
    ] != names:
        raise TypstPackageError(
            f"{plan_path} must list one entry per requested package"
        )

    ready = []
    expected: dict[PurePosixPath, str] = {}
    for entry in entries:
        # Every name is a requested package, so the derived paths, branches
        # and titles stay within packages/preview.
        name, version, files = entry["name"], entry.get("version"), entry.get("files")
        malformed = TypstPackageError(
            f"{plan_path} has a malformed submission of {name}"
        )
        if entry.get("status") not in (READY, ALREADY_PUBLISHED, BLOCKED):
            raise malformed
        if entry["status"] != READY:
            continue
        if (
            not isinstance(version, str)
            or not STABLE_SEMVER.fullmatch(version)
            or entry.get("path") != f"{UNIVERSE_NAMESPACE}/{name}/{version}"
            or entry.get("branch") != f"gammaloop-release/{name}-{version}"
            or entry.get("title") != f"{name}:{version}"
            or not isinstance(entry.get("draft"), bool)
            or not isinstance(entry.get("body"), str)
            or not isinstance(files, dict)
            or "typst.toml" not in files
            or not all(
                isinstance(path, str)
                and isinstance(digest, str)
                and SHA256.fullmatch(digest)
                for path, digest in files.items()
            )
        ):
            raise malformed
        for path, digest in files.items():
            expected[PurePosixPath(entry["path"]) / path] = digest
        ready.append(entry)

    actual = set(_tree_paths(submission)) - {PurePosixPath(PLAN)}
    if unexpected := sorted(actual - expected.keys()):
        raise TypstPackageError(
            f"{submission} holds files that no ready submission lists: "
            + ", ".join(path.as_posix() for path in unexpected)
        )
    if missing := sorted(expected.keys() - actual):
        raise TypstPackageError(
            f"{submission} lacks listed files: "
            + ", ".join(path.as_posix() for path in missing)
        )
    for path, digest in sorted(expected.items()):
        if _sha256(submission / path) != digest:
            raise TypstPackageError(
                f"{submission / path} does not have the digest {digest}"
            )
    for entry in ready:
        manifest_path = submission / entry["path"] / "typst.toml"
        manifest = _load_toml(manifest_path).get("package")
        if (
            not isinstance(manifest, dict)
            or manifest.get("name") != entry["name"]
            or manifest.get("version") != entry["version"]
        ):
            raise TypstPackageError(
                f"{manifest_path} does not describe {entry['title']}"
            )
    return ready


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
        "--repository-url",
        required=True,
        help="URL of the source repository, such as https://github.com/OWNER/REPO",
    )
    plan_command.add_argument(
        "--commit", required=True, help="full ID of the source commit that ROOT holds"
    )
    dependency_version(plan_command)
    verify_command = command(
        "verify-submission", "check a staged submission against its plan"
    )
    verify_command.add_argument("--submission", type=Path, required=True)
    verify_command.add_argument("--plan-sha256", required=True)
    verify_command.add_argument(
        "--commit", required=True, help="full ID of the source commit that was staged"
    )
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
                for path in candidate.sync_versions(root):
                    print(path)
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
                arguments.repository_url,
                arguments.commit,
            )
            print(json.dumps(plan, indent=2))
        elif arguments.command == "verify-submission":
            for entry in verify_submission(
                arguments.submission,
                arguments.plan_sha256,
                arguments.commit,
                _packages(arguments),
            ):
                print(json.dumps(entry))
        elif arguments.command == "list":
            for candidate in PACKAGES:
                print(candidate.name)
    except (TypstPackageError, OSError) as error:
        print(f"typst_packages: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
