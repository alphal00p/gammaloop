import hashlib
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import unittest
from pathlib import Path

import release_source
import typst_packages
from release_source import (
    MONOREPO,
    PRIVATE_CRATES,
    SINGLE_CRATE,
    RegistryVersion,
    ReleaseSourceError,
)
from test_typst_packages import LINNEST, TypstFixture

ROOT = Path(__file__).resolve().parents[2]
MIT = (
    "MIT License\n\nCopyright (c) 2026\n\n"
    "Permission is hereby granted, free of charge, to any person obtaining a copy\n"
)


def release_publish_crates() -> tuple[str, ...]:
    """PUBLISH_CRATES as release.yml declares it."""
    lines = (ROOT / ".github/workflows/release.yml").read_text().splitlines()
    start = lines.index("  PUBLISH_CRATES: >-") + 1
    crates = []
    for line in lines[start:]:
        if not line.startswith("    "):
            break
        crates.append(line.strip())
    return release_source.parse_publish_crates(" ".join(crates))


def docs_filters() -> list[str]:
    workflow = (ROOT / ".github/workflows/docs-pages.yml").read_text()
    return release_source.docs_tag_filters(workflow)


def select(event="push", ref_name="", version="", crate=""):
    return release_source.select(
        event=event,
        ref_name=ref_name,
        requested_version=version,
        requested_crate=crate,
        publish_crates=release_publish_crates(),
        docs_filters=docs_filters(),
    )


class SelectTests(unittest.TestCase):
    def test_a_global_tag_selects_a_full_release(self):
        selection = select(ref_name="v1.2.3")
        self.assertEqual(selection.mode, MONOREPO)
        self.assertEqual(selection.tag, "v1.2.3")
        self.assertEqual(selection.target_crates, release_publish_crates())
        outputs = selection.outputs()
        self.assertEqual(outputs["should-run"], "true")
        self.assertEqual(outputs["crate"], "")
        self.assertEqual(outputs["release-name"], "GammaLoop 1.2.3")
        self.assertEqual(outputs["target-crates"], " ".join(release_publish_crates()))
        self.assertEqual(outputs["docs-snapshot"], "true")
        self.assertEqual(outputs["typst-packages"], "kurvst linnest tydenso")
        self.assertEqual(outputs["typst-submissions"], "kurvst linnest tydenso")

    def test_a_crate_tag_selects_that_crate(self):
        for tag, crate, docs in [
            ("linnet-v0.18.0", "linnet", True),
            ("feynkit-tropical-v0.1.0", "feynkit-tropical", True),
            ("feynkit-v0.1.0", "feynkit", True),
            # Starts with v, but names a crate rather than a global version.
            ("vakint-v0.2.0", "vakint", True),
            ("spenso-macros-v0.3.3", "spenso-macros", True),
            ("kurvst-v0.1.0", "kurvst", False),
            ("linnet-render-py-v0.1.0", "linnet-render-py", False),
            ("symbolica-utils-v0.1.0", "symbolica-utils", False),
        ]:
            with self.subTest(tag=tag):
                selection = select(ref_name=tag)
                self.assertEqual(selection.mode, SINGLE_CRATE)
                self.assertEqual(selection.crate, crate)
                self.assertEqual(selection.tag, tag)
                self.assertEqual(selection.target_crates, (crate,))
                self.assertEqual(selection.release_name, f"{crate} {selection.version}")
                self.assertEqual(selection.outputs()["target-crates"], crate)
                self.assertEqual(selection.docs_snapshot, docs)

    def test_a_crate_release_selects_the_typst_packages_it_carries(self):
        for tag, checked, submitted in [
            ("kurvst-v0.1.0", "kurvst", "kurvst"),
            ("linnest-v0.1.0", "kurvst linnest", "linnest"),
            ("clinnet-v0.1.9", "kurvst linnest", ""),
            ("gammaloop-api-v0.3.5", "kurvst linnest", ""),
            ("spenso-v0.7.0", "", ""),
        ]:
            with self.subTest(tag=tag):
                outputs = select(ref_name=tag).outputs()
                self.assertEqual(outputs["typst-packages"], checked)
                self.assertEqual(outputs["typst-submissions"], submitted)

    def test_tags_of_unpublished_names_select_nothing(self):
        for tag in [
            "gammaloop-python-v1.0.0",
            "idenso-community-v0.1.0",
            "gammaloop-v0.3.5",
            "feynkit-py-v0.1.0",
            "linnet-py-v0.1.0",
            "foo-v1.0.0",
            # The crate is the prefix before the final -v, so a prefix that
            # starts with a public crate's name is not that crate's release.
            "feynkit-viewer-v0.1.0",
            "linnet-render-v0.1.0",
        ]:
            with self.subTest(tag=tag):
                self.assertIsNone(select(ref_name=tag))

    def test_malformed_release_tags_fail(self):
        for tag, message in [
            ("v1.2", "stable SemVer tags such as v1.2.3"),
            ("v1.2.3-rc.1", "stable SemVer tags such as v1.2.3"),
            ("v01.2.3", "stable SemVer tags such as v1.2.3"),
            ("linnet-v0.18", "linnet release tags must be stable"),
            ("spenso-v0.7.0+local", "spenso release tags must be stable"),
        ]:
            with (
                self.subTest(tag=tag),
                self.assertRaisesRegex(ReleaseSourceError, message),
            ):
                select(ref_name=tag)

    def test_dispatch_selects_from_its_inputs(self):
        for crate in ["", "  "]:
            with self.subTest(crate=crate):
                selection = select("workflow_dispatch", "main", "0.3.5", crate)
                self.assertEqual((selection.mode, selection.tag), (MONOREPO, "v0.3.5"))
        selection = select("workflow_dispatch", "main", "0.7.0", "spenso")
        self.assertEqual(selection.mode, SINGLE_CRATE)
        self.assertEqual(selection.tag, "spenso-v0.7.0")
        self.assertEqual(selection.release_name, "spenso 0.7.0")

    def test_dispatch_rejects_invalid_inputs(self):
        for version, crate, message in [
            ("v0.3.5", "", "stable SemVer such as 1.2.3"),
            ("0.3", "", "stable SemVer such as 1.2.3"),
            ("0.1.0", "feynkit-py", "'feynkit-py' is not in PUBLISH_CRATES.*linnet"),
            ("0.1.0", "gammaloop-workspace-hack", "is not in PUBLISH_CRATES"),
            ("0.1.0", "unknown", "is not in PUBLISH_CRATES"),
        ]:
            with (
                self.subTest(version=version, crate=crate),
                self.assertRaisesRegex(ReleaseSourceError, message),
            ):
                select("workflow_dispatch", "main", version, crate)

    def test_other_events_fail(self):
        with self.assertRaisesRegex(ReleaseSourceError, "not pull_request"):
            select("pull_request", "main")

    def test_publish_crates_reject_duplicates(self):
        with self.assertRaisesRegex(ReleaseSourceError, "twice"):
            release_source.parse_publish_crates("linnet spenso linnet")


class DocumentationRegistryTests(unittest.TestCase):
    def test_documented_release_tags_name_registered_components(self):
        """docs-pages.yml publishes a snapshot for each of these tags.

        Its builder rejects a tag whose prefix is no registered component, so
        every crate whose release tag a docs-pages.yml filter matches must be
        in docs/products/registry.toml.
        """
        with (ROOT / "docs/products/registry.toml").open("rb") as source:
            registry = tomllib.load(source)
        registered = {
            name
            for product in registry["product"]
            for component in [
                *product.get("rust_components", []),
                *product.get("python_components", []),
            ]
            for name in (component["id"], component["package"])
        }
        documented = set()
        for crate in release_publish_crates():
            selection = select(ref_name=f"{crate}-v0.1.0")
            self.assertEqual(selection.crate, crate)
            if selection.docs_snapshot:
                documented.add(crate)
        self.assertIn("feynkit-tropical", documented)
        self.assertEqual(sorted(documented - registered), [])


PINNED_ACTION = re.compile(r"[\w.-]+/[\w./-]+@[0-9a-f]{40}")
QUOTED_SCALAR = re.compile(
    r""" "(?:[^"\\]|\\.)*" | '(?:[^']|'')*' """, re.VERBOSE | re.DOTALL
)
# A plain scalar ends before a comment or the colon of a mapping key. In a flow
# collection, it also ends at the punctuation of the collection.
PLAIN_SCALAR = re.compile(r"(?:(?!\s#|:(?:\s|$)).)*", re.MULTILINE)
FLOW_PLAIN_SCALAR = re.compile(
    r"(?:(?!\s#|:(?:[\s,\[\]{}]|$))[^,\[\]{}])*", re.MULTILINE
)
BLOCK_SCALAR = re.compile(r"[|>][-+1-9]*(?=[ \t]*(?:[ \t]#.*)?$)", re.MULTILINE)
# Anchors and tags before a node.
NODE_PROPERTIES = re.compile(r"(?:[&!][^\s,\[\]{}]*(?:[ \t]+|$))+", re.MULTILINE)
LIST_ITEM = re.compile(r"-(?=\s|$)", re.MULTILINE)
DOCUMENT_MARKER = re.compile(r"^(?:---|\.\.\.)(?=\s|$)", re.MULTILINE)
EXPLICIT_KEY = re.compile(r"\?(?=\s|$)", re.MULTILINE)
COLON = re.compile(r"\s*:")
BLANKS = re.compile(r"[ \t]*")
SPACES_AND_COMMENTS = re.compile(r"(?:\s+|(?<!\S)#.*)*")


class WorkflowScanner:
    """Finds the value of every `uses` key of a workflow.

    Like `release_source`, this does not depend on a YAML parser. It reads block and
    flow collections with scalars of any style, and raises `ValueError` for syntax that
    it does not understand, so that no action is overlooked.
    """

    def __init__(self, workflow: str):
        self.text = workflow
        self.position = 0
        self.flow_depth = 0
        # Column of the innermost block key or list item. Its scalar continues on
        # the lines that are indented further.
        self.parent_column = -1
        self.references: list[str] = []

    def take(self, pattern: re.Pattern[str]) -> str:
        """Consume and return the match of a pattern, which can be empty."""

        match = pattern.match(self.text, self.position)
        if match is None:
            return ""
        self.position = match.end()
        return match.group()

    def column(self) -> int:
        return self.position - (self.text.rfind("\n", 0, self.position) + 1)

    def error(self, problem: str) -> ValueError:
        line = self.text.count("\n", 0, self.position) + 1
        return ValueError(f"line {line}: {problem}")

    def continuation(self) -> str:
        """Consume the other lines of a block or plain scalar in a block collection."""

        if self.parent_column < 0:
            # This would skip the rest of the workflow, which is a mapping.
            raise self.error("unsupported scalar outside of a collection")
        start = self.text.find("\n", self.position)
        self.position = len(self.text) if start < 0 else start + 1
        lines = []
        while self.position < len(self.text):
            line = self.text[self.position :].split("\n", 1)[0]
            if line.strip() and len(line) - len(line.lstrip()) <= self.parent_column:
                break
            lines.append(line)
            self.position += len(line) + 1
        return " ".join(" ".join(lines).split())

    def scalar(self) -> tuple[str, bool]:
        """Consume a scalar and return its value and whether it is a mapping key."""

        if self.text[self.position] in "\"'":
            quoted = self.take(QUOTED_SCALAR)
            if not quoted:
                raise self.error("unterminated quoted scalar")
            if quoted[0] == "'":
                value = quoted[1:-1].replace("''", "'")
            else:
                try:
                    value = json.loads(quoted, strict=False)
                except ValueError:
                    raise self.error(f"unsupported escape in {quoted}") from None
            # The colon after a quoted key needs no space in a flow mapping.
            return value, bool(self.take(COLON))
        if self.flow_depth:
            value = self.take(FLOW_PLAIN_SCALAR)
            return " ".join(value.split()), bool(self.take(COLON))
        if header := self.take(BLOCK_SCALAR):
            self.continuation()
            return header, False
        value = self.take(PLAIN_SCALAR)
        if self.take(COLON):
            return value.strip(), True
        return f"{value} {self.continuation()}".strip(), False

    def scan(self) -> list[str]:
        """Return the values in the order of their keys.

        A value that is not on the line of its key, or has an anchor or a tag, is
        returned such that it never looks like a pinned action.
        """

        is_action = False
        while True:
            # The value of `uses` must follow on the same line.
            self.take(BLANKS)
            line_start = self.position
            self.take(SPACES_AND_COMMENTS)
            at_end = self.position == len(self.text)
            properties = "" if at_end else self.take(NODE_PROPERTIES)
            character = self.text[self.position : self.position + 1]
            if is_action and (
                "\n" in self.text[line_start : self.position]
                or character in ("", "\n", *",[]{}")
            ):
                self.references.append("")
                is_action = False
            if at_end:
                break
            if character in ("", "\n"):
                continue
            if self.take(DOCUMENT_MARKER):
                if self.flow_depth:
                    raise self.error("unterminated flow collection")
                self.parent_column = -1
            elif character in "[{":
                self.flow_depth += 1
                self.position += 1
            elif self.flow_depth and character in "]}":
                self.flow_depth -= 1
                self.position += 1
            elif self.flow_depth and character == ",":
                self.position += 1
            elif EXPLICIT_KEY.match(self.text, self.position):
                raise self.error("unsupported explicit mapping key")
            elif not self.flow_depth and LIST_ITEM.match(self.text, self.position):
                self.parent_column = self.column()
                self.position += 1
            else:
                start, column = self.position, self.column()
                value, is_key = self.scalar()
                if self.position == start:
                    raise self.error(f"unexpected {character!r}")
                if is_action:
                    self.references.append(properties + value)
                if is_key and character == "*":
                    # It can stand for `uses`. Other aliases repeat a scanned node.
                    raise self.error(f"unsupported alias {value!r} as a mapping key")
                is_action = is_key and value == "uses"
                if is_key and not self.flow_depth:
                    self.parent_column = column
        if self.flow_depth:
            raise self.error("unterminated flow collection")
        return self.references


def action_references(workflow: str) -> list[str]:
    """Return the value of every `uses` key of a workflow."""

    return WorkflowScanner(workflow).scan()


def publishing_workflows() -> list[Path]:
    """Workflows that prepare releases or publish packages and archives."""

    return sorted(
        path
        for path in (ROOT / ".github/workflows").iterdir()
        if path.suffix in (".yml", ".yaml")
        and path.name.startswith(("mirror-", "publish-", "release", "zenodo-"))
    )


class PinnedActionTests(unittest.TestCase):
    PIN = "actions/checkout@11d5960a326750d5838078e36cf38b85af677262"

    def test_publishing_workflows_pin_every_action_to_a_commit(self):
        workflows = publishing_workflows()
        self.assertLessEqual(
            {
                "mirror-typst-packages.yml",
                "publish-typst.yml",
                "release-prepare.yml",
                "release.yml",
                "zenodo-backfill.yml",
                "zenodo-sandbox.yml",
            },
            {path.name for path in workflows},
        )
        for path in workflows:
            actions = action_references(path.read_text())
            self.assertTrue(actions, path.name)
            for action in actions:
                with self.subTest(workflow=path.name, action=action):
                    self.assertIsNotNone(PINNED_ACTION.fullmatch(action))

    def test_finds_actions_in_any_yaml_style(self):
        for step in (
            f"- uses: {self.PIN}",
            f"- uses: {self.PIN} # v4",
            f"- uses:   '{self.PIN}'",
            f'- "uses" : "{self.PIN}"  # v4',
            f"-   name: Check out\n    uses: {self.PIN}",
            f"- {{uses: {self.PIN}}}",
            f"- {{name: Check out, 'uses': {self.PIN}, with: {{ref: main}}}}",
            f"- run: |\n    uses: script\n  uses: {self.PIN}",
            f"- run: >- # uses: comment\n\n    uses: script\n- uses: {self.PIN}",
            f"- |\n  uses: script\n- uses: {self.PIN}",
            f"# uses: actions/checkout@v4\n- uses: {self.PIN}",
            f'- {{"uses":"{self.PIN}"}}',
            f"- {{'uses':'{self.PIN}'}}",
            f'- {{name: "Step #1", uses: {self.PIN}}}',
            f"- {{name: 'Step #1', uses: {self.PIN}}} # uses: comment",
            f'- {{name: "a, uses: b",\n   uses: {self.PIN}}}',
            f"- [{{uses: {self.PIN}}}]",
            f"- name: 'It''s uses: script # 1'\n  uses: {self.PIN}",
            f'- name: "Say \\"uses: script\\""\n  uses: {self.PIN}',
            f'- "\\u0075ses": {self.PIN}',
            f"- run: echo \"it's\" # '\n  uses: {self.PIN}",
            f'- run: echo\n    "unterminated\n  uses: {self.PIN}',
            f"- if: ${{{{ a != 'uses: b' }}}}\n  uses: {self.PIN}",
            f'- {{if: "${{{{ a }}}}", uses: {self.PIN}}}',
            f"steps: &steps\n  - &step\n    uses: {self.PIN}",
            f"- &step uses: {self.PIN}",
            f"---\n- uses: {self.PIN}",
            f"--- # uses: comment\nsteps:\n  - uses: {self.PIN}\n...",
            f"name: a\n...\n---\n- uses: {self.PIN}",
            f"- run: |\n    ---\n    uses: script\n  uses: {self.PIN}",
            f"- run: ---\n  uses: {self.PIN}",
            f"- &step\n  uses: {self.PIN}\n- *step",
        ):
            with self.subTest(step=step):
                self.assertEqual(action_references(f"{step}\n"), [self.PIN])

    def test_unpinned_actions_are_not_overlooked(self):
        for step in (
            "- uses: actions/checkout@v4",
            "- uses: actions/checkout@v4 # 11d5960a326750d5838078e36cf38b85af677262",
            "- {name: Check out, uses: actions/checkout@main}",
            '- "uses": "actions/checkout"',
            f"- uses: {self.PIN}0",
            f"- uses: {self.PIN[:-1]}",
            f"- uses:\n    {self.PIN}",
            f"- uses: >-\n    {self.PIN}",
            f"- uses: &checkout {self.PIN}",
            "- uses: ./.github/actions/local",
            "- uses: docker://alpine:latest",
            '- {"uses":"actions/checkout@v4"}',
            '- {name: "Step #1", uses: actions/checkout@v4}',
            f"- {{uses:\n   {self.PIN}}}",
            f"- {{uses, name: {self.PIN}, 'uses' : , with: {{}}}}",
            f"- uses: {self.PIN}\n    continued",
            f"- uses: !!str {self.PIN}",
            f"- uses: *checkout # {self.PIN}",
            f"- uses: # {self.PIN}",
            "- uses:",
            "---\n- uses: actions/checkout@v4",
            "- uses:\n---\n- name: Check out",
        ):
            with self.subTest(step=step):
                (action,) = action_references(f"{step}\n")
                self.assertIsNone(PINNED_ACTION.fullmatch(action))

    def test_rejects_unsupported_yaml(self):
        for step, message in (
            ('- "uses: actions/checkout@v4', "line 1: unterminated quoted scalar"),
            ('- "\\x75ses": actions/checkout@v4', "line 1: unsupported escape"),
            (
                "- a: b\n- ? uses\n  : a/b@v4",
                "line 2: unsupported explicit mapping key",
            ),
            ("- {uses: a/b@v4", "unterminated flow collection"),
            ("- {uses: a/b@v4,\n---\n}", "line 2: unterminated flow collection"),
            ("%YAML 1.2\n---\n- uses: a/b@v4", "line 1: unsupported scalar"),
            ("--- |\n  text\n---\n- uses: a/b@v4", "line 1: unsupported scalar"),
            (
                f"- &act uses: {self.PIN}\n- *act : actions/checkout@v4",
                "line 2: unsupported alias '\\*act' as a mapping key",
            ),
            ("- *act: a/b@v4", "line 1: unsupported alias"),
            ("- {name: a, *act : a/b@v4}", "line 1: unsupported alias"),
        ):
            with self.subTest(step=step), self.assertRaisesRegex(ValueError, message):
                action_references(f"{step}\n")


def workflow_jobs(workflow: str) -> tuple[str, dict[str, str]]:
    """Return the text before the jobs of a workflow, and the text of every job."""

    header, jobs = workflow.split("\njobs:\n")
    _, *parts = re.split(r"^  ([\w-]+):\n", jobs, flags=re.MULTILINE)
    return header, dict(zip(parts[::2], parts[1::2], strict=True))


class MirrorCredentialTests(unittest.TestCase):
    """Only a job on main may hold the token that writes to the Typst mirrors."""

    def setUp(self):
        path = ROOT / ".github/workflows/mirror-typst-packages.yml"
        self.header, self.jobs = workflow_jobs(path.read_text())

    def test_only_the_mirror_job_reads_secrets(self):
        self.assertEqual(list(self.jobs), ["stage", "mirror"])
        for name, text in (("header", self.header), ("stage", self.jobs["stage"])):
            with self.subTest(part=name):
                self.assertNotRegex(text, r"(?i)\bsecrets\b|TYPST_MIRROR_TOKEN")
                self.assertNotRegex(text, r"\benvironment:")
        self.assertEqual(
            set(re.findall(r"\bsecrets\b\S*", self.jobs["mirror"])),
            {"secrets.TYPST_MIRROR_TOKEN"},
        )

    def test_the_mirror_job_runs_only_on_main_in_its_environment(self):
        settings = self.jobs["mirror"].split("\n    steps:\n")[0].splitlines()
        self.assertIn("    needs: stage", settings)
        self.assertIn("    environment: typst-mirror", settings)
        self.assertIn(
            "    if: github.repository == 'alphal00p/gammaloop'"
            " && github.ref == 'refs/heads/main'",
            settings,
        )

    def test_the_snapshots_are_verified_before_the_mirrors_are_checked_out(self):
        self.assertIn("      snapshots_sha256: ", self.jobs["stage"])
        mirror = self.jobs["mirror"]
        positions = [
            mirror.index(text)
            for text in (
                "uses: actions/download-artifact@",
                "${{ needs.stage.outputs.snapshots_sha256 }}",
                "tar --extract",
                "uses: actions/checkout@",
                "push origin",
            )
        ]
        self.assertEqual(positions, sorted(positions))


def step_script(job: str, name: str) -> str:
    """Return the shell script of a named step of a workflow job."""

    _, step = job.split(f"name: {name}\n")
    _, script = step.split("        run: |\n", 1)
    lines = []
    for line in script.splitlines():
        if line and not line.startswith(" " * 10):
            break
        lines.append(line[10:])
    return "\n".join(lines)


class MirrorScriptTests(unittest.TestCase):
    """Run the scripts of the mirror workflow against local repositories."""

    MIRRORS = ("kurvst", "linnest")

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.workflow = (
            ROOT / ".github/workflows/mirror-typst-packages.yml"
        ).read_text()
        _, self.jobs = workflow_jobs(self.workflow)
        python = self.root / "bin/python3"
        python.parent.mkdir()
        python.symlink_to(sys.executable)
        identity = {
            f"GIT_{role}_{field}": value
            for role in ("AUTHOR", "COMMITTER")
            for field, value in (("NAME", "Test"), ("EMAIL", "test@example.test"))
        }
        self.environment = {
            **{k: v for k, v in os.environ.items() if not k.startswith("GIT_")},
            **identity,
            "PATH": f"{python.parent}{os.pathsep}{os.environ['PATH']}",
            "GIT_CONFIG_GLOBAL": os.devnull,
            "GIT_CONFIG_NOSYSTEM": "1",
            "GITHUB_SERVER_URL": self.root.as_uri(),
            "GITHUB_REF": "refs/heads/main",
        }

        self.origin = self.root / "owner/project"
        self.git(self.root, "init", "-q", "-b", "main", str(self.origin))
        # GitHub serves partial fetches too.
        self.git(self.origin, "config", "uploadpack.allowFilter", "true")
        self.older = self.commit("0.1.0")
        for package in self.MIRRORS:
            self.git(self.root, "init", "-q", "--bare", "-b", "main", f"{package}.git")
            seed = self.root / "seed" / package
            self.git(self.root, "init", "-q", "-b", "main", str(seed))
            self.git(seed, "commit", "-q", "--allow-empty", "-m", "start")
            self.git(seed, "push", "-q", str(self.root / f"{package}.git"), "main")

    def git(self, root: Path, *arguments: str) -> str:
        return subprocess.run(
            ["git", *arguments],
            cwd=root,
            env=self.environment,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()

    def commit(self, version: str) -> str:
        """Commit both packages at a version to main of the source repository."""

        for package in self.MIRRORS:
            path = self.origin / f"crates/{package}/typst/typst.toml"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f'[package]\nname = "{package}"\nversion = "{version}"\n')
        return self.commit_all(version)

    def commit_all(self, message: str) -> str:
        self.git(self.origin, "add", ".")
        self.git(self.origin, "commit", "-qm", message)
        return self.git(self.origin, "rev-parse", "HEAD")

    def run_step(self, job: str, name: str, workspace: Path, **variables: str):
        """Run a step as GitHub runs it; return its result and its outputs."""

        outputs = workspace / "outputs"
        outputs.write_text("")
        result = subprocess.run(
            ["bash", "--noprofile", "--norc", "-eo", "pipefail", "-c"]
            + [step_script(self.jobs[job], name)],
            cwd=workspace,
            env={
                **self.environment,
                "RUNNER_TEMP": str(workspace / "temp"),
                "GITHUB_OUTPUT": str(outputs),
                **variables,
            },
            check=False,
            capture_output=True,
            text=True,
        )
        return result, dict(
            line.split("=", 1) for line in outputs.read_text().splitlines()
        )

    def workspace(self) -> Path:
        workspace = Path(tempfile.mkdtemp(dir=self.root))
        (workspace / "temp").mkdir()
        return workspace

    def mirror(self, source: str, tag_packages: str = ""):
        """Run the steps of the mirror job that follow its checkouts."""

        workspace = self.workspace()
        for package in self.MIRRORS:
            snapshot = workspace / "temp/snapshots" / package
            snapshot.mkdir(parents=True)
            manifest_text = self.git(
                self.origin, "show", f"{source}:crates/{package}/typst/typst.toml"
            )
            (snapshot / "typst.toml").write_text(f"{manifest_text}\n")
            bare = str(self.root / f"{package}.git")
            self.git(workspace, "clone", "-q", bare, f"mirrors/{package}")
        update, _ = self.run_step("mirror", "Update the mirror checkouts", workspace)
        self.assertEqual(update.returncode, 0, update.stderr)
        variables = {"SOURCE_REPOSITORY": "owner/project", "SOURCE_SHA": source}
        if tag_packages:
            step = "Tag released snapshots"
            variables["TAG_PACKAGES"] = tag_packages
        else:
            step = "Push mirror snapshots"
            variables["MIRRORED_PATHS"] = self.mirrored_paths()
        result, _ = self.run_step("mirror", step, workspace, **variables)
        self.assertEqual(result.returncode, 0, result.stderr)
        return result.stdout

    def mirrored_paths(self) -> str:
        _, block = self.jobs["mirror"].split("          MIRRORED_PATHS: |\n")
        return re.sub(
            r"^ {12}", "", block.split("        run: |\n")[0], flags=re.MULTILINE
        )

    def mirror_heads(self) -> dict[str, str]:
        return {
            package: self.git(self.root / f"{package}.git", "rev-parse", "main")
            for package in self.MIRRORS
        }

    def assert_mirrored(self, version: str, source: str) -> None:
        for package in self.MIRRORS:
            bare = self.root / f"{package}.git"
            self.assertIn(
                f'version = "{version}"', self.git(bare, "show", "main:typst.toml")
            )
            self.assertIn(source, self.git(bare, "log", "-1", "--format=%B", "main"))

    def test_the_mirrored_paths_are_those_that_trigger_the_workflow(self):
        _, block = self.workflow.split("    paths:\n")
        triggers = re.findall(
            r"^      - '(.*)'$", block.split("  workflow_dispatch:")[0], re.MULTILINE
        )
        self.assertTrue(triggers)
        self.assertEqual(self.mirrored_paths().splitlines(), triggers)

    def test_a_rerun_of_an_older_commit_leaves_newer_mirrors_alone(self):
        self.mirror(self.older)
        self.assert_mirrored("0.1.0", self.older)
        newer = self.commit("0.2.0")
        self.mirror(newer)
        self.assert_mirrored("0.2.0", newer)
        heads = self.mirror_heads()

        self.assertIn("::notice::main has newer", self.mirror(self.older))
        self.assertEqual(self.mirror_heads(), heads)

    def test_an_older_commit_does_not_overtake_an_unpublished_one(self):
        heads = self.mirror_heads()
        self.commit("0.2.0")
        self.assertIn("::notice::main has newer", self.mirror(self.older))
        self.assertEqual(self.mirror_heads(), heads)

    def test_unrelated_commits_on_main_do_not_hold_back_a_snapshot(self):
        # Such a commit starts no run that could mirror the packages instead.
        (self.origin / "README.md").write_text("unrelated\n")
        self.commit_all("unrelated")
        self.assertNotIn("::notice::", self.mirror(self.older))
        self.assert_mirrored("0.1.0", self.older)

    def test_a_failed_comparison_with_main_fails_the_push(self):
        heads = self.mirror_heads()
        workspace = self.workspace()
        result, _ = self.run_step(
            "mirror",
            "Push mirror snapshots",
            workspace,
            SOURCE_REPOSITORY="owner/missing",
            SOURCE_SHA=self.older,
            MIRRORED_PATHS=self.mirrored_paths(),
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertNotIn("::notice::", result.stdout)
        self.assertEqual(self.mirror_heads(), heads)

    def test_an_older_release_is_tagged_without_moving_the_mirrors(self):
        newer = self.commit("0.2.0")
        self.mirror(newer)
        heads = self.mirror_heads()
        self.mirror(self.older, tag_packages="kurvst linnest tydenso")
        self.assertEqual(self.mirror_heads(), heads)
        for package in self.MIRRORS:
            bare = self.root / f"{package}.git"
            self.assertIn(
                'version = "0.1.0"', self.git(bare, "show", "v0.1.0:typst.toml")
            )

    def select_source(self, tag_packages: str):
        """Run the input checks of the stage job for a release of the older commit."""

        workspace = self.workspace()
        scripts = workspace / "tools/.github/scripts"
        scripts.parent.mkdir(parents=True)
        scripts.symlink_to(ROOT / ".github/scripts")
        self.git(workspace, "clone", "-q", self.origin.as_uri(), "source")
        return self.run_step(
            "stage",
            "Select the source commit",
            workspace,
            GITHUB_SHA=self.git(self.origin, "rev-parse", "main"),
            SOURCE_COMMIT=self.older,
            RELEASE_TAG="v1.0.0",
            TAG_PACKAGES=tag_packages,
        )

    def test_tag_packages_accepts_every_registered_package(self):
        self.git(self.origin, "tag", "v1.0.0", self.older)
        self.commit("0.2.0")
        names = " ".join(package.name for package in typst_packages.PACKAGES)
        self.assertEqual(names, "kurvst linnest tydenso")
        for requested in (names, f"  {names} "):
            with self.subTest(tag_packages=requested):
                result, outputs = self.select_source(requested)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(outputs, {"commit": self.older, "tag_packages": names})

    def test_tag_packages_rejects_unknown_names(self):
        self.git(self.origin, "tag", "v1.0.0", self.older)
        for requested, problem in (
            ("linest", "unknown package linest"),
            ("kurvst linest", "unknown package linest"),
            ("kurvst\nlinnest", "single line"),
            ("kurvst\r\nlinnest", "single line"),
            ("kurvst,linnest", "unknown package kurvst,linnest"),
            ("*", "unknown package *"),
            (" ", "names no package"),
        ):
            with self.subTest(tag_packages=requested):
                result, outputs = self.select_source(requested)
                self.assertNotEqual(result.returncode, 0)
                self.assertRegex(result.stdout, r"^::error::tag_packages ")
                self.assertIn(problem, result.stdout)
                self.assertEqual(outputs, {})

    def test_altered_snapshots_are_rejected_before_they_are_extracted(self):
        # The order of the steps puts this check before the mirror checkouts.
        workspace = self.workspace()
        archive = workspace / "temp/staged/snapshots.tar"
        archive.parent.mkdir()
        with tarfile.open(archive, "w") as snapshots:
            snapshots.add(self.origin / "crates/kurvst/typst", "kurvst")
        digest = hashlib.sha256(archive.read_bytes()).hexdigest()
        extracted = workspace / "temp/snapshots"

        def verify():
            return self.run_step(
                "mirror", "Verify the snapshots", workspace, SNAPSHOTS_SHA256=digest
            )[0]

        original = archive.read_bytes()
        archive.write_bytes(original.replace(b"0.1.0", b"6.6.6"))
        result = verify()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(
            "::error::the downloaded snapshots have the digest", result.stdout
        )
        self.assertFalse(extracted.exists())

        archive.write_bytes(original)
        result = verify()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((extracted / "kurvst/typst.toml").is_file())


class TagFilterTests(unittest.TestCase):
    def test_reads_the_documentation_workflow_tag_filters(self):
        filters = docs_filters()
        for pattern in ["v*", "linnet-v*", "feynkit-*-v*", "idenso-community-v*"]:
            self.assertIn(pattern, filters)
        self.assertNotIn("main", filters)

    def test_reads_compact_lists_and_ignores_other_triggers(self):
        workflow = """name: Example
on:
  pull_request:
    tags:
      - ignored-v*
  push:
    branches:
    - main
    tags:
    - "a-v*"
    - 'b-v*'
    paths:
      - docs/**
  workflow_dispatch:
jobs:
  tags:
    - not-a-filter
"""
        self.assertEqual(release_source.docs_tag_filters(workflow), ["a-v*", "b-v*"])

    def test_rejects_inline_tag_lists(self):
        workflow = "on:\n  push:\n    tags: ['v*']\n"
        with self.assertRaisesRegex(ReleaseSourceError, "one per line"):
            release_source.docs_tag_filters(workflow)

    def test_matches_github_filter_wildcards(self):
        match = release_source.matches_tag_filter
        self.assertTrue(match("feynkit-tropical-v0.1.0", "feynkit-*-v*"))
        self.assertFalse(match("feynkit-v0.1.0", "feynkit-*-v*"))
        self.assertFalse(match("linnest-v0.1.0", "linnet-v*"))
        self.assertFalse(match("a/b-v1", "*-v*"))
        self.assertTrue(match("a/b-v1", "**-v*"))
        for pattern in ["v?", "v+", "v[0-9]", "!v*"]:
            with self.subTest(pattern=pattern), self.assertRaises(ReleaseSourceError):
                match("v1", pattern)


def manifest(name: str, version: str, *, publish: bool = True, body: str = "") -> str:
    lines = [
        "[package]",
        f'name = "{name}"',
        f'version = "{version}"',
        "license.workspace = true",
        f'description = "The {name} test crate"',
        'repository = "https://github.com/alphal00p/gammaloop"',
    ]
    if not publish:
        lines.append("publish = false")
    return "\n".join(lines) + "\n" + body


class Registry:
    """A fake crates.io API that records lookups."""

    def __init__(self, states=None):
        self.states = states or {}
        self.lookups = []

    def __call__(self, name, version):
        self.lookups.append((name, version))
        return self.states.get((name, version), RegistryVersion(published=True))


class FixtureWorkspace:
    """A minimal workspace with three public crates and the private set."""

    PUBLISH = ("alpha", "beta", "gammaloop-api")

    def __init__(self, root: Path):
        self.root = root
        self.write(
            "Cargo.toml",
            '[workspace]\nmembers = []\n\n[workspace.package]\nlicense = "MIT"\n\n'
            "[workspace.dependencies]\n"
            'alpha = { path = "crates/alpha", version = "0.2.0" }\n'
            'serde = "1"\n',
        )
        self.write("Cargo.lock", "version = 4\n")
        self.write("LICENSE", MIT)
        self.write(".zenodo/records.json", json.dumps({"families": {}}))
        self.write(
            "release-plz.toml",
            "".join(
                f'[[package]]\nname = "{name}"\nrelease = false\n\n'
                for name in sorted(PRIVATE_CRATES)
            ),
        )
        for name in PRIVATE_CRATES:
            path = (
                "tests/Cargo.toml"
                if name == "gammaloop-integration-tests"
                else f"crates/{name}/Cargo.toml"
            )
            self.write(path, manifest(name, "0.1.0", publish=False))
        self.crate("alpha", "0.2.0", "[dependencies]\nserde.workspace = true\n")
        self.crate("beta", "0.1.0", "[dependencies]\nalpha.workspace = true\n")
        self.crate("gammaloop-api", "0.3.5")

    def write(self, path: str, text: str) -> None:
        target = self.root / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text)

    def crate(
        self, name: str, version: str, body: str = "", *, publish: bool = True
    ) -> None:
        self.write(
            f"crates/{name}/Cargo.toml",
            manifest(name, version, publish=publish, body=body),
        )

    def validate(self, crate="beta", version="0.1.0", registry=None, publish=PUBLISH):
        registry = registry or Registry()
        release_source.validate_single_crate(
            self.root, crate, version, publish, lookup=registry
        )
        return registry


class SingleCrateTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.workspace = FixtureWorkspace(Path(directory.name))

    def test_accepts_a_crate_whose_dependencies_are_published(self):
        registry = self.workspace.validate()
        self.assertEqual(registry.lookups, [("alpha", "0.2.0")])

    def test_checks_every_published_internal_dependency_kind(self):
        self.workspace.crate("delta", "1.0.0")
        self.workspace.crate("epsilon", "1.1.0")
        self.workspace.crate("zeta", "0.0.1")
        self.workspace.crate(
            "beta",
            "0.1.0",
            "[dependencies]\nalpha.workspace = true\n\n"
            '[build-dependencies]\ndelta = { path = "../delta", version = "1.0.0" }\n\n'
            '[dev-dependencies]\nepsilon = { path = "../epsilon", version = "1.1.0" }\n'
            # Cargo strips unversioned path dev-dependencies from the package.
            'zeta = { path = "../zeta" }\n\n'
            "[target.'cfg(unix)'.dependencies]\n"
            'unix-alpha = { package = "alpha", path = "../alpha", version = "0.2.0" }\n',
        )
        publish = (*FixtureWorkspace.PUBLISH, "delta", "epsilon", "zeta")
        registry = self.workspace.validate(publish=publish)
        self.assertEqual(
            registry.lookups,
            [("alpha", "0.2.0"), ("delta", "1.0.0"), ("epsilon", "1.1.0")],
        )

    def test_rejects_a_version_other_than_the_tag(self):
        with self.assertRaisesRegex(
            ReleaseSourceError, "beta has version 0.1.0, not the tag version 0.1.1"
        ):
            self.workspace.validate(version="0.1.1")

    def test_rejects_crates_outside_publish_crates(self):
        with self.assertRaisesRegex(
            ReleaseSourceError, "feynkit-py is not in PUBLISH_CRATES"
        ):
            self.workspace.validate(crate="feynkit-py")

    def test_rejects_a_publish_list_that_disagrees_with_the_manifests(self):
        self.workspace.crate("beta", "0.1.0", publish=False)
        with self.assertRaisesRegex(
            ReleaseSourceError, "allowlist mismatch.*missing=\\['beta'\\]"
        ):
            self.workspace.validate()

    def test_rejects_a_private_dependency(self):
        self.workspace.crate(
            "beta",
            "0.1.0",
            '[dependencies]\nlinnet-py = { path = "../linnet-py", version = "0.1.0" }\n',
        )
        with self.assertRaisesRegex(
            ReleaseSourceError, "depends on private crate linnet-py"
        ):
            self.workspace.validate()

    def test_rejects_wildcard_and_missing_requirements(self):
        for body, message in [
            ('[dependencies]\nserde = "*"\n', "wildcard requirement '\\*'"),
            ('[dependencies]\nserde = ">= x.*"\n', "wildcard requirement"),
            (
                '[dependencies]\nserde = { git = "https://example.invalid/serde" }\n',
                "serde needs a registry version requirement",
            ),
            (
                '[dependencies]\nalpha = { path = "../alpha" }\n',
                "alpha needs a registry version",
            ),
        ]:
            with self.subTest(body=body):
                self.workspace.crate("beta", "0.1.0", body)
                with self.assertRaisesRegex(ReleaseSourceError, message):
                    self.workspace.validate()

    def test_rejects_an_internal_requirement_other_than_the_workspace_version(self):
        self.workspace.crate(
            "beta",
            "0.1.0",
            '[dependencies]\nalpha = { path = "../alpha", version = "0.1.0" }\n',
        )
        with self.assertRaisesRegex(
            ReleaseSourceError, "alpha must require alpha 0.2.0"
        ):
            self.workspace.validate()

    def test_rejects_unpublished_and_yanked_workspace_dependencies(self):
        for state, status in [
            (RegistryVersion(published=False), "is not published"),
            (RegistryVersion(published=True, yanked=True), "is yanked"),
        ]:
            with self.subTest(status=status):
                registry = Registry({("alpha", "0.2.0"): state})
                with self.assertRaises(ReleaseSourceError) as raised:
                    self.workspace.validate(registry=registry)
                self.assertEqual(
                    str(raised.exception),
                    f"beta 0.1.0 depends on alpha 0.2.0, which {status} on crates.io; "
                    "release alpha-v0.2.0 first or run a full v0.3.5 release",
                )

    def test_checks_static_rules_before_querying_crates_io(self):
        self.workspace.crate("beta", "0.1.0", '[dependencies]\nserde = "*"\n')
        registry = Registry()
        with self.assertRaises(ReleaseSourceError):
            self.workspace.validate(registry=registry)
        self.assertEqual(registry.lookups, [])


class SingleCrateTypstTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.typst = TypstFixture(self.root)
        self.workspace = FixtureWorkspace(self.root)
        for crate in ("kurvst", "linnest", "clinnet"):
            self.workspace.crate(crate, "0.1.0")
        self.publish = (*FixtureWorkspace.PUBLISH, "kurvst", "linnest", "clinnet")

    def validate(self, crate):
        version = "0.3.5" if crate == "gammaloop-api" else "0.1.0"
        return self.workspace.validate(crate, version, publish=self.publish)

    def test_validates_the_typst_packages_a_crate_carries(self):
        for crate in ("kurvst", "linnest", "clinnet", "gammaloop-api", "beta"):
            with self.subTest(crate=crate):
                self.validate(crate)
        # Linnest's Typst package imports Kurvst, so every crate that carries
        # Linnest also requires a valid Kurvst package.
        (self.root / "crates/kurvst/typst/LICENSE").unlink()
        for crate in ("kurvst", "linnest", "clinnet", "gammaloop-api"):
            with (
                self.subTest(crate=crate),
                self.assertRaisesRegex(ReleaseSourceError, "kurvst has no LICENSE"),
            ):
                self.validate(crate)
        self.validate("beta")

    def test_checks_typst_packages_before_querying_crates_io(self):
        self.typst.write(LINNEST.source / "src/curve.typ", "#let curve = none\n")
        registry = Registry()
        with self.assertRaisesRegex(
            ReleaseSourceError, "src/curve.typ must import kurvst exactly once"
        ):
            self.workspace.validate(
                "clinnet", "0.1.0", registry=registry, publish=self.publish
            )
        self.assertEqual(registry.lookups, [])


class IntegrationFeatureTests(unittest.TestCase):
    def test_selects_features_that_enable_optional_public_crates(self):
        with tempfile.TemporaryDirectory() as directory:
            fixture = FixtureWorkspace(Path(directory))
            fixture.crate(
                "beta",
                "0.1.0",
                "[dependencies]\n"
                "alpha = { workspace = true, optional = true }\n"
                'renamed = { package = "gammaloop-api", path = "../gammaloop-api", '
                'version = "0.3.5", optional = true }\n'
                'serde = { version = "1", optional = true }\n\n'
                "[features]\n"
                'default = ["with-alpha"]\n'
                'with-alpha = ["dep:alpha"]\n'
                'alpha-extra = ["alpha/extra"]\n'
                'weak = ["alpha?/extra"]\n'
                'serde = ["dep:serde"]\n'
                "plain = []\n",
            )
            workspace = release_source.load_workspace(fixture.root)
            # `renamed` is never named with dep:, so Cargo gives it an implicit feature.
            self.assertEqual(
                release_source.integration_features(
                    workspace, "beta", FixtureWorkspace.PUBLISH
                ),
                ["alpha-extra", "renamed"],
            )

    def test_repository_selections(self):
        workspace = release_source.load_workspace(ROOT)
        crates = release_publish_crates()
        for crate, expected in [
            ("feynkit", ["tropical", "ufo"]),
            ("linnet", ["symbolica"]),
            ("spenso", ["symbolica"]),
            ("feynkit-graph", ["svg"]),
            ("kurvst", []),
        ]:
            with self.subTest(crate=crate):
                self.assertEqual(
                    release_source.integration_features(workspace, crate, crates),
                    expected,
                )


class MonorepoTests(unittest.TestCase):
    def test_requires_dependencies_before_their_dependants(self):
        with tempfile.TemporaryDirectory() as directory:
            workspace = release_source.load_workspace(
                FixtureWorkspace(Path(directory)).root
            )
            order = ("beta", "alpha", "gammaloop-api")
            with self.assertRaisesRegex(
                ReleaseSourceError, "must list alpha before its dependant beta"
            ):
                release_source.check_dependencies(workspace, order, order)
            internal = release_source.check_dependencies(
                workspace, FixtureWorkspace.PUBLISH, FixtureWorkspace.PUBLISH
            )
            self.assertEqual(internal["beta"], {"alpha": "0.2.0"})

    def test_repository_satisfies_the_static_release_rules(self):
        crates = release_publish_crates()
        workspace = release_source.load_workspace(ROOT)
        release_source.check_package_sets(workspace, crates)
        release_source.check_stable_versions(workspace, crates)
        release_source.check_workspace_dependency_versions(workspace)
        internal = release_source.check_dependencies(workspace, crates, crates)
        self.assertEqual(internal["symbolica-notation"], {})
        self.assertIn("feynkit-model", internal["feynkit"])
        release_source.check_python_distribution(
            workspace, workspace.packages["gammaloop-api"].version
        )
        families = release_source.load_zenodo_families(ROOT, crates)
        self.assertEqual(
            sorted(release_source.component_families(families)),
            ["feynkit", "idenso", "linnet", "spenso", "vakint"],
        )
        release_source.check_package_metadata(workspace, crates)
        release_source.check_typst_packages(ROOT, typst_packages.checked_by(None))


def git(root: Path, *arguments: str) -> str:
    return subprocess.run(
        ["git", *arguments], cwd=root, check=True, capture_output=True, text=True
    ).stdout


class ComponentFamilyTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.family = {
            "title": "fam",
            "version_source": "crates/fam/Cargo.toml",
            "tag": "fam-v{version}",
            "production_baseline_version": "0.1.0",
            "metadata_file": ".zenodo/metadata/fam.json",
            "citation_file": "crates/fam/CITATION.cff",
            "archive_paths": ["crates/fam"],
            "crates": ["fam"],
        }
        git(self.root, "init", "-q")
        for key, value in [
            ("user.email", "test@example.test"),
            ("user.name", "Test"),
            ("commit.gpgsign", "false"),
            ("tag.gpgsign", "false"),
        ]:
            git(self.root, "config", key, value)
        self.write(
            ".zenodo/records.json", json.dumps({"families": {"fam": self.family}})
        )
        self.write(".zenodo/metadata/fam.json", "{}")
        self.write("crates/fam/CITATION.cff", "cff-version: 1.2.0\n")
        self.release("0.2.0")

    def write(self, path: str, text: str) -> None:
        target = self.root / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text)

    def release(self, version: str, source: str = "") -> None:
        self.version = version
        self.write("crates/fam/Cargo.toml", manifest("fam", version))
        self.write("crates/fam/src.txt", source)
        git(self.root, "add", ".")
        git(self.root, "commit", "-qm", f"fam {version}")

    def check(self):
        release_source.check_component_families(
            self.root, {"fam": self.family}, {"fam": self.version}, ["fam"]
        )

    def test_first_version_must_pass_the_baseline(self):
        self.check()
        self.release("0.1.0", "older")
        with self.assertRaisesRegex(ReleaseSourceError, "must be newer than 0.1.0"):
            self.check()

    def test_a_pushed_tag_cannot_carry_a_version_at_or_below_the_baseline(self):
        # The pushed tag is the family's only tag, so it must not count as its
        # own predecessor.
        for version in ["0.1.0", "0.0.9"]:
            with self.subTest(version=version):
                self.release(version, f"tagged {version}")
                git(self.root, "tag", "-a", f"fam-v{version}", "-m", f"fam {version}")
                with self.assertRaisesRegex(
                    ReleaseSourceError, "versions must be newer than 0.1.0"
                ):
                    self.check()
                git(self.root, "tag", "-d", f"fam-v{version}")

    def test_a_tagged_version_cannot_change(self):
        git(self.root, "tag", "-a", "fam-v0.2.0", "-m", "fam 0.2.0")
        self.check()
        self.release("0.2.0", "changed")
        with self.assertRaisesRegex(ReleaseSourceError, "changed since fam-v0.2.0"):
            self.check()
        self.release("0.3.0", "changed")
        self.check()
        self.release("0.1.5", "older")
        with self.assertRaisesRegex(ReleaseSourceError, "regresses from fam-v0.2.0"):
            self.check()

    def test_package_tags_must_be_annotated(self):
        git(self.root, "tag", "fam-v0.2.0")
        with self.assertRaisesRegex(ReleaseSourceError, "must be an annotated tag"):
            self.check()


class UnrelatedPackageTagTests(unittest.TestCase):
    """Tags of other packages that share a family's prefix are not its tags."""

    PUBLISH = (
        *FixtureWorkspace.PUBLISH,
        "gammalooprs",
        "feynkit",
        "kurvst",
        "linnest",
    )

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        # A full release validates every Typst package.
        TypstFixture(self.root)
        workspace = FixtureWorkspace(self.root)
        workspace.crate("gammalooprs", "0.3.5")
        workspace.crate("feynkit", "0.1.0")
        workspace.crate("kurvst", "0.1.0")
        workspace.crate("linnest", "0.1.0")
        workspace.write(
            "pyproject.toml",
            '[project]\nname = "gammaloop"\ndynamic = ["version"]\n'
            'license = { file = "LICENSE" }\n\n'
            '[tool.maturin]\nmanifest-path = "crates/gammaloop-api/Cargo.toml"\n',
        )

        def family(name, version_source, tag, baseline, archive_paths, crates):
            return {
                "title": name,
                "version_source": version_source,
                "tag": tag,
                "marker": f"https://example.test/#zenodo-family-{name}",
                "concept_recid": None,
                "production_baseline_version": baseline,
                "metadata_file": f".zenodo/metadata/{name}.json",
                "citation_file": f".zenodo/citation/{name}.cff",
                "full_repository": not archive_paths,
                "archive_paths": archive_paths,
                "crates": crates,
                "include_sdist": False,
            }

        families = {
            "gammaloop-monorepo": family(
                "gammaloop-monorepo", "release", "v{version}", "0.3.4", [], []
            ),
            "gammaloop": family(
                "gammaloop",
                "crates/gammaloop-api/Cargo.toml",
                "v{version}",
                "0.3.4",
                ["crates/gammalooprs", "crates/gammaloop-api"],
                ["gammalooprs", "gammaloop-api"],
            ),
            "feynkit": family(
                "feynkit",
                "crates/feynkit/Cargo.toml",
                "feynkit-v{version}",
                None,
                ["crates/feynkit"],
                ["feynkit"],
            ),
        }
        workspace.write(
            ".zenodo/records.json",
            json.dumps(
                {
                    "schema": 1,
                    "repository": "https://example.test/gammaloop",
                    "community": "community",
                    "grant": "grant",
                    "families": families,
                }
            ),
        )
        for name in families:
            workspace.write(f".zenodo/metadata/{name}.json", "{}")
            workspace.write(f".zenodo/citation/{name}.cff", "cff-version: 1.2.0\n")
        git(self.root, "init", "-q")
        for key, value in [
            ("user.email", "test@example.test"),
            ("user.name", "Test"),
            ("commit.gpgsign", "false"),
            ("tag.gpgsign", "false"),
        ]:
            git(self.root, "config", key, value)
        git(self.root, "add", ".")
        git(self.root, "commit", "-qm", "release")
        # feynkit-v* also matches this tag of another package.
        git(self.root, "tag", "-a", "feynkit-viewer-v0.1.0", "-m", "feynkit-viewer")

    def test_a_full_release_ignores_them(self):
        release_source.validate_monorepo(self.root, "0.3.5", self.PUBLISH)

    def test_a_full_release_validates_every_typst_package(self):
        (self.root / "tydenso/typst/README.md").unlink()
        with self.assertRaisesRegex(ReleaseSourceError, "tydenso has no README.md"):
            release_source.validate_monorepo(self.root, "0.3.5", self.PUBLISH)

    def test_a_family_crate_release_ignores_them(self):
        git(self.root, "tag", "-a", "feynkit-v0.1.0", "-m", "feynkit 0.1.0")
        registry = Registry()
        release_source.validate_single_crate(
            self.root, "feynkit", "0.1.0", self.PUBLISH, lookup=registry
        )
        self.assertEqual(registry.lookups, [])


class CommandLineTests(unittest.TestCase):
    def run_main(self, *arguments):
        with tempfile.TemporaryFile("w+") as output:
            result = subprocess.run(
                [sys.executable, "-B", str(Path(release_source.__file__)), *arguments],
                cwd=ROOT,
                check=False,
                stdout=output,
                stderr=subprocess.PIPE,
                text=True,
            )
            output.seek(0)
            return result.returncode, output.read(), result.stderr

    def select_arguments(self, *arguments):
        return (
            "select",
            *arguments,
            "--publish-crates",
            " ".join(release_publish_crates()),
            "--docs-workflow",
            ".github/workflows/docs-pages.yml",
        )

    def test_select_prints_workflow_outputs(self):
        code, output, _ = self.run_main(
            *self.select_arguments("--event", "push", "--ref-name", "linnet-v0.18.0")
        )
        self.assertEqual(code, 0)
        self.assertEqual(
            output.splitlines(),
            [
                "should-run=true",
                "mode=single-crate",
                "crate=linnet",
                "tag=linnet-v0.18.0",
                "version=0.18.0",
                "target-crates=linnet",
                "release-name=linnet 0.18.0",
                "docs-snapshot=true",
                "typst-packages=",
                "typst-submissions=",
            ],
        )

    def test_select_skips_other_tags_and_rejects_invalid_dispatches(self):
        code, output, error = self.run_main(
            *self.select_arguments(
                "--event", "push", "--ref-name", "gammaloop-python-v1.0.0"
            )
        )
        self.assertEqual((code, output), (0, "should-run=false\n"))
        self.assertIn("nothing to release", error)
        code, output, _ = self.run_main(
            *self.select_arguments(
                "--event", "push", "--ref-name", "feynkit-viewer-v0.1.0"
            )
        )
        self.assertEqual((code, output), (0, "should-run=false\n"))
        code, output, _ = self.run_main(
            "integration-features",
            "--crate",
            "feynkit",
            "--publish-crates",
            " ".join(release_publish_crates()),
        )
        self.assertEqual((code, output), (0, "tropical,ufo\n"))
        code, output, error = self.run_main(
            *self.select_arguments(
                "--event",
                "workflow_dispatch",
                "--version",
                "0.1.0",
                "--crate",
                "feynkit-py",
            )
        )
        self.assertEqual((code, output), (1, ""))
        self.assertIn("'feynkit-py' is not in PUBLISH_CRATES", error)


if __name__ == "__main__":
    unittest.main()
