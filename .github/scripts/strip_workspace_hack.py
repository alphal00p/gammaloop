"""Remove the private workspace-hack crate from public crate manifests.

`gammaloop-workspace-hack` unifies dependency features inside this workspace and
is never published. Release jobs run this script in their own checkout before
packaging, then restore the manifests with `git checkout`. `cargo hakari
publish` cannot replace it: Linnet and Spenso name the dependency in features.

Usage: strip_workspace_hack.py CRATE...
"""

from __future__ import annotations

import argparse
import re
import tomllib
from pathlib import Path

HACK = "gammaloop-workspace-hack"
_DEPENDENCY = re.compile(rf"^{re.escape(HACK)}\s*=")
_FEATURE_ENTRIES = {f'"dep:{HACK}",', f'"dep:{HACK}"'}


def strip_manifest(text: str) -> str:
    """Return a manifest without its workspace-hack dependencies and feature entries.

    Only the layout written by `cargo hakari` is accepted: one dependency per
    line and one feature entry per line. Any other reference raises ValueError
    instead of being published.
    """
    stripped = "".join(
        line
        for line in text.splitlines(keepends=True)
        if not _DEPENDENCY.match(line) and line.strip() not in _FEATURE_ENTRIES
    )
    if HACK in stripped:
        raise ValueError(f"cannot remove every {HACK} reference")
    tomllib.loads(stripped)
    return stripped


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("crates", nargs="+", help="public crates to strip")
    args = parser.parse_args(argv)

    requested = set(args.crates)
    found = set()
    for path in sorted(Path("crates").glob("*/Cargo.toml")):
        text = path.read_text(encoding="utf-8")
        name = tomllib.loads(text)["package"]["name"]
        if name not in requested:
            continue
        found.add(name)
        if HACK not in text:
            continue
        try:
            path.write_text(strip_manifest(text), encoding="utf-8")
        except ValueError as error:
            raise SystemExit(f"{path}: {error}") from None
        print(f"removed {HACK} from {path}")
    if missing := requested - found:
        raise SystemExit(f"no workspace manifest for {sorted(missing)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
