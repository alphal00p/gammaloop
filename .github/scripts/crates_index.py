"""Wait until a crate version is served by the crates.io sparse index.

The crates.io API can report a new version before the sparse index CDN serves
it, while Cargo resolves the next crate's dependencies from the index. The
release workflow runs this after each upload, before publishing dependants.

Usage: crates_index.py --user-agent AGENT CRATE VERSION CHECKSUM
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.error
import urllib.request
from collections.abc import Callable

INDEX_URL = "https://index.crates.io"


def sparse_index_path(name: str) -> str:
    """Return a crate's file path in the sparse index, following Cargo's layout."""
    name = name.lower()
    match len(name):
        case 0:
            raise ValueError("crate names cannot be empty")
        case 1 | 2:
            return f"{len(name)}/{name}"
        case 3:
            return f"3/{name[0]}/{name}"
        case _:
            return f"{name[:2]}/{name[2:4]}/{name}"


def has_version(index_file: str, version: str, checksum: str) -> bool:
    """Return whether a sparse index file lists `version` with `checksum`.

    A listed version with another checksum, or a yanked one, raises ValueError:
    waiting longer cannot make the index agree with the uploaded archive, and
    Cargo does not resolve dependants to a yanked version.
    """
    for line in index_file.splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        if record["vers"] != version:
            continue
        if record["cksum"] != checksum:
            raise ValueError(
                f"the index lists {version} with checksum {record['cksum']}, "
                f"not {checksum}"
            )
        if record.get("yanked"):
            raise ValueError(f"the index lists {version} as yanked")
        return True
    return False


def fetch_index_file(url: str, user_agent: str) -> str | None:
    """Return the index file at `url`, or None while the crate is not listed."""
    request = urllib.request.Request(
        url, headers={"User-Agent": user_agent, "Cache-Control": "no-cache"}
    )
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            return response.read().decode("utf-8")
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise


def wait_for_version(
    crate: str,
    version: str,
    checksum: str,
    *,
    user_agent: str,
    attempts: int = 60,
    delay: float = 10.0,
    fetch: Callable[[str, str], str | None] = fetch_index_file,
    sleep: Callable[[float], None] = time.sleep,
) -> bool:
    """Poll the sparse index at most `attempts` times; return whether it caught up."""
    url = f"{INDEX_URL}/{sparse_index_path(crate)}"
    for attempt in range(attempts):
        if attempt:
            sleep(delay)
        try:
            index_file = fetch(url, user_agent)
        except OSError as error:
            print(f"{url}: {error}; retrying", file=sys.stderr)
            continue
        if index_file is not None and has_version(index_file, version, checksum):
            return True
    return False


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--user-agent", required=True)
    parser.add_argument("--attempts", type=int, default=60)
    parser.add_argument("--delay", type=float, default=10.0)
    parser.add_argument("crate")
    parser.add_argument("version")
    parser.add_argument("checksum")
    args = parser.parse_args(argv)

    try:
        found = wait_for_version(
            args.crate,
            args.version,
            args.checksum,
            user_agent=args.user_agent,
            attempts=args.attempts,
            delay=args.delay,
        )
    except ValueError as error:
        raise SystemExit(f"{args.crate}: {error}") from None
    if not found:
        raise SystemExit(
            f"{args.crate} {args.version} did not reach the sparse index "
            f"after {args.attempts} attempts"
        )
    print(f"{args.crate} {args.version} is in the sparse index")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
