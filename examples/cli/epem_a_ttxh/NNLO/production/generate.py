"""Generate the GammaLoop states of the production.

generate.py [--graphs GL134,GL638] [--cores 4] [--program second]
"""

import argparse
import subprocess
import time

from common import GRAPHS, REPO, WORK, card, program


def generate(graph, cores, version):
    """Generate the state of one graph; returns the seconds, or None if it exists already."""
    state = WORK / "states" / graph
    if (state / "state_manifest.toml").exists():
        return None
    state.parent.mkdir(parents=True, exist_ok=True)
    log = WORK / "logs" / f"generate_{graph}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    argv = [
        str(program(version)),
        str(card(graph)),
        "run",
        "-D",
        f"generate_cores={cores}",
    ]
    started = time.time()
    with log.open("w") as output:
        subprocess.run(
            [*argv, "-c", "run generate; quit -n"],
            cwd=REPO,
            stdin=subprocess.DEVNULL,
            stdout=output,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if not (state / "state_manifest.toml").exists():
        raise SystemExit(f"{graph}: generation failed, see {log}")
    return time.time() - started


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graphs", help="comma-separated, default: all 166")
    parser.add_argument("--cores", type=int, default=4)
    parser.add_argument("--program", default="second", choices=("first", "second"))
    arguments = parser.parse_args()
    for graph in arguments.graphs.split(",") if arguments.graphs else GRAPHS:
        seconds = generate(graph, arguments.cores, arguments.program)
        print(graph, "exists" if seconds is None else f"{seconds:.0f} s", flush=True)


if __name__ == "__main__":
    main()
