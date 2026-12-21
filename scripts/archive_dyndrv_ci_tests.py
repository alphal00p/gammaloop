"""Present prebuilt cargo-dyndrv executables to Nextest's archive command."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


def stage_artifacts(records):
    workspace = Path.cwd()
    target_dir = workspace / "target"
    metadata = json.loads(
        subprocess.check_output(
            [
                os.environ["DYNDRV_REAL_CARGO"],
                "metadata",
                "--offline",
                "--no-deps",
                "--format-version",
                "1",
            ]
        )
    )
    packages = {package["name"]: package for package in metadata["packages"]}
    messages = []
    for record in json.loads(Path(records).read_text()):
        package = packages[record["package"]]
        (target,) = (
            target
            for target in package["targets"]
            if target["name"] == record["target"] and target["kind"] == record["kind"]
        )
        source = Path(record["binary"])
        profile_dir = target_dir / record["profile"]
        is_test = record["test"]
        destination = (
            profile_dir / "deps" / source.name
            if is_test
            else profile_dir / record["target"]
        )
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, destination)
        destination.chmod(0o755)
        messages.append(
            {
                "reason": "compiler-artifact",
                "package_id": package["id"],
                "manifest_path": package["manifest_path"],
                "target": target,
                "profile": {
                    "opt_level": "0",
                    "debuginfo": 0,
                    "debug_assertions": True,
                    "overflow_checks": True,
                    "test": is_test,
                },
                "features": record["features"],
                "filenames": [str(destination)],
                "executable": str(destination),
                "fresh": True,
            }
        )
    messages.append({"reason": "build-finished", "success": True})
    Path(os.environ["DYNDRV_NEXTEST_MESSAGES"]).write_text(
        "".join(json.dumps(message) + "\n" for message in messages)
    )


def cargo(argv):
    command = next((arg for arg in argv if not arg.startswith("-")), "")
    if command == "test":
        if "--no-run" not in argv or "json-render-diagnostics" not in argv:
            raise ValueError("expected Nextest's non-running Cargo JSON build request")
        sys.stdout.write(Path(os.environ["DYNDRV_NEXTEST_MESSAGES"]).read_text())
    else:
        real_cargo = os.environ["DYNDRV_REAL_CARGO"]
        os.execv(real_cargo, [real_cargo, *argv])


if __name__ == "__main__":
    if sys.argv[1] == "stage":
        stage_artifacts(sys.argv[2])
    else:
        cargo(sys.argv[1:])
