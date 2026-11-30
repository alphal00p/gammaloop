"""Bind a static cargo-dyndrv compiler plan inside an ordinary Nix builder."""

import json
import os
import subprocess
from pathlib import Path


def main():
    recipe = json.loads(Path(os.environ["unitRecipePath"]).read_text())
    package = recipe["package"]
    unit = recipe["unit"]
    source = Path(recipe["source"])
    directory = source / (package["directory"] or "")
    env = (
        os.environ
        | package["environment"]
        | {
            "CARGO_MANIFEST_DIR": str(directory),
            "CARGO_MANIFEST_PATH": str(directory / "Cargo.toml"),
            "CARGO": recipe["cargo"],
            "RUSTC": recipe["rustc"],
            "RUSTDOC": recipe["rustdoc"],
        }
    )
    dependents = recipe["dependencies"]
    own_script = next(
        (dep for dep in dependents if dep["mode"] == "run-custom-build"), None
    )

    if unit["mode"] == "run-custom-build":
        profile = unit["profile"]
        env.update(
            {
                "OPT_LEVEL": profile["opt_level"],
                "DEBUG": str(profile["debuginfo"] != 0).lower(),
                "PROFILE": "debug",
                "NUM_JOBS": os.environ.get("NIX_BUILD_CORES", "1"),
                "CARGO_CFG_FEATURE": ",".join(unit["features"]),
                "CARGO_ENCODED_RUSTFLAGS": "\x1f".join(recipe["rustflags"]),
                **{
                    f"CARGO_FEATURE_{feature.upper().replace('-', '_')}": "1"
                    for feature in unit["features"]
                },
            }
        )
        (script,) = (dep for dep in dependents if dep["mode"] == "build")
        (executable,) = script["artifacts"]
        metadata = [
            f"{dep['flags']}/metadata"
            for dep in dependents
            if dep["mode"] == "run-custom-build" and dep["links"] is not None
        ]
        command = [
            recipe["envWrap"],
            recipe["targetEnv"],
            *metadata,
            "--",
            recipe["buildWrap"],
            str(directory),
            package["links"] or "",
            os.environ["flags"],
            os.environ["out"],
            executable["path"],
        ]
    else:
        plan = unit["plan"]
        env["CARGO_CRATE_NAME"] = next(
            arg.removeprefix("--crate-name=")
            for arg in plan["rustcArgs"]
            if arg.startswith("--crate-name=")
        )
        declared = ", ".join(
            json.dumps(feature) for feature in package["declaredFeatures"]
        )
        command = [
            recipe["rustc"],
            str(directory / unit["source"]),
            "--out-dir=/build/compiler-output",
            *plan["rustcArgs"],
            "--check-cfg=cfg(docsrs,test)",
            f"--check-cfg=cfg(feature, values({declared}))",
            "-C",
            f"metadata={recipe['identity']}",
            "-C",
            f"extra-filename=-{recipe['identity']}",
            *recipe["rustflags"],
        ]
        if package["source"] is not None:
            command.append("--cap-lints=allow")
        if unit["kind"] == ["bin"]:
            env["CARGO_BIN_NAME"] = unit["target"]
        if unit["kind"] == ["test"]:
            for dep in dependents:
                if dep["kind"] == ["bin"]:
                    (binary,) = dep["artifacts"]
                    env[f"CARGO_BIN_EXE_{dep['target']}"] = binary["path"]
        for dep in dependents:
            if dep["mode"] == "run-custom-build" or dep["kind"] == ["bin"]:
                continue
            artifact = next(
                artifact
                for artifact in dep["artifacts"]
                if artifact["kind"] in {"proc-macro", plan["dependencyArtifact"]}
            )
            command.extend(["--extern", f"{dep['alias']}={artifact['path']}"])
        for dep in recipe["linkClosure"]:
            if dep["mode"] == "run-custom-build":
                # -l directives belong to the owning target and are encoded in
                # its Rust library. -L directories must also reach final linkers.
                args = Path(dep["flags"], "args-transitive")
                if own_script is not None and dep["output"] == own_script["output"]:
                    continue
                tokens = args.read_text().splitlines()
                for flag, value in zip(tokens[::2], tokens[1::2], strict=True):
                    if flag == "-L":
                        command.extend([flag, value])
            else:
                command.extend(["-L", f"dependency={dep['output']}"])
        if own_script is not None:
            env["OUT_DIR"] = own_script["output"]
            flags = Path(own_script["flags"])
            args = flags / "args-transitive"
            command.extend([f"@{flags / 'args-immediate'}", f"@{args}"])
            command = [recipe["envWrap"], str(flags / "env"), "--", *command]
        command = [
            recipe["compileWrap"],
            "/build/compiler-output",
            os.environ["out"],
            *command,
        ]
    subprocess.run(command, cwd=directory, env=env, check=True)


if __name__ == "__main__":
    main()
