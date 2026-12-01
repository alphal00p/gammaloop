"""Bind a static cargo-dyndrv compiler plan inside an ordinary Nix builder."""

import json
import os
import subprocess
from pathlib import Path


def main():
    recipe = json.loads(Path(os.environ["unitRecipePath"]).read_text())
    package = recipe["package"]
    unit = recipe["unit"]
    build_top = Path(os.environ.get("NIX_BUILD_TOP", "/build"))
    mode = unit["mode"]
    rustdoc = mode in {"doc", "doctest"}
    source = Path(
        os.environ["GAMMALOOP_WORKSPACE_ROOT"]
        if mode == "doctest"
        else recipe["source"]
    )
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

    if mode == "run-custom-build":
        profile = unit["profile"]
        env.update(
            {
                "OPT_LEVEL": profile["opt_level"],
                "DEBUG": str(
                    profile["debuginfo"] not in (0, False, None, "none")
                ).lower(),
                # The exported custom profile (ci-optim) inherits dev.
                "PROFILE": "release"
                if profile["name"] in ("release", "bench")
                else "debug",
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
        compiler_output = build_top / "compiler-output"
        if mode == "build":
            # rustc leaves env! string literals as given. Use a sandbox path
            # that preserves the workspace layout for compile-time readers.
            compiler_source = build_top / "compiler-source"
            compiler_source.symlink_to(source, target_is_directory=True)
            manifest_directory = compiler_source / (package["directory"] or "")
            env["CARGO_MANIFEST_DIR"] = str(manifest_directory)
            env["CARGO_MANIFEST_PATH"] = str(manifest_directory / "Cargo.toml")
        env["CARGO_CRATE_NAME"] = next(
            arg.removeprefix("--crate-name=")
            for arg in plan["rustcArgs"]
            if arg.startswith("--crate-name=")
        )
        declared = ", ".join(
            json.dumps(feature) for feature in package["declaredFeatures"]
        )
        command = [
            recipe["rustdoc"] if rustdoc else recipe["rustc"],
            str(directory / unit["source"]),
            *plan["rustcArgs"],
            "--check-cfg=cfg(docsrs,test)",
            f"--check-cfg=cfg(feature, values({declared}))",
            *recipe["rustflags"],
        ]
        if rustdoc:
            if unit["kind"] == ["proc-macro"]:
                command.extend(["--extern", "proc_macro"])
            if mode == "doctest":
                command.extend(["--test", "--test-run-directory", str(directory)])
            else:
                output = Path(os.environ["out"])
                html = output / "doc"
                command.extend(["--out-dir", str(html)])
                if "rustdocHtml" in recipe:
                    html_settings = recipe["rustdocHtml"]
                    env["RUSTC_BOOTSTRAP"] = "1"
                    command.extend(
                        [
                            "-Z",
                            "unstable-options",
                            "--merge=none",
                            "--parts-out-dir",
                            str(output / "parts"),
                            "--extend-css",
                            html_settings["css"],
                            "--html-before-content",
                            html_settings["header"],
                            "-D",
                            "rustdoc::broken_intra_doc_links",
                            "-D",
                            "rustdoc::invalid_html_tags",
                            "-D",
                            "rustdoc::bare_urls",
                        ]
                    )
                    # Cargo generates one HTML root per product. Tell each
                    # independent Rustdoc invocation which local roots exist.
                    for crate in html_settings["crates"]:
                        if crate != env["CARGO_CRATE_NAME"]:
                            crate_dir = html / crate
                            crate_dir.mkdir(parents=True, exist_ok=True)
                            (crate_dir / "index.html").touch()
        else:
            command.extend(
                [
                    f"--out-dir={compiler_output}",
                    "-C",
                    f"metadata={recipe['identity']}",
                    "-C",
                    f"extra-filename=-{recipe['identity']}",
                ]
            )
        if unit.get("action") == "clippy":
            command[0] = recipe["clippy"]
            command.extend([*unit["lints"], "--deny=warnings"])
            config_dir = recipe["clippyConfigDir"]
            if config_dir is not None and not any(
                (directory / name).is_file() for name in ("clippy.toml", ".clippy.toml")
            ):
                env["CLIPPY_CONF_DIR"] = config_dir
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
        if not rustdoc:
            command = [
                recipe["compileWrap"],
                str(compiler_output),
                os.environ["out"],
                *command,
            ]
    subprocess.run(command, cwd=directory, env=env, check=True)
    if mode == "doc" and "rustdocHtml" in recipe:
        for crate in recipe["rustdocHtml"]["crates"]:
            if crate != env["CARGO_CRATE_NAME"]:
                placeholder = Path(os.environ["out"]) / "doc" / crate
                (placeholder / "index.html").unlink()
                placeholder.rmdir()


if __name__ == "__main__":
    main()
