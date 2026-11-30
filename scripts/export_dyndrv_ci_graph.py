"""Normalize Cargo unit graphs and cargo-dyndrv compiler plans for Nix evaluation."""

import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path


def json_command(*argv, env=None, cwd=None):
    return json.loads(subprocess.check_output(argv, env=env, cwd=cwd))


def package_record(package, workspace):
    directory = Path(package["manifest_path"]).parent
    version, _, prerelease = package["version"].partition("-")
    major, minor, patch = version.split("+", 1)[0].split(".")
    environment = {
        "CARGO_PKG_NAME": package["name"],
        "CARGO_PKG_VERSION": package["version"],
        "CARGO_PKG_VERSION_MAJOR": major,
        "CARGO_PKG_VERSION_MINOR": minor,
        "CARGO_PKG_VERSION_PATCH": patch,
        "CARGO_PKG_VERSION_PRE": prerelease.split("+", 1)[0],
        "CARGO_PKG_AUTHORS": ":".join(package["authors"]),
        **{
            f"CARGO_PKG_{field.upper()}": package[field] or ""
            for field in (
                "description",
                "homepage",
                "repository",
                "license",
                "license_file",
                "readme",
                "rust_version",
            )
        },
    }
    return {
        "name": package["name"],
        "version": package["version"],
        "source": package["source"],
        "directory": (
            directory.relative_to(workspace).as_posix()
            if package["source"] is None
            else None
        ),
        "links": package["links"],
        "declaredFeatures": sorted(package["features"]),
        "environment": environment,
    }


def harness_for(target, manifest):
    kind = target["kind"][0]
    if kind in {"lib", "proc-macro", "cdylib", "rlib"}:
        return manifest.get("lib", {}).get("harness", True)
    selectors = manifest.get(kind, [])
    return next(
        (
            selector.get("harness", True)
            for selector in selectors
            if selector.get("name") == target["name"]
        ),
        True,
    )


def collect_context(
    name,
    graph,
    plans,
    workspace,
    packages,
    package_records,
    nodes,
    root_package,
    environment,
):
    units = graph["units"]
    keys = {}

    def collect(index):
        if index in keys:
            return keys[index]
        unit = units[index]
        package = packages[unit["pkg_id"]]
        record = package_record(package, workspace)
        package_key = unit["pkg_id"]
        if record["source"] is None:
            package_key = f"{record['directory']}#{record['name']}@{record['version']}"
        package_records[package_key] = record
        source = Path(unit["target"]["src_path"]).relative_to(
            Path(package["manifest_path"]).parent
        )
        plan = plans[index]
        mode = unit["mode"]
        if plan["plan"] is None and mode != "run-custom-build":
            raise ValueError(f"{name}: {package_key} {mode}: {plan['unsupported']}")
        node = {
            "package": package_key,
            "source": source.as_posix(),
            "target": unit["target"]["name"],
            "kind": unit["target"]["kind"],
            "features": unit["features"],
            "mode": mode,
            "profile": unit["profile"],
            "platform": unit["platform"],
            "plan": plan["plan"],
            "dependencies": [
                [dep["extern_crate_name"], collect(dep["index"])]
                for dep in unit["dependencies"]
            ],
        }
        if environment:
            node["environment"] = environment
        key = hashlib.sha256(
            json.dumps(node, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        nodes[key] = node
        keys[index] = key
        return key

    return [
        collect(index)
        for index in graph["roots"]
        # Cargo includes these placeholders even with test --no-run.
        if units[index]["mode"] != "doctest"
        and (
            root_package is None
            or packages[units[index]["pkg_id"]]["name"] == root_package
        )
    ]


def export_graph(cargo, dyndrv, host, profile, contexts):
    metadata = json_command(cargo, "metadata", "--format-version", "1", "--offline")
    workspace = Path(metadata["workspace_root"])
    packages = {package["id"]: package for package in metadata["packages"]}
    package_records = {}
    nodes = {}
    roots = {}

    for name, spec in contexts.items():
        # Cargo may update the lock for a synthetic test feature anchor. Each
        # anchored context starts with the original manifests and lockfile.
        with tempfile.TemporaryDirectory() as temporary:
            context_root = workspace
            context_packages = packages
            context_env = os.environ.copy()
            manifest_args = []
            if "manifest" in spec:
                manifest_args = ["--manifest-path", spec["manifest"]]
                cargo_home = Path(temporary) / "cargo-home"
                cargo_home.mkdir()
                shutil.copyfile(spec["vendorConfig"], cargo_home / "config.toml")
                context_env["CARGO_HOME"] = str(cargo_home)
            if "prepare" in spec:
                context_root = Path(temporary) / "source"
                shutil.copytree(
                    workspace,
                    context_root,
                    ignore=shutil.ignore_patterns(".cargo-home"),
                )
                subprocess.run([spec["prepare"]], cwd=context_root, check=True)
            if manifest_args or "prepare" in spec:
                context_metadata = json_command(
                    cargo,
                    "metadata",
                    "--format-version",
                    "1",
                    "--offline",
                    *manifest_args,
                    cwd=context_root,
                    env=context_env,
                )
                context_packages = {
                    package["id"]: package for package in context_metadata["packages"]
                }

            arguments = spec["args"]
            if isinstance(arguments, str):
                arguments = shlex.split(arguments)
            resolution = (
                ["--offline"] if "prepare" in spec else ["--offline", "--locked"]
            )
            graph = json_command(
                cargo,
                spec["command"],
                *[flag for flag in resolution if flag not in arguments],
                "--profile",
                profile,
                "-Z",
                "unstable-options",
                "--unit-graph",
                *manifest_args,
                *arguments,
                env=context_env | {"RUSTC_BOOTSTRAP": "1", "CARGO_INCREMENTAL": "0"},
                cwd=context_root,
            )
            harnesses = {}
            for index, unit in enumerate(graph["units"]):
                if unit["mode"] == "test":
                    manifest = Path(context_packages[unit["pkg_id"]]["manifest_path"])
                    harnesses[index] = harness_for(
                        unit["target"], tomllib.loads(manifest.read_text())
                    )

            raw = Path(temporary) / "graph.json"
            settings = Path(temporary) / "harnesses.json"
            raw.write_text(json.dumps(graph))
            settings.write_text(json.dumps(harnesses))
            plans = json_command(
                dyndrv,
                "plan",
                "--unit-graph",
                raw,
                "--host",
                host,
                "--test-harnesses",
                settings,
            )["units"]

            roots[name] = collect_context(
                name,
                graph,
                plans,
                context_root,
                context_packages,
                package_records,
                nodes,
                spec.get("rootPackage"),
                spec.get("environment", {}),
            )

    return {
        "version": 1,
        "host": host,
        "packages": package_records,
        "units": nodes,
        "roots": roots,
    }


if __name__ == "__main__":
    cargo, dyndrv, host, profile, contexts, output = sys.argv[1:]
    result = export_graph(
        cargo, dyndrv, host, profile, json.loads(Path(contexts).read_text())
    )
    # One line per unit keeps diffs useful without deeply indenting compiler argv.
    with Path(output).open("w") as stream:
        stream.write("{\n")
        for index, (field, value) in enumerate(sorted(result.items())):
            if index:
                stream.write(",\n")
            stream.write(f"  {json.dumps(field)}: ")
            if field not in {"packages", "units"}:
                stream.write(json.dumps(value, sort_keys=True))
                continue
            stream.write("{\n")
            stream.write(
                ",\n".join(
                    f"    {json.dumps(key)}: {json.dumps(item, sort_keys=True)}"
                    for key, item in sorted(value.items())
                )
            )
            stream.write("\n  }")
        stream.write("\n}\n")
