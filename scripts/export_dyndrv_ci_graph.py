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
    base = package["version"].split("+", 1)[0]
    version, _, prerelease = base.partition("-")
    major, minor, patch = version.split(".")
    environment = {
        "CARGO_PKG_NAME": package["name"],
        "CARGO_PKG_VERSION": package["version"],
        "CARGO_PKG_VERSION_MAJOR": major,
        "CARGO_PKG_VERSION_MINOR": minor,
        "CARGO_PKG_VERSION_PATCH": patch,
        "CARGO_PKG_VERSION_PRE": prerelease,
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


def checked_test_roots(graph):
    # The unit-graph format describes both ordinary and test-harness checks
    # as "check". A panic=abort probe distinguishes them: Cargo forces unwind
    # for harnesses and host proc macros, but not ordinary target checks.
    macros = {}
    tests = set()
    for index in graph["roots"]:
        unit = graph["units"][index]
        kind = unit["target"]["kind"]
        if kind == ["proc-macro"]:
            macros.setdefault(unit["pkg_id"], []).append(index)
        elif unit["profile"]["panic"] == "unwind":
            tests.add(index)
    for indices in macros.values():
        if len(indices) == 2:
            _, test = sorted(
                indices, key=lambda i: (len(graph["units"][i]["dependencies"]), i)
            )
            tests.add(test)
    return tests


def check_root_groups(graph):
    groups = {}
    for index in graph["roots"]:
        unit = graph["units"][index]
        target = unit["target"]
        key = (
            unit["pkg_id"],
            target["name"],
            tuple(target["kind"]),
            unit["platform"],
            tuple(unit["features"]),
        )
        groups.setdefault(key, []).append(index)
    return groups


def manifest_lints(manifest, workspace_manifest):
    lints = manifest.get("lints", {})
    if lints.get("workspace"):
        lints = workspace_manifest["workspace"].get("lints", {})
    flags = []
    for tool in ("rust", "clippy", "rustdoc"):
        for lint, config in lints.get(tool, {}).items():
            level = config if isinstance(config, str) else config["level"]
            priority = 0 if isinstance(config, str) else config.get("priority", 0)
            qualified = lint if tool == "rust" else f"{tool}::{lint}"
            flags.append((priority, f"--{level}={qualified}"))
            if lint == "unexpected_cfgs" and isinstance(config, dict):
                flags.extend(
                    (priority, f"--check-cfg={cfg}")
                    for cfg in config.get("check-cfg", [])
                )
    return [flag for _, flag in sorted(flags)]


def rustdoc_plan(unit, version):
    target = unit["target"]
    return {
        "dependencyArtifact": "rlib" if unit["mode"] == "doctest" else "metadata",
        "artifacts": [],
        "rustcArgs": [
            f"--crate-name={target['name'].replace('-', '_')}",
            f"--edition={target['edition']}",
            *(f"--crate-type={kind}" for kind in target["crate_types"]),
            *(["--crate-version", version] if unit["mode"] == "doc" else []),
            *(["--document-private-items"] if target["kind"] == ["bin"] else []),
            *(
                arg
                for feature in unit["features"]
                for arg in ("--cfg", f'feature="{feature}"')
            ),
        ],
    }


def collect_context(
    name,
    graph,
    plans,
    workspace,
    packages,
    package_records,
    nodes,
    spec,
):
    units = graph["units"]
    keys = {}
    primary_packages = {units[index]["pkg_id"] for index in graph["roots"]}
    action = spec.get("action")
    workspace_manifest = tomllib.loads((workspace / "Cargo.toml").read_text())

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
        planned = plans[index]
        plan = planned["plan"]
        mode = unit["mode"]
        if mode in {"doc", "doctest"}:
            plan = rustdoc_plan(unit, package["version"])
        if plan is None and mode != "run-custom-build":
            raise ValueError(f"{name}: {package_key} {mode}: {planned['unsupported']}")
        if mode == "check":
            # Ask the planner for the arguments of the corresponding ordinary
            # or test compilation, then retain only its metadata output.
            plan["rustcArgs"] = [
                arg for arg in plan["rustcArgs"] if not arg.startswith("--emit=")
            ] + ["--emit=metadata"]
            plan["dependencyArtifact"] = "metadata"
            crate_name = unit["target"]["name"].replace("-", "_")
            plan["artifacts"] = [
                {"fileName": f"lib{crate_name}.rmeta", "kind": "metadata"}
            ]
        node = {
            "package": package_key,
            "source": source.as_posix(),
            "target": unit["target"]["name"],
            "kind": unit["target"]["kind"],
            "features": unit["features"],
            "mode": mode,
            "profile": unit["profile"],
            "platform": unit["platform"],
            "plan": plan,
            "dependencies": [
                [dep["extern_crate_name"], collect(dep["index"])]
                for dep in unit["dependencies"]
                # Cargo orders a package's binary docs after its library
                # docs. The check unit supplies the compiler metadata.
                if units[dep["index"]]["mode"] != "doc"
            ],
        }
        if (
            action == "clippy"
            and mode != "run-custom-build"
            and unit["pkg_id"] in primary_packages
        ):
            manifest = tomllib.loads(Path(package["manifest_path"]).read_text())
            node["action"] = action
            node["lints"] = manifest_lints(manifest, workspace_manifest)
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
        if (units[index]["mode"] != "doctest" or action == "doctest")
        and (
            packages[units[index]["pkg_id"]]["name"] == spec.get("rootPackage")
            if "rootPackage" in spec
            else packages[units[index]["pkg_id"]]["source"] is None
        )
    ]


def export_graph(cargo, dyndrv, host, profile, contexts):
    metadata = json_command(
        cargo, "metadata", "--format-version", "1", "--offline", "--all-features"
    )
    workspace = Path(metadata["workspace_root"])
    packages = {package["id"]: package for package in metadata["packages"]}
    package_records = {}
    nodes = {}
    roots = {}

    workspace_members = set(metadata["workspace_members"])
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
                # Prepared workspace contexts can enable optional dependencies
                # through their synthetic test feature anchor.
                features = ["--all-features"] if "prepare" in spec else []
                context_metadata = json_command(
                    cargo,
                    "metadata",
                    "--format-version",
                    "1",
                    "--offline",
                    *features,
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
            test_checks = set()
            if spec.get("action") == "clippy" and "--all-targets" in arguments:
                graph_args = [
                    cargo,
                    "check",
                    *[flag for flag in resolution if flag not in arguments],
                    "--profile",
                    profile,
                    "-Z",
                    "unstable-options",
                    "--unit-graph",
                    *arguments,
                ]
                probe = json_command(
                    *graph_args,
                    env=context_env
                    | {
                        "RUSTC_BOOTSTRAP": "1",
                        "CARGO_INCREMENTAL": "0",
                        f"CARGO_PROFILE_{profile.upper().replace('-', '_')}_PANIC": "abort",
                    },
                    cwd=context_root,
                )
                # Use the original check graph so ordinary and test-harness
                # checks share the same workspace dependency metadata.
                original_groups = check_root_groups(graph)
                probe_groups = check_root_groups(probe)
                if original_groups.keys() != probe_groups.keys():
                    raise ValueError("panic probe changed the Clippy targets")
                probe_tests = checked_test_roots(probe)
                for key, indices in original_groups.items():
                    probed = probe_groups[key]
                    if len(indices) != len(probed):
                        raise ValueError("panic probe changed the Clippy root count")
                    # With a common panic strategy, Cargo sorts a target's
                    # ordinary check before its test-harness check.
                    test_count = sum(index in probe_tests for index in probed)
                    test_checks.update(indices[len(indices) - test_count :])
                if any(
                    dep["index"] in test_checks
                    for unit in graph["units"]
                    for dep in unit["dependencies"]
                ):
                    raise ValueError(
                        "Clippy harness check selected as dependency metadata"
                    )

            if name == "workspace-clippy":
                # Cargo schedules these as dependencies rather than roots, but
                # Clippy's workspace wrapper also lints their compilation.
                graph["roots"].extend(
                    index
                    for index, unit in enumerate(graph["units"])
                    if unit["mode"] == "build"
                    and unit["target"]["kind"] == ["custom-build"]
                    and unit["pkg_id"] in workspace_members
                )

            harnesses = {}
            planner_units = []
            for index, unit in enumerate(graph["units"]):
                mode = unit["mode"]
                if mode == "check":
                    mode = "test" if index in test_checks else "build"
                if mode == "test":
                    manifest = Path(context_packages[unit["pkg_id"]]["manifest_path"])
                    harnesses[index] = harness_for(
                        unit["target"], tomllib.loads(manifest.read_text())
                    )
                planner_units.append(unit | {"mode": mode})

            raw = Path(temporary) / "graph.json"
            settings = Path(temporary) / "harnesses.json"
            raw.write_text(json.dumps(graph | {"units": planner_units}))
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
                spec,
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
