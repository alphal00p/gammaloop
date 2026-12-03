# Run workspace clippy via Nix (same as CI)
clippy-nix:
    nix build .#checks.$(nix eval --impure --raw --expr 'builtins.currentSystem').gammaloop-clippy

# Check formatting via Nix (same as CI)
fmt-check-nix:
    nix build .#checks.$(nix eval --impure --raw --expr 'builtins.currentSystem').gammaloop-fmt

# Build documentation via Nix (same as CI)
doc-nix:
    nix build .#checks.$(nix eval --impure --raw --expr 'builtins.currentSystem').gammaloop-doc

# Run doctests via Nix (same as CI)
doctest-nix:
    nix run .#nix-ci-check-gammaloop-doctest

# Run workspace nextest via Nix (same as CI)
test-nix-all:
    nix run .#nix-ci-check-gammaloop-nextest

# Run one or more comma-separated workspace crates through Nix, with optional Nextest filters and flags.
[positional-arguments]
test-nix PACKAGES *args:
    #!/usr/bin/env bash
    set -euo pipefail
    [[ -n $1 && $1 != *, && $1 != ,* && $1 != *,,* ]] || { echo "error: empty crate name in '$1'" >&2; exit 2; }
    IFS=, read -r -a crates <<< "$1"
    package_args=()
    for crate in "${crates[@]}"; do
        package_args+=(-p "$crate")
    done
    exec bash scripts/develop.sh --backend nix test "${package_args[@]}" "${@:2}"

# Check crate selection, filter handling and reuse against real Nix test archives.
test-nix-runner:
    python3 .github/scripts/test_nix_crate_runner.py

# Generate coverage report via Nix
coverage-nix:
    nix build .#packages.$(nix eval --impure --raw --expr 'builtins.currentSystem').gammaloop-llvm-coverage

# Run all CI checks locally (same as CI)
ci-checks: clippy-nix fmt-check-nix ci-graph-check doctest-nix test-nix-all
    nix run .#nix-ci-check-alphal00p-docs

# Check static inputs and upload compiled producers; leave runtime tests to NixCI.
# See https://nix-ci.com/documentation/nix-ci-cache
ci-checks-and-upload:
    #!/usr/bin/env bash
    set -euo pipefail
    netrc="${NIXCI_NETRC:-$HOME/.netrc}"
    test -r "$netrc" || { echo 'Set up ~/.netrc or NIXCI_NETRC before uploading.' >&2; exit 1; }

    # Non-colocated JJ workspaces can select an exact Git-backed source so
    # documentation retains its revision and ignored build trees stay excluded.
    flake_ref="${GAMMALOOP_CI_FLAKE_REF:-.}"
    tmp=$(mktemp -d)
    trap 'rm -rf "$tmp"' EXIT
    nix flake metadata --json "$flake_ref" > "$tmp/flake-metadata.json"

    # Scheduled builds include static checks, runtime launchers and their producers.
    # Building a runtime launcher does not run it; NixCI executes it after upload.
    # Evaluate builtins.getFlake once rather than passing 100+ separate CLI
    # installables, which would re-evaluate the entire flake per target under --impure.
    started=$SECONDS
    # Keep all selected closures rooted until the upload finishes, including
    # across the gap between realization and nix copy on a shared daemon.
    GAMMALOOP_FLAKE_METADATA="$tmp/flake-metadata.json" nix build --impure \
        --out-link "$tmp/result" \
        --print-out-paths \
        --expr '
            let
              flake = builtins.getFlake (builtins.fromJSON (builtins.readFile (builtins.getEnv "GAMMALOOP_FLAKE_METADATA"))).url;
              targets = flake.lib.${builtins.currentSystem}.cachePublication.local;
              step = value: parts:
                if parts == []
                then value
                else step (builtins.getAttr (builtins.head parts) value) (builtins.tail parts);
              select = name: step flake (builtins.filter builtins.isString (builtins.split "\\." name));
            in
              map select targets
        ' > "$tmp/outputs"
    printf 'CI static checks and artifact preparation completed (%ss).\n' "$((SECONDS - started))"

    # Keep a throwaway XDG_CACHE_HOME so locally remembered unsigned narinfo cannot
    # prevent later substitution of the signed paths from the cache.
    # Also override NIX_CACHE_HOME, which takes precedence if inherited.
    export XDG_CACHE_HOME="$tmp/cache" NIX_CACHE_HOME="$tmp/cache/nix"

    # Run as the calling user with their netrc; a daemon post-build-hook would
    # require Nix trusted-user privileges to select the script and credentials.
    # Upload failures are visible failures of this explicitly requested phase;
    # prepared outputs remain cached and do not need to be rebuilt.
    started=$SECONDS
    nix copy --netrc-file "$netrc" \
        --to 'https://cache.nix-ci.com?compression=xz&parallel-compression=true' \
        --stdin < "$tmp/outputs"
    printf 'CI upload completed (%ss).\n' "$((SECONDS - started))"

# Check the workspace graph and generated NixCI scheduling configuration.
ci-graph-check:
    nix build .#checks.$(nix eval --impure --raw --expr 'builtins.currentSystem').gammaloop-guppy-workspace-graph

# Regenerate committed CI definitions after changing workspace manifests or groups.
ci-update:
    #!/usr/bin/env bash
    set -euo pipefail
    ci_ref="${GAMMALOOP_CI_FLAKE_REF:-.}"
    enable=$(nix eval --impure --json --expr 'let value = (import ./nix-ci.nix).enable; in assert builtins.isBool value; value')
    build_args=(--no-link --print-out-paths)
    graph=$(nix build "${build_args[@]}" "$ci_ref#ci-workspace-graph-json")
    install -m 0644 "$graph" nix/ci-workspace-graph.json
    if [[ $(nix eval --impure --raw --expr builtins.currentSystem) == x86_64-linux ]]; then
        dyndrv_graph=$(nix build "${build_args[@]}" "$ci_ref#dyndrv-ci-graph-json")
        install -m 0644 "$dyndrv_graph" nix/dyndrv-ci-graph.json
    fi
    # Local regeneration sees the updated Guppy graph. An explicit revision
    # already contains the Guppy graph used for its scheduling configuration.
    configuration=$(nix build "${build_args[@]}" "$ci_ref#nix-ci-config")
    updated=$(mktemp)
    trap 'rm -f "$updated"' EXIT
    sed -E "s/^  enable = (true|false);$/  enable = $enable;/" "$configuration" > "$updated"
    install -m 0644 "$updated" nix-ci.nix

# Pin a compatible application revision for per-crate compiler-state reuse.
# The current CI implementation builds the seed once; source edits reuse it.
ci-cache-base REVISION:
    #!/usr/bin/env bash
    set -euo pipefail
    revision={{quote(REVISION)}}
    [[ "$revision" =~ ^[0-9a-f]{40}$ ]] || { echo 'Use a full commit hash' >&2; exit 1; }
    sed -E "s@github:alphal00p/gammaloop/[0-9a-f]{40}@github:alphal00p/gammaloop/$revision@" flake.nix > flake.nix.tmp
    mv flake.nix.tmp flake.nix
    nix flake update ci-cache-base

# Collect paired NixCI and GitHub Actions measurements.
ci-report MANIFEST OUTPUT_DIR:
    nix run .#ci-report -- {{quote(MANIFEST)}} {{quote(OUTPUT_DIR)}}

# Prepare the native CI dependency artifacts in the Nix store.
build-deps-nix:
    nix build .#packages.$(nix eval --impure --raw --expr 'builtins.currentSystem').cargoArtifacts

# Read-only artifact inspection; the launcher may bootstrap pinned inspection tools.
ci-upload-preview scope="both":
    bash scripts/develop.sh --backend nix upload-preview {{quote(scope)}}
