# Gammaloop build and development commands

profile := env_var_or_default("GAMMALOOP_BUILD_PROFILE", trim(read(justfile_directory() + "/.config/build-profile")))
export GAMMALOOP_BUILD_PROFILE := profile
backend := "auto"

mod linnet 'crates/linnet/Justfile'
mod tydenso 'tydenso/Justfile'

# Imported recipes keep the same top-level commands and repository working directory.
import 'just/ci.just'
import 'just/tests.just'
import 'just/drawing.just'

alias sync-draw-assets := sync-drawing-assets

drawing_asset_sync := "none"

_sync-drawing-assets:
    #!/usr/bin/env bash
    set -euo pipefail
    case "{{ drawing_asset_sync }}" in
      nix)
        just sync-drawing-assets
        ;;
      cargo)
        just sync-drawing-assets-cargo
        ;;
      none|off|false)
        ;;
      *)
        echo "unknown drawing_asset_sync={{ drawing_asset_sync }}; expected nix, cargo, or none" >&2
        exit 2
        ;;
    esac

# Build gammaloop CLI with UFO support and the shared profile.
build-cli: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} build -p gammaloop-api --bin gammaloop --features ufo-import

# Build gammaloop CLI without Python (no pyo3)
build-cli-no-pyo3: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} build -p gammaloop-api --bin gammaloop --no-default-features --features cli

# Build gammaloop CLI with UFO support, stable ABI and the shared profile.
build-cli-abi: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} build -p gammaloop-api --bin gammaloop --features ufo-import,abi3

# Build gammaloop Python CLI in release mode
build-cli-release: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} build -p gammaloop-api --bin gammaloop --features ufo-import --release

# Build the gammaloop CLI for production evaluation: the `release-fma` profile
# with hardware fused multiply-add on x86-64, so that double-double arithmetic
# does not call `fma` from libm. The binary requires an FMA-capable CPU.
build-cli-release-fma: _sync-drawing-assets
    GAMMALOOP_EXTRA_RUSTFLAGS={{ quote(if arch() == "x86_64" { "-C target-feature=+fma" } else { "" }) }} bash scripts/develop.sh --backend {{ quote(backend) }} build -p gammaloop-api --bin gammaloop --features ufo-import --profile release-fma

# Build gammaloop Python CLI in release mode with stable ABI
build-cli-release-abi: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} build -p gammaloop-api --bin gammaloop --features ufo-import,abi3 --release

# Build and install the GammaLoop Python API with the shared profile.
build-api: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} python gammaloop --install

# Build and install the GammaLoop Python API with stable ABI and the shared profile.
build-api-abi: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} python gammaloop --install --abi3

# Build a GammaLoop Python wheel with the shared profile.
build-api-wheel: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} python gammaloop

# Build a GammaLoop Python wheel with stable ABI and the shared profile.
build-api-abi-wheel: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} python gammaloop --abi3

# Build gammaloop Python API with UFO support and release profile
build-api-release: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} python gammaloop --profile release --install

# Build gammaloop Python API with UFO support and stable ABI (release profile)
build-api-abi-release: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} python gammaloop --profile release --install --abi3

# Build gammaloop Python API wheel with UFO support and release profile
build-api-release-wheel: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} python gammaloop --profile release

# Build gammaloop Python API wheel with UFO support and stable ABI (release profile)
build-api-abi-release-wheel: _sync-drawing-assets
    bash scripts/develop.sh --backend {{ quote(backend) }} python gammaloop --profile release --abi3

# Build all workspace packages
build-all:
    bash scripts/develop.sh --backend {{ quote(backend) }} build --workspace

# Clean build artifacts
clean:
    bash scripts/develop.sh --backend {{ quote(backend) }} clean

# Guard mutually exclusive Symbolica backends in Hakari's native-only graph.
check-symbolica-feature-isolation:
    #!/usr/bin/env bash
    set -euo pipefail
    root="{{ justfile_directory() }}"
    hack="$root/crates/gammaloop-workspace-hack/Cargo.toml"
    if grep -Eq '"(wasm|integer-malachite|float-astro)"' "$hack"; then
      echo "the native GammaLoop workspace hack contains a Wasm Symbolica backend" >&2
      exit 1
    fi
    for feature in integer-gmp float-mpfr native_code_generation; do
      if ! grep -q "\"$feature\"" "$hack"; then
        echo "the native GammaLoop workspace hack is missing Symbolica feature $feature" >&2
        exit 1
      fi
    done
    if [[ "${GAMMALOOP_SKIP_SYMBOLICA_PIN_GUARD:-}" != "1" ]]; then
      symbolica_source="$(sed -n '/^name = "symbolica"$/,/^\[\[package\]\]/s/^source = "\(.*\)"$/\1/p' "$root/Cargo.lock")"
      if ! [[ "$symbolica_source" =~ ^git\+https://github\.com/symbolica-dev/symbolica\?branch=community#[0-9a-f]{40}$ ]]; then
        echo "the root lock must select one Symbolica revision from the official community branch" >&2
        exit 1
      fi
      for lock in "$root/Cargo.lock" "$root/tydenso/Cargo.lock" "$root/examples/notebooks/symbolica-host/Cargo.lock"; do
        for package in symbolica numerica graphica; do
          source="$symbolica_source"
          version="3.0.1"
          expected="$(printf 'version = "%s"\nsource = "%s"\n' "$version" "$source")"
          resolved="$(sed -n "/^name = \"$package\"$/,/^\[\[package\]\]/p" "$lock" | grep -E '^(version|source) = ')"
          if [ "$resolved" != "$expected" ]; then
            echo "$lock must resolve exactly one $package at $version from $source; found ${resolved:-none}" >&2
            exit 1
          fi
        done
      done
    fi

    for manifest in tydenso/Cargo.toml examples/notebooks/symbolica-host/Cargo.toml; do
      cargo metadata --locked --format-version 1 --manifest-path "$root/$manifest" > /dev/null
    done
    python3 - "$root" <<'PYTHON'
    import pathlib
    import sys
    import tomllib

    root = pathlib.Path(sys.argv[1])
    def packages(path):
        with path.open("rb") as lock:
            return {(p["name"], p["version"], p.get("source")) for p in tomllib.load(lock)["package"]}

    # The standalone host itself is not a dependency vendored from the root lock.
    host = packages(root / "examples/notebooks/symbolica-host/Cargo.lock")
    host.remove(("alphal00p-notebook-host", "0.1.0", None))
    missing = host - packages(root / "Cargo.lock")
    if missing:
        sys.exit("examples/notebooks/symbolica-host/Cargo.lock contains packages absent from Cargo.lock: " + repr(sorted(missing)))
    PYTHON

# Keep Pyodide's portable arithmetic isolated from native code generation and Hakari.
check-spynso-wasm:
    #!/usr/bin/env bash
    set -euo pipefail
    dependencies=$(cargo tree --locked -p spynso3 --no-default-features --features wasm \
      --target wasm32-unknown-emscripten -e normal,build --prefix none -f '{p} {f}')
    if grep -E '^(gammaloop-workspace-hack |symbolica .*\b(integer-gmp|float-mpfr|native_code_generation)\b)' <<< "$dependencies"; then
      echo "Spynso's Pyodide dependencies enable native-only features" >&2
      exit 1
    fi
    PYO3_CROSS=1 PYO3_CROSS_PYTHON_VERSION=3.14 \
      cargo check --locked -p spynso3 --no-default-features --features wasm \
      --target wasm32-unknown-emscripten

# Check code without building
check:
    GAMMALOOP_CHECK_SYMBOLICA_FEATURE_ISOLATION=1 bash scripts/develop.sh --backend {{ quote(backend) }} check --workspace --all-targets

doc:
    bash scripts/develop.sh --backend {{ quote(backend) }} doc --workspace --no-deps

# Render the website illustrations and Linnest example into target/docs-svg-assets.
docs-svg-assets:
    scripts/render-docs-svg-assets.sh

# Compare rendered diagrams and marks with their reviewed snapshots.
docs-svg-assets-check:
    #!/usr/bin/env bash
    set -euo pipefail
    output=$(mktemp -d)
    trap 'rm -rf -- "$output"' EXIT
    bash scripts/render-docs-svg-assets.sh "$output" --check

# Compile the Kurvst and Linnest examples and manuals with the packaged plugins.
docs-typst-examples-check:
    bash scripts/check-docs-typst-examples.sh

# Build one product documentation site, or all registered sites.
docs-site PRODUCT="all" CHANNEL="latest" SNAPSHOT_TAG="" OUTPUT="target/alphal00p-docs":
    #!/usr/bin/env bash
    set -euo pipefail

    channel={{ quote(CHANNEL) }}
    snapshot_tag={{ quote(SNAPSHOT_TAG) }}
    args=(
        build
        --product {{ quote(PRODUCT) }}
        --channel "$channel"
        --output {{ quote(OUTPUT) }}
    )

    case "$channel" in
        latest)
            if [ -n "$snapshot_tag" ]; then
                echo "SNAPSHOT_TAG is only valid when CHANNEL=snapshot" >&2
                exit 2
            fi
            ;;
        snapshot)
            if [ -z "$snapshot_tag" ]; then
                echo "SNAPSHOT_TAG is required when CHANNEL=snapshot" >&2
                exit 2
            fi
            args+=(--snapshot-tag "$snapshot_tag")
            ;;
        *)
            echo "CHANNEL must be latest or snapshot" >&2
            exit 2
            ;;
    esac

    just docs-check
    cargo run --locked -p alphal00p-docs-builder -- "${args[@]}"

# Generate executable cells consumed by docs-site and docs-watch, or a chosen site output.
docs-notebooks WHEEL PRODUCT="linnet" OUTPUT="docs/generated/notebooks" DEPENDENCY_WHEEL="":
    #!/usr/bin/env bash
    set -euo pipefail
    args=()
    dependency_wheel={{ quote(DEPENDENCY_WHEEL) }}
    if [ -n "$dependency_wheel" ]; then
        args+=(--dependency-wheel "$dependency_wheel")
    fi
    nix run .#alphal00p-docs-notebooks -- --docs {{ quote(PRODUCT) }} \
        --wheel {{ quote(WHEEL) }} \
        --output {{ quote(OUTPUT + "/products/" + PRODUCT + "/latest/assets/notebooks") }} \
        "${args[@]}"

# Edit a community showcase with an installed combined Symbolica host.
notebook NAME="spenso_idenso_display" PYTHON="python":
    {{ quote(PYTHON) }} -m marimo edit {{ quote("examples/notebooks/" + NAME + ".py") }}

# Export the pinned pure Python UFO loader wheel from the Nix store.
notebook-ufo-wheel OUTPUT="target/notebook-ufo-wheel":
    #!/usr/bin/env bash
    set -euo pipefail
    wheel=$(nix build --no-link --print-out-paths .#notebook-ufo-wheel)
    mkdir -p {{ quote(OUTPUT) }}
    cp "$wheel/"*.whl {{ quote(OUTPUT) }}/

# Build the shared Symbolica/FeynKit/Spenso/Idenso wheel for browser showcases.
notebook-wheel OUTPUT="target/notebook-wheels":
    #!/usr/bin/env bash
    set -euo pipefail
    wheels=$(nix build --no-link --print-out-paths .#notebook-wasm-wheel)
    mkdir -p {{ quote(OUTPUT) }}
    cp "$wheels/"*.whl {{ quote(OUTPUT) }}/

# Validate the documentation registry and generated inputs.
docs-check:
    python3 examples/notebooks/symbolica-host/sync-stubs.py --check
    cargo run --locked -p alphal00p-docs-python-exporter --features feynkit -- feynkit-community docs/api/python/feynkit-community.pyi --check
    cargo run --locked -p alphal00p-docs-catalogs --features gammaloop-reference --bin alphal00p-docs-gammaloop-reference -- --check
    cargo run --locked -p alphal00p-docs-catalogs --features vakint-reference --bin alphal00p-docs-vakint-reference -- --check
    cargo run --locked -p alphal00p-docs-python-exporter --features gammaloop -- gammaloop-python docs/api/python/gammaloop-python.pyi --check
    cargo run --locked -p alphal00p-docs-python-exporter --features linnet -- linnet-graph docs/api/python/linnet-graph.pyi --check
    cargo run --locked -p alphal00p-docs-python-exporter --features spenso -- spynso3 docs/api/python/spynso3.pyi --check
    cargo run --locked -p alphal00p-docs-python-exporter --features vakint -- vakint-community docs/api/python/vakint-community.pyi --check
    cargo test --locked -p alphal00p-docs-python-exporter
    cargo test --locked -p alphal00p-docs-python-exporter --features gammaloop gammaloop_runtime_surface_and_signatures_match_the_docs_stub
    cargo test --locked -p alphal00p-docs-python-exporter --features linnet linnet_package_and_docs_share_the_typed_stub_info_surface
    cargo test --locked -p alphal00p-docs-examples
    cargo run --locked -p alphal00p-docs-builder -- check
    just docs-svg-assets-check
    just docs-typst-examples-check
    just docs-linnet-graph-check

# Render the front-page tour to target/showcase/ (needs Node, Playwright's Chromium, and ffmpeg).
showcase-video *ARGS:
    node scripts/render-showcase-video.mjs {{ ARGS }}

# Build Linnet's extension and compare its real import surface with the checked-in stub.
docs-linnet-graph-check:
    #!/usr/bin/env bash
    set -euo pipefail

    temp_base=${TMPDIR:-/tmp}
    test_root=$(mktemp -d "$temp_base/alphal00p-docs-linnet-graph.XXXXXX")
    cleanup() {
        case "$test_root" in
            "$temp_base"/alphal00p-docs-linnet-graph.*)
                rm -rf -- "$test_root"
                ;;
        esac
    }
    trap cleanup EXIT

    python_bin=${PYTHON_BIN_PATH:-python3}
    uv venv "$test_root/venv" --python "$python_bin"
    maturin build --locked --manifest-path examples/notebooks/symbolica-host/Cargo.toml --out "$test_root/wheels"
    uv pip install --python "$test_root/venv/bin/python" --no-deps "$test_root"/wheels/*.whl
    uv pip install --python "$test_root/venv/bin/python" symbolica-fonts
    "$test_root/venv/bin/python" -m unittest discover -s crates/linnet-py/tests -p 'test_*.py'

# Regenerate source-backed CLI/settings and topology/dependency snapshots.
docs-generated:
    cargo run --locked -p alphal00p-docs-catalogs --features gammaloop-reference --bin alphal00p-docs-gammaloop-reference
    cargo run --locked -p alphal00p-docs-catalogs --features vakint-reference --bin alphal00p-docs-vakint-reference

# Run the provisioned FORM-backed Vakint documentation examples without pySecDec.
docs-vakint-form-check:
    VAKINT_SKIP_PYSECDEC_TESTS=true RUST_BACKTRACE=full VAKINT_NO_CLEAN_TMP_DIR=T RUST_LOG=DEBUG cargo test --locked --package vakint --no-default-features --test tensor_reduction_tests
    VAKINT_SKIP_PYSECDEC_TESTS=true RUST_BACKTRACE=full VAKINT_NO_CLEAN_TMP_DIR=T RUST_LOG=DEBUG cargo test --locked --package vakint --no-default-features --test integral_evaluation_freeform_tests test_integrate_1l_decorated_indices_matad -- --exact
    VAKINT_SKIP_PYSECDEC_TESTS=true RUST_BACKTRACE=full VAKINT_NO_CLEAN_TMP_DIR=T RUST_LOG=DEBUG cargo test --locked --package vakint --no-default-features --test integral_evaluation_freeform_tests test_integrate_1l_decorated_indices_fmft -- --exact
    VAKINT_SKIP_PYSECDEC_TESTS=true RUST_BACKTRACE=full VAKINT_NO_CLEAN_TMP_DIR=T RUST_LOG=DEBUG cargo test --locked --package vakint --no-default-features --test integral_alphaloop_vs_matad_tests

# Run one numerical pySecDec smoke comparison. The caller must provision pySecDec.
docs-vakint-pysecdec-smoke-check:
    RUN_PYSECDEC_TESTS=true RUST_BACKTRACE=full VAKINT_NO_CLEAN_TMP_DIR=T RUST_LOG=DEBUG cargo test --locked --package vakint --no-default-features --test integral_evaluation_pysecdec_tests test_integrate_1l_simple -- --exact

# Run the complete opt-in pySecDec and analytic-backend comparison tier.
docs-vakint-pysecdec-full-check:
    RUN_PYSECDEC_TESTS=true RUST_BACKTRACE=full VAKINT_NO_CLEAN_TMP_DIR=T RUST_LOG=DEBUG cargo test --locked --package vakint --no-default-features --test integral_evaluation_pysecdec_tests
    RUN_PYSECDEC_TESTS=true RUST_BACKTRACE=full VAKINT_NO_CLEAN_TMP_DIR=T RUST_LOG=DEBUG cargo test --locked --package vakint --no-default-features --test integral_comparison_vs_pysecdec_tests

# Continuously build and serve one product with native browser reloads.
docs-watch PRODUCT PORT="8000" OUTPUT="target/alphal00p-docs-watch":
    #!/usr/bin/env bash
    set -euo pipefail

    exec cargo run --locked --profile docs-watch -p alphal00p-docs-builder \
        --features watch -- \
        watch \
        --product {{ quote(PRODUCT) }} \
        --port {{ quote(PORT) }} \
        --output {{ quote(OUTPUT) }}

# Backward-compatible name for the native live watcher.
docs-serve PRODUCT PORT="8000" OUTPUT="target/alphal00p-docs-serve":
    just docs-watch {{ quote(PRODUCT) }} {{ quote(PORT) }} {{ quote(OUTPUT) }}

# Format code
[positional-arguments]
fmt *lint_args:
    bash scripts/develop.sh --backend {{ quote(backend) }} fmt "$@"

# Run clippy linter
[positional-arguments]
clippy *lint_args:
    bash scripts/develop.sh --backend {{ quote(backend) }} clippy --workspace --all-targets "$@"

# Build everything in release mode for maximum performance
build-release-all:
    bash scripts/develop.sh --backend {{ quote(backend) }} build --workspace --release

# Build in release mode using the local Cargo artifacts.
dev-release: build-release-all

# Run gammaloop
[positional-arguments]
run *ARGS:
    bash scripts/develop.sh --backend {{ quote(backend) }} run -p gammaloop-api --bin gammaloop --features ufo-import -- "$@"

# Build a selected workspace crate, preferring the shared Nix store.
[positional-arguments]
build CRATE="gammaloop-api" *args:
    #!/usr/bin/env bash
    bash scripts/develop.sh --backend {{ quote(backend) }} build -p "$1" "${@:2}"

# Explicit Cargo iteration, without automatic backend selection.
[positional-arguments]
build-cargo CRATE="gammaloop-api" *args:
    #!/usr/bin/env bash
    bash scripts/develop.sh --backend cargo build -p "$1" "${@:2}"

# Build a native Python wheel: gammaloop or the combined Community host.
[positional-arguments]
python-wheel PACKAGE="gammaloop" *args:
    bash scripts/develop.sh --backend {{ quote(backend) }} python "$@"

# Build and install a wheel into the active environment or repository .venv.
[positional-arguments]
python-develop PACKAGE="gammaloop" *args:
    #!/usr/bin/env bash
    bash scripts/develop.sh --backend {{ quote(backend) }} python "$1" --install "${@:2}"

# Verify dispatch behavior without compiling workspace code.
development-check:
    nix run .#development-tests

# Stop the shared per-user dyndrv daemon after all of its commands have finished.
dyndrv-stop:
    bash scripts/develop.sh --backend dyndrv stop

# Collect unreferenced products in the private dyndrv store.
dyndrv-gc:
    bash scripts/develop.sh --backend dyndrv gc

# Publish queued Hybrid compiler work to the selected Nix store.
dyndrv-promote:
    bash scripts/develop.sh --backend dyndrv promote

# Qualify dyndrv on the host, outside a nested Nix build sandbox.
[positional-arguments]
test-dyndrv-incremental *args:
    #!/usr/bin/env bash
    set -euo pipefail
    root={{ quote(justfile_directory()) }}
    export GAMMALOOP_WORKSPACE_ROOT="$root"
    source scripts/develop_dyndrv.sh
    dyndrv_prepare_validation_args incremental --directory "$@"
    bootstrap=$(dyndrv_bootstrap)
    exec "$bootstrap/tools/bin/python3" "$bootstrap/worker-tests/test_incremental.py" --bootstrap "$bootstrap" "${dyndrv_validation_extra_args[@]}" "$@"

# After activating the Clan role, qualify reuse across two isolated user homes.
[positional-arguments]
test-dyndrv-system *args:
    #!/usr/bin/env bash
    set -euo pipefail
    root={{ quote(justfile_directory()) }}
    export GAMMALOOP_WORKSPACE_ROOT="$root"
    source scripts/develop_dyndrv.sh
    dyndrv_prepare_validation_args system-store --evidence "$@"
    bootstrap=$(dyndrv_bootstrap)
    exec "$bootstrap/tools/bin/python3" "$bootstrap/worker-tests/test_system.py" --bootstrap "$bootstrap" "${dyndrv_validation_extra_args[@]}" "$@"

# Qualify registry sharing, Rust documentation and native Python packaging.
[positional-arguments]
test-dyndrv-extensions *args:
    #!/usr/bin/env bash
    set -euo pipefail
    root={{ quote(justfile_directory()) }}
    export GAMMALOOP_WORKSPACE_ROOT="$root"
    source scripts/develop_dyndrv.sh
    bootstrap=$(dyndrv_bootstrap)
    exec "$bootstrap/tools/bin/python3" .github/scripts/test_dyndrv_extensions.py --bootstrap "$bootstrap" "$@"

# Qualify dyndrv on the host, outside a nested Nix build sandbox.
[positional-arguments]
test-dyndrv *args:
    #!/usr/bin/env bash
    set -euo pipefail
    root={{ quote(justfile_directory()) }}
    export GAMMALOOP_WORKSPACE_ROOT="$root"
    source scripts/develop_dyndrv.sh
    bootstrap=$(dyndrv_bootstrap)
    exec "$bootstrap/tools/bin/python3" .github/scripts/test_dyndrv_integration.py --bootstrap "$bootstrap" "$@"

# Qualify local-source, lockfile and session-tool compiler invalidation boundaries.
[positional-arguments]
test-dyndrv-invalidation *args:
    #!/usr/bin/env bash
    set -euo pipefail
    root={{ quote(justfile_directory()) }}
    export GAMMALOOP_WORKSPACE_ROOT="$root"
    source scripts/develop_dyndrv.sh
    dyndrv_prepare_validation_args invalidation-matrix --directory "$@"
    matrix_args=("${dyndrv_validation_extra_args[@]}")
    dyndrv_prepare_validation_args invalidation-macro --directory "$@"
    macro_args=("${dyndrv_validation_extra_args[@]}")
    bootstrap=$(dyndrv_bootstrap)
    "$bootstrap/tools/bin/python3" "$bootstrap/worker-tests/test_invalidation.py" --bootstrap "$bootstrap" "${matrix_args[@]}" "$@"
    exec "$bootstrap/tools/bin/python3" "$bootstrap/worker-tests/test_macro_sources.py" --bootstrap "$bootstrap" "${macro_args[@]}" "$@"
