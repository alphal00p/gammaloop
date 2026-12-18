# shellcheck shell=bash
# shellcheck disable=SC2154  # Shared parser state is owned by develop.sh.
dyndrv_bootstrap() {
    source "$root/scripts/develop_cache.sh"
    development_cached_output gammaloop-dyndrv-bootstrap "$root/nix/dyndrv-bootstrap.nix" tools environment.json \
        "$root/flake.lock" "$root/nix/dyndrv-bootstrap.nix" "$root/nix/dyndrv.nix" \
        "$root/nix/native-linker.nix"
}

dyndrv_check_validation_dir() {
    local resolved root_resolved
    resolved=$(realpath -m -- "$1")
    root_resolved=$(realpath -m -- "$root")
    case "$resolved" in
        /shared|/shared/*)
            echo "error: dyndrv validation directory must resolve outside /shared: $resolved" >&2
            return 2
            ;;
        "$root_resolved"|"$root_resolved"/*)
            echo "error: dyndrv validation directory must resolve outside the workspace checkout: $resolved" >&2
            return 2
            ;;
    esac
    printf '%s\n' "$resolved"
}

dyndrv_validation_dir() {
    local name=$1 shared digest checksum candidate
    if command -v sha256sum >/dev/null 2>&1; then
        checksum=(sha256sum)
    else
        checksum=(shasum -a 256)
    fi
    digest=$(printf '%s' "$root" | "${checksum[@]}")
    shared=/common/build-cache/$(id -un)
    if [[ -d $shared && -O $shared && -w $shared ]]; then
        candidate="$shared/gammaloop-dyndrv-validation/${digest:0:16}/$name"
    else
        candidate="${XDG_STATE_HOME:-$HOME/.local/state}/gammaloop-dyndrv-validation/${digest:0:16}/$name"
    fi
    dyndrv_check_validation_dir "$candidate"
}

# shellcheck disable=SC2034  # dyndrv_validation_extra_args is read by callers in justfile.
dyndrv_prepare_validation_args() {
    local name=$1 flag=$2 value="" has_override=false i=3
    dyndrv_validation_extra_args=()
    while [[ $i -le $# ]]; do
        local arg=${!i} opt=${!i%%=*}
        if [[ $arg == "--" ]]; then
            break
        elif [[ $arg == "$flag" ]]; then
            (( i + 1 <= $# )) || { echo "error: missing value for $flag" >&2; return 2; }
            local next=$(( i + 1 ))
            value=${!next}
            dyndrv_check_validation_dir "$value" >/dev/null || return $?
            has_override=true
            i=$(( i + 2 ))
            continue
        elif [[ $arg == "$flag="* ]]; then
            value=${arg#*=}
            dyndrv_check_validation_dir "$value" >/dev/null || return $?
            has_override=true
        elif [[ $opt == --?* && $opt != "$flag" && $flag == "$opt"* ]]; then
            echo "error: abbreviated option $opt is not supported; use $flag" >&2
            return 2
        fi
        i=$(( i + 1 ))
    done
    if [[ $has_override == false ]]; then
        value=$(dyndrv_validation_dir "$name") || return $?
        dyndrv_validation_extra_args=("$flag" "$value")
    fi
}

dyndrv_has_split_build_dir() {
    local bootstrap_py=$1; shift
    [[ -z ${CARGO_INCLUDE:-} ]] || return 1
    local has_cli_config=false arg
    for arg in "$@"; do
        [[ $arg != "--" ]] || break
        case "$arg" in
            --config|--config=*) has_cli_config=true; break ;;
        esac
    done
    if [[ $has_cli_config == false && -n ${CARGO_BUILD_BUILD_DIR+set} ]]; then
        [[ $CARGO_BUILD_BUILD_DIR == */'{workspace-path-hash}' ]]
        return $?
    fi
    local cargo_home=${CARGO_HOME:-${HOME:+$HOME/.cargo}}
    local py=$bootstrap_py
    [[ -x $py ]] || py=$(command -v python3 || true)
    [[ -n $py ]] || return 1
    "$py" - "$root" "${cargo_home:-}" "$@" <<'PY'
import os, sys, tomllib
from pathlib import Path

root = Path(sys.argv[1])
cargo_home = Path(sys.argv[2]) if sys.argv[2] else None
argv = sys.argv[3:]

cli = []
it = iter(argv)
for token in it:
    if token == "--":
        break
    if token == "--config":
        try:
            cli.append(next(it))
        except StopIteration:
            sys.exit(1)
    elif token.startswith("--config="):
        cli.append(token.split("=", 1)[1])

def parse_toml(raw: bytes):
    data = tomllib.loads(raw.decode("utf-8"))
    if "include" in data:
        raise ValueError("include unsupported")
    if "build" not in data:
        return None
    build = data["build"]
    if not isinstance(build, dict):
        raise ValueError("invalid build table")
    if "build-dir" not in build:
        return None
    val = build["build-dir"]
    if not isinstance(val, str):
        raise ValueError("invalid build-dir")
    return val

try:
    for item in reversed(cli):
        candidate = root / item
        raw = candidate.read_bytes() if candidate.is_file() else item.encode("utf-8")
        res = parse_toml(raw)
        if res is not None:
            sys.exit(0 if res.endswith("/{workspace-path-hash}") else 1)
    if "CARGO_BUILD_BUILD_DIR" in os.environ:
        sys.exit(0 if os.environ["CARGO_BUILD_BUILD_DIR"].endswith("/{workspace-path-hash}") else 1)
    dirs = []
    for anc in [root, *root.parents]:
        d = anc / ".cargo"
        if d not in dirs:
            dirs.append(d)
    if cargo_home is not None:
        resolved_ch = (root / cargo_home) if not cargo_home.is_absolute() else cargo_home
        if resolved_ch not in dirs:
            dirs.append(resolved_ch)
    for d in dirs:
        chosen = d / "config" if os.path.lexists(d / "config") else (d / "config.toml" if os.path.lexists(d / "config.toml") else None)
        if chosen is not None:
            res = parse_toml(chosen.read_bytes())
            if res is not None:
                sys.exit(0 if res.endswith("/{workspace-path-hash}") else 1)
except Exception:
    sys.exit(1)
sys.exit(1)
PY
}

# The public Cargo argv is constructed once by develop.sh. Only worker ownership
# and immutable compiler delivery belong to this backend.
dyndrv_main() {
    case "$action" in
        upload-preview)
            fail "dyndrv does not support $action; select backend=nix or backend=cargo explicitly" ;;
    esac
    local bootstrap mode=${CARGO_DYNDRV_MODE:-hybrid} state shared
    shared=/common/build-cache/$(id -un)
    state=$(realpath -m -- "${CARGO_DYNDRV_STATE:-${XDG_STATE_HOME:-$HOME/.local/state}/cargo-dyndrv}")
    case "$state" in
        /shared|/shared/*)
            [[ -d $shared && -O $shared && -w $shared ]] || fail "dyndrv state requires an owned writable directory outside /shared"
            state="$shared/cargo-dyndrv"
            ;;
    esac
    if [[ -z ${CARGO_DYNDRV_STATE:-} && -d $shared && -O $shared && -w $shared ]]; then
        state="$shared/cargo-dyndrv"
    fi
    # The audited worker exports Rustdoc and runs the Python wheel hooks.
    case "$action" in doc|python) mode=nix ;; esac
    export CARGO_DYNDRV_STATE="$state" CARGO_DYNDRV_MODE="$mode"
    bootstrap=$(dyndrv_bootstrap)
    if [[ -n ${GAMMALOOP_EXTRA_RUSTFLAGS:-} ]]; then
        # An exported RUSTFLAGS replaces the worker's pinned compiler flags.
        # Extend the caller's flags when given, and the pinned ones otherwise.
        local base_rustflags=${RUSTFLAGS:-}
        if [[ -z $base_rustflags ]]; then
            base_rustflags=$("$bootstrap/tools/bin/python3" -c 'import json, sys; print(json.load(open(sys.argv[1]))["environment"].get("RUSTFLAGS", ""))' "$bootstrap/environment.json")
        fi
        export RUSTFLAGS="${base_rustflags:+$base_rustflags }$GAMMALOOP_EXTRA_RUSTFLAGS"
    fi
    if [[ ( $action == test || $action == run ) && -z ${SYMBOLICA_DATA_DIRECTORY:-} && -f $root/crates/linnet-render-py/data.json ]]; then
        source "$root/scripts/develop_cache.sh"
        development_ensure_render_data "$root" "$bootstrap/tools/bin/python3"
    fi

    # Keep final binaries and Nextest reports in the caller's target directory.
    # The worker still mounts and owns Cargo's separate build directory.
    if [[ $mode == hybrid &&
          ( $action == build || $action == run || $action == test || $action == list ) ]] &&
       dyndrv_has_split_build_dir "$bootstrap/tools/bin/python3" "$@"; then
        local arg target_dir=${CARGO_TARGET_DIR:-"$root/target"}
        for arg in "$@"; do
            [[ $arg != -- ]] || break
            case "$arg" in --target-dir|--target-dir=*) target_dir=; break ;; esac
        done
        if [[ -n $target_dir ]]; then
            target_dir=$(realpath -m -- "$target_dir")
            local prefix=1
            [[ $1 != nextest ]] || prefix=2
            set -- "${@:1:prefix}" --target-dir "$target_dir" "${@:prefix+1}"
        fi
    fi
    if [[ $action == python ]]; then
        PATH="$bootstrap/tools/bin:$PATH" GAMMALOOP_DYNDRV_BOOTSTRAP="$bootstrap" "$bootstrap/tools/bin/python3" \
            "$root/scripts/python_wheel.py" --backend dyndrv "$@"
    else
        "$bootstrap/tools/bin/cargo-dyndrv-worker" \
            --bootstrap "$bootstrap" --workspace "$root" --action "$action" -- "$@"
    fi
}
