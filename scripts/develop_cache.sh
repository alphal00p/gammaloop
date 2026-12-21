# shellcheck shell=bash
# Cache only Nix outputs, with a separate GC root per platform and input digest.
development_cache_home() {
    local shared
    shared=/common/build-cache/$(id -un)
    if [[ -d $shared && -O $shared && -w $shared ]]; then
        printf '%s\n' "$shared"
    else
        printf '%s\n' "${XDG_CACHE_HOME:-$HOME/.cache}"
    fi
}

development_prune_cache() {
    local parent=$1 keep=$2 entry
    [[ -d $parent && -O $parent ]] || return 0
    while IFS= read -r -d '' entry; do
        [[ $entry != "$keep" ]] || continue
        rm -rf -- "$entry" 2>/dev/null || true
    done < <(find "$parent" -mindepth 1 -maxdepth 1 -type d -mtime +14 -print0 2>/dev/null || true)
}

development_cached_output() (
    local name=$1 member=$2 attribute=$3 probe=$4
    shift 4
    local digest parent cache checksum input
    if command -v sha256sum >/dev/null 2>&1; then
        checksum=(sha256sum)
    else
        checksum=(shasum -a 256)
    fi
    # Hash the input files independently, omitting checkout-dependent filenames.
    digest=$(
        {
            uname -sm
            for input in "$@"; do "${checksum[@]}" < "$input" || exit; done
            printf '%s\n' "${GAMMALOOP_DYNDRV_PYTHON:-}"
        } | "${checksum[@]}"
    ) || return
    parent="$(development_cache_home)/$name"
    cache="$parent/${digest%% *}"
    if [[ ! -e $cache/root/$probe ]]; then
        umask 077
        mkdir -p -- "$cache" || return
        unset SYMBOLICA_LICENSE SYMBOLICA_LICENSE_PATH SYMBOLICA_LICENSE_SIGNED SYMBOLICA_LICENSE_FILE
        nix build --impure --out-link "$cache/root" --file "$member" ${attribute:+"$attribute"} || return
        development_prune_cache "$parent" "$cache"
    fi
    touch "$cache" 2>/dev/null || true
    readlink "$cache/root"
)

# Stage the workspace's declared Symbolica render assets into a content-hashed
# cache directory so native Cargo and cargo-dyndrv test/run sessions work outside
# `nix develop` without invalidating compiler requests. A consumer without a
# manifest (older revisions) contributes nothing; a declared asset that is
# missing, escapes its package or disagrees with another consumer's copy fails.
development_ensure_render_data() {
    local workspace_root=${1:-} python_bin=${2:-}
    [[ -z ${SYMBOLICA_DATA_DIRECTORY:-} ]] || return 0
    [[ -n $workspace_root && -f $workspace_root/crates/linnet-render-py/data.json ]] || return 0
    [[ -n $python_bin && -x $python_bin ]] || return 0
    local cache_home staged
    cache_home=$(development_cache_home)
    if ! staged=$("$python_bin" - "$workspace_root" "$cache_home" <<'PY'
import hashlib, json, os, shutil, sys, tempfile
from pathlib import Path

root = Path(sys.argv[1])
cache_home = Path(sys.argv[2])


def digest(path):
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            hasher.update(chunk)
    return hasher.digest()


hasher = hashlib.sha256()
# Asset name -> (source path, content digest, declaring consumer).
entries = {}
license_file = None
for consumer_name in ("linnet-render-py", "vakint"):
    consumer = root / "crates" / consumer_name
    manifest = consumer / "data.json"
    if not manifest.is_file():
        continue
    manifest_bytes = manifest.read_bytes()
    hasher.update(consumer_name.encode("utf-8"))
    hasher.update(b"\0")
    hasher.update(manifest_bytes)
    for asset in json.loads(manifest_bytes)["assets"]:
        if asset.get("package") is not None:
            continue
        name, rel = Path(asset["name"]), Path(asset["path"])
        if name.is_absolute() or ".." in name.parts or rel.is_absolute() or ".." in rel.parts:
            raise SystemExit(f"invalid render asset path in {manifest}: {asset!r}")
        source = consumer / rel
        if not source.is_file():
            raise SystemExit(f"render asset {name} declared in {manifest} is missing: {source}")
        content = digest(source)
        previous = entries.get(name)
        if previous is not None:
            if previous[1] != content:
                raise SystemExit(
                    f"render consumers {previous[2]} and {consumer_name} disagree on asset {name}"
                )
            continue
        hasher.update(str(name).encode("utf-8"))
        hasher.update(b"\0")
        hasher.update(content)
        entries[name] = (source, content, consumer_name)
    if consumer_name == "linnet-render-py":
        candidate = consumer / "fonts" / "STIX-Two-OFL.txt"
        if candidate.is_file():
            license_file = candidate
            hasher.update(b"STIX-Two-OFL.txt\0")
            hasher.update(digest(candidate))

parent = cache_home / "gammaloop-render-data"
dest = parent / hasher.hexdigest()[:32]
ready = dest / ".ready"
if ready.is_file():
    print(dest)
    raise SystemExit(0)

parent.mkdir(parents=True, exist_ok=True)
tmp = Path(tempfile.mkdtemp(prefix=".tmp-", dir=parent))
try:
    for name, (source, _, _) in entries.items():
        target = tmp / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    if license_file is not None:
        shutil.copyfile(license_file, tmp / "STIX-Two-OFL.txt")
    (tmp / ".ready").write_text("ok\n", encoding="utf-8")
    try:
        os.rename(tmp, dest)
    except OSError:
        if not ready.is_file():
            raise
        shutil.rmtree(tmp, ignore_errors=True)
except Exception:
    shutil.rmtree(tmp, ignore_errors=True)
    raise
print(dest)
PY
    ); then
        echo "error: could not stage the Symbolica render assets for $workspace_root" >&2
        return 1
    fi
    if [[ -n $staged && -d $staged ]]; then
        export SYMBOLICA_DATA_DIRECTORY="$staged"
    fi
}
