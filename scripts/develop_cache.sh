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
