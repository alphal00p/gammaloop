#!/usr/bin/env bash
# Run pinned native development tools in the current directory.
set -eo pipefail
if [[ $# == 0 ]]; then
    echo "Usage: ${0##*/} COMMAND [ARG ...]" >&2
    exit 2
fi
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
source "$root/scripts/develop_cache.sh"
environment=$(development_cached_output gammaloop-dev-env "$root/nix/native-dev-env.nix" "" activate \
    "$root/flake.lock" "$root/nix/native-dev-env.nix" "$root/nix/native-linker.nix")
# shellcheck disable=SC1091
source "$environment/activate"
exec "$@"
