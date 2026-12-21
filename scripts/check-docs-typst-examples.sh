#!/usr/bin/env bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."

for plugin in crates/linnest/typst/{linnest,ec-layout}.wasm crates/kurvst/typst/kurvst.wasm; do
    if [[ ! -s "$plugin" ]]; then
        printf 'Missing Typst plugin %s. Stage the plugins with just sync-drawing-assets-cargo.\n' "$plugin" >&2
        exit 1
    fi
done

output=$(mktemp -d)
trap 'rm -rf -- "$output"' EXIT

for source in crates/{kurvst,linnest}/typst/{examples/*.typ,docs/manual.typ}; do
    printf 'Checking %s\n' "$source"
    typst compile --features html --root . "$source" "$output/example.pdf"
done
