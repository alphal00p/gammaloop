#!/usr/bin/env bash
set -euo pipefail

script_dir=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(CDPATH= cd -- "$script_dir/.." && pwd)
invocation_dir=$(pwd -P)
if [[ -n ${1-} ]]; then
    case $1 in
        /*) output_root=$1 ;;
        *) output_root="$invocation_dir/$1" ;;
    esac
else
    output_root="$repo_root/target/docs-svg-assets"
fi

mkdir -p "$output_root"
output_root=$(CDPATH= cd -- "$output_root" && pwd -P)
cd "$repo_root"

render() {
    local source=$1
    local destination=$2
    local theme=${3-light}
    local inputs=()
    local input
    for input in "${@:4}"; do
        inputs+=(--input "$input")
    done
    mkdir -p "$(dirname -- "$destination")"
    typst compile \
        --root "$repo_root" \
        --format svg \
        --creation-timestamp 0 \
        --input "theme=$theme" \
        --input linnest-identity-targets=true \
        "${inputs[@]}" \
        "$repo_root/$source" \
        "$destination"
    grep -Fq '<svg' "$destination"
}

wait_batch() {
    local status=0
    local pid
    for pid in "${pids[@]}"; do
        if ! wait "$pid"; then
            status=1
        fi
    done
    (( status == 0 )) || exit "$status"
    pids=()
}

queue_render() {
    render "$@" &
    pids+=("$!")
    if (( ${#pids[@]} == 4 )); then
        wait_batch
    fi
}

pids=()
queue_render \
    crates/linnest/typst/examples/play.typ \
    "$output_root/crates/linnest/typst/examples/play.svg"
graph_sources=(docs/assets/typst/portal-graphs/graphs/portal-graph-*.typ)
test "${#graph_sources[@]}" -eq 11
for source in "${graph_sources[@]}"; do
    name=$(basename -- "$source" .typ)
    for theme in light dark; do
        queue_render \
            "$source" \
            "$output_root/docs/assets/graphs/$name-$theme.svg" \
            "$theme"
    done
done

for source in \
    docs/assets/typst/about/double-triangle.typ \
    docs/assets/typst/about/local-unitarity-equation.typ; do
    name=$(basename -- "$source" .typ)
    for theme in light dark; do
        queue_render \
            "$source" \
            "$output_root/docs/assets/about-$name-$theme.svg" \
            "$theme"
    done
done

# One Linnest Cut Explorer frame per Cutkosky cut of the double triangle.
for cut in 0 1 2 3; do
    for theme in light dark; do
        queue_render \
            docs/assets/typst/about/double-triangle-cut.typ \
            "$output_root/docs/assets/about-double-triangle-cut-$cut-$theme.svg" \
            "$theme" \
            "cut=$cut"
    done
done

queue_render \
    docs/assets/typst/marks/local-unitarity.typ \
    "$output_root/docs/assets/local-unitarity-light.svg" \
    light
queue_render \
    docs/assets/typst/marks/local-unitarity.typ \
    "$output_root/docs/assets/local-unitarity-dark.svg" \
    dark
queue_render \
    docs/assets/typst/marks/gammaloop.typ \
    "$output_root/assets/gammalooplogo-light.svg" \
    light
queue_render \
    docs/assets/typst/marks/gammaloop.typ \
    "$output_root/assets/gammalooplogo-dark.svg" \
    dark
queue_render \
    docs/assets/typst/marks/gammaloop.typ \
    "$output_root/assets/gammalooplogo.svg" \
    light
for theme in light dark; do
    queue_render \
        docs/assets/typst/marks/gammaloop-construction.typ \
        "$output_root/docs/assets/gammaloop-construction-$theme.svg" \
        "$theme"
done
queue_render \
    docs/assets/typst/marks/spenso.typ \
    "$output_root/docs/assets/spensologo.svg" \
    light
wait_batch

generated=(
    "$output_root"/docs/assets/about-*.svg
    "$output_root"/docs/assets/graphs/portal-graph-*.svg
    "$output_root"/docs/assets/local-unitarity-*.svg
    "$output_root"/docs/assets/gammaloop-construction-*.svg
    "$output_root"/docs/assets/spensologo.svg
    "$output_root"/assets/gammalooplogo*.svg
)
test "${#generated[@]}" -eq 42

if [[ ${2-} == --check ]]; then
    (
        cd "$output_root"
        sha256sum --check "$repo_root/docs/assets/graph-svgs.sha256"
        for asset in docs/assets/about-local-unitarity-equation-*.svg \
            docs/assets/local-unitarity-*.svg docs/assets/gammaloop-construction-*.svg \
            docs/assets/spensologo.svg assets/gammalooplogo*.svg; do
            cmp "$asset" "$repo_root/$asset"
        done
    )
fi
