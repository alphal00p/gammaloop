# Ordinary local and CI recipes share the strict fast policy in nextest.toml.
# Select one crate or a comma-separated list (for example `just test idenso,feynkit-graph`),
# or pass additional `-p CRATE` flags alongside Nextest arguments.
[positional-arguments]
test CRATES *args:
    #!/usr/bin/env bash
    set -euo pipefail
    [[ -n $1 && $1 != *, && $1 != ,* && $1 != *,,* ]] || { echo "error: empty crate name in '$1'" >&2; exit 2; }
    IFS=, read -r -a crates <<< "$1"
    package_args=()
    for crate in "${crates[@]}"; do
        package_args+=(-p "$crate")
    done
    exec bash scripts/develop.sh --backend {{ quote(backend) }} test "${package_args[@]}" "${@:2}"

# Explicit Cargo iteration with ordinary defaults and requested features.
# Accepts one crate or a comma-separated list (for example `just test-cargo idenso,feynkit-graph`).
[positional-arguments]
test-cargo CRATES *args:
    #!/usr/bin/env bash
    set -euo pipefail
    [[ -n $1 && $1 != *, && $1 != ,* && $1 != *,,* ]] || { echo "error: empty crate name in '$1'" >&2; exit 2; }
    IFS=, read -r -a crates <<< "$1"
    package_args=()
    for crate in "${crates[@]}"; do
        package_args+=(-p "$crate")
    done
    exec bash scripts/develop.sh --backend cargo test "${package_args[@]}" "${@:2}"

# Classes narrow the fast lane; selecting `slow` does not enable ignored tests
# or the long cases reserved for main. With no class, select the whole fast lane.
[positional-arguments]
test_gammaloop *args:
    #!/usr/bin/env bash
    set -euo pipefail
    raw_args=("$@")
    cargo_profile_args=(--cargo-profile {{ quote(profile) }})
    filter_terms=()
    nextest_args=()
    passthrough_mode=0
    for arg in "${raw_args[@]}"; do
        if [ "$passthrough_mode" -eq 1 ]; then
            nextest_args+=("$arg")
            continue
        fi
        case "$arg" in
            --)
                passthrough_mode=1
                nextest_args+=(--)
                ;;
            base)
                filter_terms+=('not test(/(^|::)(slow|failing)::/)')
                ;;
            important|slow|failing)
                filter_terms+=("test(/(^|::)${arg}::/)")
                ;;
            --release)
                cargo_profile_args=(--release)
                ;;
            --test=*|--fail-fast|--ff|--no-fail-fast|--nff)
                nextest_args+=("$arg")
                ;;
            *)
                echo "unknown test_gammaloop selection: $arg" >&2
                echo 'classes: base important slow failing; test filters follow --' >&2
                exit 1
                ;;
        esac
    done
    cmd=(bash scripts/develop.sh --backend {{ quote(backend) }} test --workspace "${cargo_profile_args[@]}")
    if [ ${#filter_terms[@]} -gt 0 ]; then
        filterset="${filter_terms[0]}"
        for term in "${filter_terms[@]:1}"; do
            filterset="$filterset or $term"
        done
        cmd+=(-E "$filterset")
    fi
    cmd+=("${nextest_args[@]}")
    "${cmd[@]}"

# Run the scalar LU cases admitted to the strict fast lane.
test_LU_scalar_xs:
    #!/usr/bin/env bash
    set -euo pipefail
    export CARGO_BUILD_JOBS=1 NEXTEST_TEST_THREADS=1 NEXTEST_RETRIES=0
    export NEXTEST_STATUS_LEVEL="${NEXTEST_STATUS_LEVEL:-pass}"
    export RUST_MIN_STACK=67108864 INSTA_UPDATE=no
    # Keep the matrix on its normal assertion, cleanup and evaluator paths.
    unset GL_ALL_LOG_FILTER INSTA_FORCE_PASS GAMMALOOP_TESTS_NO_CLEAN_STATE
    unset SPENSO_NETWORK_PROFILE SPENSO_NETWORK_PROFILE_VERBOSE SPENSO_NETWORK_PROFILE_ATOM_BYTES
    unset SPENSO_NETWORK_LAZY_TENSOR_SUMS SPENSO_NETWORK_MAX_LAZY_DISTRIBUTED_TERMS
    export GL_DISPLAY_FILTER=off GL_LOGFILE_FILTER=off
    mkdir -p target/test_LU_scalar_xs
    run_dir="$(mktemp -d target/test_LU_scalar_xs/run.XXXXXX)"
    exec python3 bin/ram_watchdog.py --limit-gb 30 \
        --log "$run_dir/watchdog.jsonl" -- \
        just test_gammaloop --test=test_runs --fail-fast -- \
        scalar_3l_cross_section_inspects::

test-all:
    just _test-ci

# Explicit release compilation retains the same runtime selection and cap.
[positional-arguments]
test-release *args:
    bash scripts/develop.sh --backend {{ quote(backend) }} test --workspace --release "$@"

[positional-arguments]
test-ci *args:
    just _test-ci "$@"

# The SymJIT backend mismatch is platform-specific; Linux runs this comparison.
macos_ci_filter := "not test(=aa_aa::important::aa_aa_local_inspect_backend_consistency)"

[positional-arguments]
test-ci-mac *args:
    just _test-ci -E {{ quote(macos_ci_filter) }} "$@"

# The external NixCI core check runs the large-memory group.
test-ci-hosted:
    just _test-ci -E {{ quote("not group(=large-memory-worker)" + if os() == "macos" { " and " + macos_ci_filter } else { "" }) }}

[positional-arguments]
_test-ci *args:
    bash scripts/develop.sh --backend {{ quote(backend) }} test --workspace "$@"

# Run the Python API integration tests explicitly after preparing the Python env.
test-python-api:
    #!/usr/bin/env bash
    selected_backend={{ quote(backend) }}
    # Auto uses the Nix runner that prepares the extension for these tests.
    if [[ $selected_backend == auto ]]; then
        export CARGO_DYNDRV_MODE=nix
    fi
    exec bash scripts/develop.sh --backend "$selected_backend" test -p gammaloop-integration-tests --features python-api-tests --test test_python_api

[positional-arguments]
test-fast *args:
    just _test-ci "$@"

# Inventory includes skipped and ignored tests; listing does not run their bodies.
list-all-tests:
    bash scripts/develop.sh --backend {{ quote(backend) }} list --workspace --profile ci_full

# Example: just test_one evaluate_1l_scalar_vacuum
[positional-arguments]
test_one TEST_NAME:
    just _test-ci "$@"

# Nocapture serializes the selected fast tests and retains their timeout.
[positional-arguments]
test-verbose TEST_NAME:
    just _test-ci "$@" --nocapture

# Exact algebra regressions independent of the on-shell component operation.
[positional-arguments]
test-fixed-frame-algebra *args:
    bash scripts/develop.sh --backend {{ quote(backend) }} test -p spenso -p idenso -p spenso-hep-lib -p gammalooprs -p vakint --features spenso/symbolica --lib --test on_shell_projectors --test component_selectors --test tensor_reduction_mode_tests \
        -E 'test(overlap_numerators::tests) or test(exact_scalar_sum_keys_) or test(compact_factors_) or test(native_projector_markers_remain_lorentz_ports) or test(native_tensor_coefficients_keep_their_connected_lorentz_interface) or test(scalar_laurent_boundary_preserves_powered_opaque_coefficients) or test(tensor_backend_modes_retain_powered_external_coefficients) or test(whole_numerator_and_projected_analytic_backends_have_identical_laurent_coefficients) or test(projected_temporal_and_external_slashes_share_a_native_interface) or test(restored_projector_indices_are_fresh_after_dimension_unification) or test(restored_symbolic_vakint_slots_preserve_the_native_source_interface) or binary(=on_shell_projectors) or binary(=component_selectors) or test(fixed_frame_regressions) or test(fixed_basis_products) or test(fixed_minkowski_basis_products) or test(metric_constructor) or test(sparse_evaluation_preserves_flat_positions) or (package(gammalooprs) and (test(projected_fixed_velocity) or test(exact_os_coefficients_use_fundamental_color_dimension_identities) or test(analytic_os_temporal_dot) or test(analytic_spin_expansion_preserves_powered_scalar_products) or test(analytic_spin_simplification_preserves_shared_color_factor) or test(projected_dirac_algebra_precedes_single_and_double_pole_expansion) or test(projected_dirac_numerator_matches_scalar_master_before_backend_truncation) or test(analytic_uv_spin_algebra_rejects_unsupported_residual_contractions) or test(residual_tensor_contractions_are_checked_per_analytic_branch) or test(scalar_dimensions_are_substituted_inside_functions_but_not_lorentz_slots)))' "$@"

generation_oracle_filter := "binary(=generation_oracle) or (package(feynkit-generator) and test(/^generation::/) and not test(/::failing::/)) or (package(linnet) and test(/^half_edge::generate::/)) or (package(feynkit-py) and test(=generation::tests::python_typed_hooks_prune_like_rust_hooks))"
generation_oracle_heavy_filter := "(binary(=generation_oracle) and not test(/^(frame_certificate|frames)::/)) or test(/^generation::search_census::/)"

# Run the nonignored generation oracles with the historical dev-optim build profile.
[positional-arguments]
generation-oracle *args:
    bash scripts/develop.sh --backend cargo test -p linnet -p feynkit-generator -p feynkit-py --cargo-profile dev-optim --retries 0 -E {{ quote(generation_oracle_filter) }} "$@"

# Run the ignored large workloads with the full profile's timeout and one test process.
# A workload still exercises the configured 1, 8 and 32 worker matrix internally.
[positional-arguments]
generation-oracle-heavy *args:
    bash scripts/develop.sh --backend cargo test -p feynkit-generator --cargo-profile dev-optim --profile ci_full --retries 0 --test-threads 1 --run-ignored only -E {{ quote(generation_oracle_heavy_filter) }} "$@"

# Run the scheduled long-validation cases (#334 GL262, photonic amplitudes) with
# their multi-hour budgets; narrow with -E. Main's long partitions exclude them.
[positional-arguments]
test-validation *args:
    bash scripts/develop.sh --backend {{ quote(backend) }} test -p gammaloop-integration-tests --profile ci_validation --no-tests fail "$@"

# Run the manual-only validation (#328 Mercedes with one extra loop) without a
# deadline. No CI job runs it; see docs/architecture/ci.typ.
[positional-arguments]
test-manual-validation *args:
    bash scripts/develop.sh --backend {{ quote(backend) }} test -p gammaloop-integration-tests --profile manual_validation --no-tests fail "$@"

# Measure diagram-generation instructions or compare retained measurements.
[positional-arguments]
generation-ir *args:
    python3 bin/generation_ir.py "$@"
