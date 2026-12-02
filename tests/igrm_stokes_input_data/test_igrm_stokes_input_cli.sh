#!/usr/bin/env bash

set -euo pipefail

probe=${1:-./igrm_stokes_input_probe}
case_count=0

fail() {
    printf 'FAIL: %s\n' "$1" >&2
    exit 1
}

assert_output() {
    local expected=$1
    shift
    local actual

    actual=$("$@") || fail "command failed unexpectedly: $*"
    [[ "$actual" == "$expected" ]] || fail "expected [$expected], got [$actual]"
    case_count=$((case_count + 1))
}

assert_failure() {
    local expected_message=$1
    shift
    local actual status

    set +e
    actual=$("$@" 2>&1)
    status=$?
    set -e

    [[ $status -eq 5 ]] || fail "expected exit status 5, got $status: $*"
    [[ "$actual" == *"$expected_message"* ]] || \
        fail "missing diagnostic [$expected_message] in [$actual]"
    case_count=$((case_count + 1))
}

reference=(4 4 4 5 5 5 4 4 4 2 0.05 projection 1 1 1)

assert_mutation_failure() {
    local expected_message=$1
    local argument_index=$2
    local replacement=$3
    local arguments=("${reference[@]}")

    arguments[$argument_index]=$replacement
    assert_failure "$expected_message" "$probe" "${arguments[@]}"
}

assert_output $'4 4 4 5 5 5 4 4 4 2 1 1 1\n  0.0500 projection' \
    "$probe" "${reference[@]}"
assert_output $'4 5 6 9 8 7 8 6 4 3 1 2 3\n  0.1250 projection' \
    "$probe" 4 5 6 9 8 7 8 6 4 3 0.125 projection 1 2 3

assert_failure "proper usage with arguments" "$probe"
assert_failure "proper usage with arguments" "$probe" "${reference[@]}" 99
assert_mutation_failure "invalid integer argument" 4 invalid
assert_mutation_failure "invalid real argument" 10 invalid
assert_mutation_failure "number of elements must be positive" 0 0
assert_mutation_failure "number of elements must be positive" 1 -1
assert_mutation_failure "test polynomial degree must be positive" 3 0
assert_mutation_failure "trial polynomial degree must be positive" 7 0
assert_mutation_failure "unsupported polynomial degree in iGRM test space" 4 10
assert_mutation_failure "unsupported polynomial degree in iGRM trial space" 8 10
assert_mutation_failure \
    "projection trial polynomial degree must be at least four" 6 3
assert_mutation_failure \
    "projection test polynomial degree must be strictly greater than trial polynomial degree" \
    3 4
assert_mutation_failure "number of full time steps must be positive" 9 0
assert_mutation_failure "time step must be positive" 10 0
assert_mutation_failure "igrm_stokes supports only the projection scheme" \
    11 crank_nicolson
assert_mutation_failure "spline dimensions exceed supported integer range" \
    0 2147483647
assert_mutation_failure "spline dimensions exceed supported integer range" \
    2 2147483647
assert_mutation_failure "process-grid dimension must be positive" 12 0
assert_mutation_failure "process-grid dimension must be positive" 13 -2
assert_mutation_failure "process-grid dimension must be positive" 14 0

printf 'OK (%d command-line cases)\n' "$case_count"
