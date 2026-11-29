#!/usr/bin/env bash

set -euo pipefail

probe=${1:-./igrm_eirksson_input_probe}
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
    [[ "$actual" == "$expected" ]] || \
        fail "expected [$expected], got [$actual]"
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

# nelem, p_test, c_test, p_trial, c_trial, process grid, steps, dt, scheme
valid=(4 5 6 4 5 6 1 2 0 2 3 4 1 2 3 1 2 3 7 0.125 dg)
prefix="4 5 6 4 5 6 1 2 0 2 3 4 1 2 3 1 2 3 7"

assert_output "$prefix 1.2500000000000000E-001 1 dg" \
    "$probe" "${valid[@]}"
assert_output "$prefix 1.2500000000000000E-001 2 pr" \
    "$probe" "${valid[@]:0:20}" PEACEMAN_RACHFORD
assert_output "$prefix 1.2500000000000000E-001 3 be" \
    "$probe" "${valid[@]:0:20}" backward-euler

# Zero steps and a D exponent remain valid for conforming positive-degree spaces.
assert_output \
    "4 5 6 2 2 2 0 0 0 1 1 1 0 0 0 3 2 1 0 5.0000000000000000E-001 1 dg" \
    "$probe" 4 5 6 2 2 2 0 0 0 1 1 1 0 0 0 3 2 1 0 5d-1 DG

# Equal polynomial degrees are valid when continuity gives a larger test space.
assert_output \
    "4 5 6 2 2 2 0 0 0 2 2 2 1 1 1 1 1 1 1 1.0000000000000001E-001 3 be" \
    "$probe" 4 5 6 2 2 2 0 0 0 2 2 2 1 1 1 1 1 1 1 0.1 be

assert_failure "proper usage with arguments" "$probe"
assert_failure "proper usage with arguments" "$probe" "${valid[@]:0:20}"
assert_failure "proper usage with arguments" "$probe" "${valid[@]}" extra

assert_failure "invalid integer argument" \
    "$probe" bad "${valid[@]:1}"
assert_failure "invalid integer argument" \
    "$probe" "${valid[@]:0:4}" 5.0 "${valid[@]:5}"
assert_failure "invalid integer argument" \
    "$probe" "${valid[@]:0:8}" broken "${valid[@]:9}"
assert_failure "invalid integer argument" \
    "$probe" "${valid[@]:0:11}" 2147483648 "${valid[@]:12}"
assert_failure "invalid integer argument" \
    "$probe" "${valid[@]:0:18}" seven "${valid[@]:19}"

assert_failure "invalid real argument" \
    "$probe" "${valid[@]:0:19}" invalid dg
assert_failure "invalid real argument" \
    "$probe" "${valid[@]:0:19}" 1.0junk dg
assert_failure "invalid real argument" \
    "$probe" "${valid[@]:0:19}" nan dg

assert_failure "number of elements must be positive" \
    "$probe" 0 "${valid[@]:1}"
assert_failure "number of elements must be positive" \
    "$probe" 4 -5 "${valid[@]:2}"

assert_failure "test polynomial degree must be positive" \
    "$probe" "${valid[@]:0:3}" -1 "${valid[@]:4}"
assert_failure "test polynomial degree must be positive" \
    "$probe" "${valid[@]:0:3}" 0 "${valid[@]:4}"
assert_failure "trial polynomial degree must be positive" \
    "$probe" "${valid[@]:0:9}" -1 "${valid[@]:10}"
assert_failure "trial polynomial degree must be positive" \
    "$probe" "${valid[@]:0:9}" 0 "${valid[@]:10}"
assert_failure "polynomial degree exceeds supported maximum 9" \
    "$probe" "${valid[@]:0:3}" 10 "${valid[@]:4}"
assert_failure "polynomial degree exceeds supported maximum 9" \
    "$probe" "${valid[@]:0:11}" 10 "${valid[@]:12}"

assert_failure \
    "test continuity must be between zero and polynomial degree minus one" \
    "$probe" "${valid[@]:0:6}" -1 "${valid[@]:7}"
assert_failure \
    "test continuity must be between zero and polynomial degree minus one" \
    "$probe" "${valid[@]:0:7}" 5 "${valid[@]:8}"
assert_failure \
    "trial continuity must be between zero and polynomial degree minus one" \
    "$probe" "${valid[@]:0:12}" -1 "${valid[@]:13}"
assert_failure \
    "trial continuity must be between zero and polynomial degree minus one" \
    "$probe" "${valid[@]:0:14}" 4 "${valid[@]:15}"

# Equality and an actual reversal of test/trial dimensions are both invalid.
assert_failure "must be greater than trial-space dimension" \
    "$probe" 4 5 6 2 5 6 1 2 0 2 3 4 1 2 3 1 2 3 7 0.125 dg
assert_failure "must be greater than trial-space dimension" \
    "$probe" 4 5 6 3 5 6 2 2 0 2 3 4 0 2 3 1 2 3 7 0.125 dg

assert_failure "spline dimensions exceed supported integer range" \
    "$probe" 2147483647 "${valid[@]:1}"

assert_failure "process-grid dimension must be positive" \
    "$probe" "${valid[@]:0:15}" 0 "${valid[@]:16}"
assert_failure "process-grid dimension must be positive" \
    "$probe" "${valid[@]:0:16}" -2 "${valid[@]:17}"
assert_failure "process-grid dimension must be positive" \
    "$probe" "${valid[@]:0:17}" 0 "${valid[@]:18}"
assert_failure "number of full time steps must be non-negative" \
    "$probe" "${valid[@]:0:18}" -1 "${valid[@]:19}"
assert_failure "time step must be positive" \
    "$probe" "${valid[@]:0:19}" 0 dg
assert_failure "time step must be positive" \
    "$probe" "${valid[@]:0:19}" -0.125 dg

assert_failure "forward euler is not an iGRM time-scheme option" \
    "$probe" "${valid[@]:0:20}" fe
assert_failure "unknown time scheme" \
    "$probe" "${valid[@]:0:20}" crank-nicolson

printf 'OK (%d command-line cases)\n' "$case_count"
