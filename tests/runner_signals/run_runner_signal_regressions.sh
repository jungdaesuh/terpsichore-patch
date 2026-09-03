#!/usr/bin/env bash
set -euo pipefail

# The same file is exposed as a blocking `make` in each runner's PATH.  This
# makes the signal point deterministic while still exercising the real runner.
if [[ ${0##*/} == make ]]; then
    : > "$TERPSICHORE_SIGNAL_READY"
    while :; do
        sleep 1
    done
fi

test_dir=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
repo_root=$(CDPATH= cd -- "$test_dir/../.." && pwd -P)
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-signals.XXXXXXXX")
cleanup() {
    cleanup_status=$?
    trap - EXIT
    rm -r -- "$scratch_dir"
    exit "$cleanup_status"
}
trap cleanup EXIT

mkdir -- "$scratch_dir/bin"
ln -s -- "$test_dir/run_runner_signal_regressions.sh" \
    "$scratch_dir/bin/make"

run_term_case() {
    local name=$1
    local runner=$2
    local case_dir="$scratch_dir/$name"
    local ready="$case_dir/make.ready"
    local runner_pid status attempt

    mkdir -- "$case_dir" "$case_dir/tmp"
    PATH="$scratch_dir/bin:$PATH" \
        TMPDIR="$case_dir/tmp" \
        TERPSICHORE_SIGNAL_READY="$ready" \
        setsid "$runner" >"$case_dir/stdout" 2>"$case_dir/stderr" &
    runner_pid=$!

    for attempt in {1..500}; do
        [[ -e "$ready" ]] && break
        if ! kill -0 "$runner_pid" 2>/dev/null; then
            wait "$runner_pid" || true
            printf '%s exited before reaching the signal point\n' "$name" >&2
            exit 1
        fi
        sleep 0.01
    done
    [[ -e "$ready" ]] || {
        printf '%s did not reach the signal point\n' "$name" >&2
        exit 1
    }

    kill -TERM -- "-$runner_pid"
    set +e
    wait "$runner_pid"
    status=$?
    set -e
    if (( status != 143 )); then
        printf '%s TERM status was %s, expected 143\n' "$name" "$status" >&2
        exit 1
    fi
    if compgen -G "$case_dir/tmp/terpsichore-*" >/dev/null; then
        printf '%s left its runner scratch directory after TERM\n' "$name" >&2
        exit 1
    fi
    printf '%-22s PASS (TERM status 143, scratch removed)\n' "$name"
}

run_term_case qas3_runner \
    "$repo_root/tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh"
run_term_case converter_runner \
    "$repo_root/tests/converters/run_converter_regressions.sh"

printf '%s\n' 'Runner signal-status regressions passed'
