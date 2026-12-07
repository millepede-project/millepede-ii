#!/bin/bash
# quick test for alternative build configurations.
#
# Usage: CI/quickTest.sh [events]
#   events: number of generated test records (default 10000)
#
# Runs pede on the wire chamber (-t) and one silicon tracker (-t=BRLF) test model,
# each with its generated steering file, in a fresh
# directory ./quick/<model>. Only checks that pede ends successfully, no full
# reference comparison.

set -eo pipefail

events=${1:-10000}
ci_dir=$(cd "$(dirname "$0")" && pwd)

for test_opt in -t -t=BRLF; do
    run_dir=quick/${test_opt#-}
    mkdir -p "$run_dir"
    echo "=== pede $test_opt -n=$events (in $run_dir)"
    if ! (cd "$run_dir" && pede "$test_opt" -n="$events" > pede.log && "$ci_dir/checkPedeEnd.sh"); then
        tail -50 "$run_dir/pede.log"
        exit 1
    fi
done
