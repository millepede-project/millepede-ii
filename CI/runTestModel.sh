#!/bin/bash
# Regression test for one built-in pede test model.
#
# Usage: CI/runTestModel.sh <model> [events]
#   model:  WC (wire chamber, pede -t) or a silicon tracker track model
#           (SL0, SLE, BP, BRLF, BRLC; pede -t=<model>)
#   events: number of generated test records (default 100000)
#
# Generates the test data, refits it with the common steering file CI/mp2str.txt
# and compares the results with the references in CI/refFiles/<model>/.
#
# Exit codes: 0  = results agree with the references
#             99 = pede ran fine, but results differ from the references
#             other = pede or the comparison failed
#
# To update the references after an intended change, copy the produced
# millepede.{res,log,mon,end} into CI/refFiles/<model>/.

set -eo pipefail

model=$1
events=${2:-100000}
ci_dir=$(dirname "$0")
ref_dir=$ci_dir/refFiles/$model

if [ "$model" = "WC" ]; then
    test_opt="-t"
else
    test_opt="-t=$model"
fi

echo "=== Generating test data: pede $test_opt -n=$events"
pede "$test_opt" -n="$events" | tee test.gen.log
"$ci_dir/checkPedeEnd.sh"

echo "=== Refitting with $ci_dir/mp2str.txt"
pede "$ci_dir/mp2str.txt" | tee test.run.log
"$ci_dir/checkPedeEnd.sh"

# Compare all outputs before deciding, so that every difference is reported.
result=0
for ext in res log mon end; do
    echo "=== Comparing millepede.$ext"
    status=0
    python3 -m Millepede.comparePedeResults "$ref_dir/millepede.$ext" "millepede.$ext" || status=$?
    if [ "$status" -eq 99 ]; then
        result=99
    elif [ "$status" -ne 0 ]; then
        exit "$status"
    fi
done
exit $result
