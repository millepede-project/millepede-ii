#!/bin/bash
# Check the pede status from millepede.end in the current directory.
# Status 0 (normal) and 1 (warnings, bad measurements) pass - the latter is
# expected for the SL0/SLE test models, which neglect multiple scattering.
# Severe warnings, aborts, or a missing millepede.end (crash) fail.

if [ ! -s millepede.end ]; then
    echo "ERROR: pede wrote no millepede.end"
    exit 1
fi
echo "pede end status: $(cat millepede.end)"
status=$(awk '{print $1; exit}' millepede.end)
[ "$status" -le 1 ]
