#!/usr/bin/env bash
# nm_list_inputs.sh — thin entry point for
# src/matrices/list_inputs.sh: scans a flat cohort directory
# of raw MRI inputs and reports, per (id, timepoint), which required files
# exist and whether nm_0_dwi.sh / nm_1_anat.sh could
# run for it. Run this BEFORE either of those, against your own cohort
# directory -- it never writes to results/ or any other nm_pipeline output.
# Its joblists leave out sessions already finished in --results, unless
# --force is given.
#
# All flags pass straight through -- see
# src/matrices/list_inputs.sh's own header for the full
# option list, the output columns, and what "complete" means.
#
# Usage: nm_list_inputs.sh --bids DIR [--out inputs.tsv]
#            [--results DIR --joblist-dwi FILE --joblist-anat FILE
#             [--intermediate-template DIR] [--nthreads-anat N] [--force]]
#        nm_list_inputs.sh --cohort DIR [--out inputs.tsv]
#            [--t1-name NAME] [--dwi-name NAME]

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${NM_ROOT_DIR}/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

exec "${NM_SRC_DIR}/matrices/list_inputs.sh" "$@"
