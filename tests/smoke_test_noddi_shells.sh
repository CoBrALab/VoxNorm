#!/usr/bin/env bash
# smoke_test_noddi_shells.sh — unit test for d05's automatic NODDI shell choice
# (nm_dwi_select_noddi_shells, src/lib/lib_dwi.sh): b0 plus the
# detected shell nearest each of NM_DWI_NODDI_SHELLS (UKB: 1000,2000).
# Feeds synthetic shells.txt files; fully self-checking, runs in under a
# second, needs only bash and awk -- nothing to submit.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source src/lib/lib_dwi.sh

tmp=$(mktemp -d)
trap 'rm -rf "${tmp}"' EXIT
fail=0

# check <name> <shells.txt content> <targets> <expected>
check() {
  local name=$1 content=$2 targets=$3 want=$4 got
  printf '%s\n' "${content}" > "${tmp}/shells.txt"
  got=$(nm_dwi_select_noddi_shells "${tmp}/shells.txt" "${targets}" 12 50 2> /dev/null)
  if [[ "${got}" == "${want}" ]]; then
    echo "PASS ${name}: ${got}"
  else
    echo "FAIL ${name}: got '${got}', want '${want}'"
    fail=1
  fi
}

check "b=500 under-sampled"        $'0 13\n500 6\n1000 48\n2000 60' 1000,2000 0,1000,2000
check "ds005123 HYDI"              $'0 3\n250 6\n1001 21\n2001 24\n3249 30\n5000 61' 1000,2000 0,1001,2001
check "UKB"                        $'0 5\n1000 50\n2000 50' 1000,2000 0,1000,2000
check "single shell"               $'0 7\n1000 64' 1000,2000 0,1000
check "nearest, not exact"         $'0 6\n700 30\n2500 30\n3000 30' 1000,2000 0,700,2500
check "too few directions"         $'0 6\n1000 6' 1000,2000 0

exit "${fail}"
