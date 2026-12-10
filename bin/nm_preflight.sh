#!/usr/bin/env bash
# nm_preflight.sh — CLI wrapper around nm_preflight() (src/lib/lib_preflight.sh).
#
# Checks that every required tool and data file for the requested stages is
# present, then reports ALL problems at once with a next step keyed to the
# detected environment (modules / container / manual).
#
# Usage:
#   nm_preflight.sh [--stages a01,a02,d03|--all] [--versions] [--tsv] [--quiet]
#
#   --stages LIST   only check what these stages need (default: --all)
#   --all           check everything in the manifest
#   --versions      also print the resolved version of each tool
#   --tsv           machine-readable output (implies --versions)
#   --quiet         print nothing on success
#
# Exit status: 0 everything present, 1 something required is missing.
#
# Inside a script that already sources nm_config.sh, call the function
# directly instead:  nm_preflight --stages a01,a02,a03 --quiet

set -uo pipefail

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=/dev/null
source "${NM_ROOT_DIR}/nm_config.sh"

# --help needs no environment: answer it before module loading prints anything.
for _arg in "$@"; do
  if [[ "${_arg}" == "-h" || "${_arg}" == "--help" ]]; then
    nm_preflight --help
    exit $?
  fi
done

nm_setup_env || exit 1
nm_preflight "$@"
