#!/usr/bin/env bash
# m01_build_manifest.sh — scan a results/<id>/<timepoint>/ tree and emit a
# plain 3-column manifest (id, timepoint, dir) for the matrix builder
# (m02). Called by bin/nm_2_matrices.sh, or run
# directly for standalone/manual use.
#
# This is a convenience only. The manifest format is deliberately trivial —
# a headerless, tab-separated (id, timepoint, dir) file — so users whose
# processed output doesn't follow nm_pipeline's own results/<id>/<timepoint>/
# layout can hand-write or generate their own manifest in the same format
# and skip this script entirely. Nothing downstream cares how the manifest
# was produced.
#
# Usage: m01_build_manifest.sh [results_root] > manifest.tsv
#
#   results_root defaults to nm_pipeline's own results/ directory
#   (NM_RESULTS_DIR). Must contain exactly two levels of subdirectory:
#   <results_root>/<id>/<timepoint>/anat/maps_ukb_space/maps_UKB_*.nii.gz
#   (the layout src/lib/lib_paths.sh defines). The manifest's own `dir`
#   column still points at the TIMEPOINT root, not the maps subdirectory --
#   n02_zscore_volumes.sh needs sibling directories too (registration, t1).

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

nm_setup_env
nm_preflight --stages m01 --quiet || exit 1

results_root="${1:-${NM_RESULTS_DIR}}"

if [[ ! -d "${results_root}" ]]; then
  echo "m01_build_manifest.sh: no such directory '$(nm_rel "${results_root}")'" >&2
  exit 1
fi

for id_dir in "${results_root}"/*/; do
  [[ -d "${id_dir}" ]] || continue
  id=$(basename "${id_dir}")
  for tp_dir in "${id_dir}"*/; do
    [[ -d "${tp_dir}" ]] || continue
    # Only include directories that actually look processed (at minimum
    # have the SynthSeg CSF probability -- every subject gets one regardless
    # of which optional modalities were supplied).
    [[ -f "${tp_dir}${NM_SUBDIR_UKB}/maps_UKB_probCSF.nii.gz" ]] || continue
    timepoint=$(basename "${tp_dir}")
    printf '%s\t%s\t%s\n' "${id}" "${timepoint}" "${tp_dir%/}"
  done
done
