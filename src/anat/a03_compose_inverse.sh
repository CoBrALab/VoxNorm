#!/usr/bin/env bash
# a03_compose_inverse.sh — compose the UKB -> subject T1 inverse transform of
# a session registered through an intermediate template into one
# displacement field.
#
# Usage: a03_compose_inverse.sh <tp_root>
#
# Called by a03_register_multispectral.sh at the end of its
# intermediate-template branch. Run it alone on a session that a03 finished
# before this script existed: it reads only a03's files already on disk and
# the template recorded in intermediate_template.json, and does not register
# anything again.
#
# a03's intermediate branch composes the forward mapping (subject ->
# intermediate -> UKB) into one field, T1_NLregUKBB_1Warp.nii.gz, with an
# identity T1_NLregUKBB_0GenericAffine.mat. This script writes the matching
# inverse under the name the direct branch uses,
# T1_NLregUKBB_1InverseWarp.nii.gz, so both branches leave the same files and
# a consumer applies "-t [T1_NLregUKBB_0GenericAffine.mat,1]
# -t T1_NLregUKBB_1InverseWarp.nii.gz" either way.
#
# The field is on the subject's own 1 mm T1 grid (anat/t1/t1_norm.nii.gz), so
# any consumer can resample onto that grid or a coarser one. float32 (--float):
# about 140 MB a session; float64 would double it for no useful precision.
#
# Direct-branch sessions already have the file from Greedy: no-op. A session
# that already has it is a no-op too, unless --force.

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

_force="off"
if [[ "${1:-}" == "--force" ]]; then
  _force="on"
  shift
fi
if (($# != 1)); then
  echo "Usage: a03_compose_inverse.sh [--force] <tp_root>" >&2
  exit 1
fi
outdir=$1
nm_subject_paths "${outdir}"

reg="${NM_D_REG}"
t1="${NM_D_T1}/t1_norm.nii.gz"
inverse="${reg}/T1_NLregUKBB_1InverseWarp.nii.gz"

if [[ "${_force}" != "on" && -f "${inverse}" ]]; then
  exit 0
fi

tpl_dir=$(nm_intermediate_template_read_pointer "${reg}")
if [[ -z "${tpl_dir}" ]]; then
  # Direct branch: Greedy writes the inverse itself.
  echo "Error: $(nm_rel "${inverse}") is missing and the session was not registered" >&2
  echo "  through an intermediate template (no intermediate_template.json): rerun a03." >&2
  exit 1
fi

nm_setup_env

tpl_name=$(nm_intermediate_template_json_get "${tpl_dir}/template_description.json" Name)
tpl_lin=$(nm_intermediate_template_file "${tpl_dir}" "${tpl_name}" lin)
tpl_inv=$(nm_intermediate_template_file "${tpl_dir}" "${tpl_name}" inv_nlin)
for f in "${t1}" "${reg}/T1_NLregIntermediate_0GenericAffine.mat" \
         "${reg}/T1_NLregIntermediate_1InverseWarp.nii.gz" "${tpl_lin}" "${tpl_inv}"; do
  if [[ ! -f "${f}" ]]; then
    echo "Error: missing $(nm_rel "${f}")" >&2
    exit 1
  fi
done

# a03's forward list read backwards with every element inverted. ANTs applies
# -t entries right to left: template inverse warp, inverse template affine,
# subject inverse warp, inverse subject affine. Written under a temporary name
# and renamed, so an interrupted run never leaves a partial field that the
# "already exists" check above would accept.
tmp="${reg}/.T1_NLregUKBB_1InverseWarp.part.nii.gz"
antsApplyTransforms -d 3 -r "${t1}" \
  -t "[${reg}/T1_NLregIntermediate_0GenericAffine.mat,1]" \
  -t "${reg}/T1_NLregIntermediate_1InverseWarp.nii.gz" \
  -t "[${tpl_lin},1]" \
  -t "${tpl_inv}" \
  -o "[${tmp},1]" --float
mv -f "${tmp}" "${inverse}"
