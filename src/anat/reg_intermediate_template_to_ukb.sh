#!/usr/bin/env bash
# reg_intermediate_template_to_ukb.sh — one-time registration of a
# user-supplied intermediate template's T1 to the UKB T1 template.
#
# The counterpart of a03_register_multispectral.sh, with the template in the
# place of a subject. T1 only: the template has no FA of its own. Its FA is the
# UKB FA brought into template space AFTER this registration (see
# nm_build_intermediate_template in src/lib/lib_intermediate_template.sh).
#
# Greedy (nm_greedy_register, src/lib/lib_common.sh), as in a03 but with NCC
# radius 2x2x2 (docs/explanation/registration-method.md).
#
# Unnumbered (not pNN_*.sh): it runs once per template, not once per subject.
# Not meant to be run by hand -- called from nm_build_intermediate_template.
#
# Usage: reg_intermediate_template_to_ukb.sh <t1.nii.gz> <mask.nii.gz|""> <out_prefix>
#   <mask.nii.gz> is the template's brain mask, or "" to register without a
#   moving mask (the UKB mask is always the fixed mask).
#
# Outputs (written at <out_prefix>*):
#   <out_prefix>0GenericAffine.mat     - affine transform to UKB
#   <out_prefix>1Warp.nii.gz           - nonlinear forward warp
#   <out_prefix>1InverseWarp.nii.gz    - nonlinear inverse warp

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

t1=$1
mask=$2
out_prefix=$3

nm_setup_env

nm_greedy_register "${out_prefix}" 2x2x2 "${NM_UKB_MASK}" "${mask}" \
  1 "${NM_UKB_T1}" "${t1}"
