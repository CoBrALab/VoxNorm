#!/usr/bin/env bash
# nm_prep_intermediate_template.sh — one-time build of an intermediate
# template directory from a user-supplied T1 template.
#
# Run this ONCE per template, before nm_1_anat.sh. Step 1 then takes only the directory:
#   --intermediate-template <out>/tpl-<name>
# Step 1 never builds a template; it only reads this script's output.
#
# What it does: registers the T1 template to the UKB T1 template with Greedy
# (affine + deformable), then brings the UKB FA -- and the UKB brain mask, unless --mask is
# given -- into template space. Inputs and outputs are NIfTI. See
# src/lib/lib_intermediate_template.sh for the layout and the details.
#
# Usage:
#   nm_prep_intermediate_template.sh --t1 <path> --out <dir> \
#     [--name <label>] [--mask <path>] [--force]
#
# --t1 and --mask accept .nii or .nii.gz. --name defaults to the --t1
# basename with only letters and digits kept.
#
# Safe to re-run: a no-op when the directory was already built from the same
# --t1/--mask (compared by sha256). A different --t1/--mask under the same
# name stops with an error unless --force. flock-guarded against two prep
# runs on the same directory.

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${NM_ROOT_DIR}/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

print_help() {
  cat <<'EOF'
Builds an intermediate template directory, once, from a T1 template: registers
it to the UK Biobank template and brings the UKB FA (and mask) into its space.

Usage: nm_prep_intermediate_template.sh --t1 F --out DIR [--name LABEL]
         [--mask F] [--force]

Inputs:
  --t1 F             the template's T1 (.nii or .nii.gz)
  --mask F           optional brain mask on the T1's grid
                     (default: the UKB mask brought into template space)

Outputs:
  --out DIR          writes DIR/tpl-<LABEL>/ ; pass that directory to step 1
                     as --intermediate-template
  --name LABEL       letters and digits (default: from the --t1 file name)

Options: --force (rebuild even if already built)

Full reference: docs/reference/cli/nm_prep_intermediate_template.md
EOF
}

_t1="" _out="" _name="" _mask="" _force="off"

while (($#)); do
  case "$1" in
    --t1) _t1=$2; shift 2 ;;
    --out) _out=$2; shift 2 ;;
    --name) _name=$2; shift 2 ;;
    --mask) _mask=$2; shift 2 ;;
    --force) _force="on"; shift ;;
    -h|--help) print_help; exit 0 ;;
    *) echo "FATAL ERROR: unrecognized argument '$1'" >&2; print_help; exit 1 ;;
  esac
done

if [[ -z "${_t1}" && -z "${_out}" && -z "${_name}" && -z "${_mask}" ]]; then
  print_help
  exit 1
fi

missing_args=()
[[ -z "${_t1}" ]] && missing_args+=("--t1")
[[ -z "${_out}" ]] && missing_args+=("--out")
if ((${#missing_args[@]} > 0)); then
  echo "Error: missing required arguments: $(IFS=' '; echo "${missing_args[*]}")" >&2
  print_help
  exit 1
fi

[[ -z "${_name}" ]] && _name=$(nm_intermediate_template_label "${_t1}")
if [[ ! "${_name}" =~ ^[A-Za-z0-9]+$ ]]; then
  echo "Error: --name '${_name}' must contain only letters and digits (it becomes the BIDS label tpl-<name>)" >&2
  exit 1
fi

for _f in "${_t1}" ${_mask:+"${_mask}"}; do
  case "${_f}" in
    *.nii|*.nii.gz) ;;
    *) echo "Error: '$(nm_rel "${_f}")' must be .nii or .nii.gz" >&2; exit 1 ;;
  esac
  if [[ ! -r "${_f}" ]]; then
    echo "Error: '$(nm_rel "${_f}")' does not exist or is not readable" >&2
    exit 1
  fi
done

nm_setup_env
# Fail fast if a required tool/template is missing, rather than dying
# partway through an hour-long registration.
nm_preflight --stages prep_it --quiet || exit 1

mkdir -p "${_out}"
tpl_dir="$(cd "${_out}" && pwd -P)/tpl-${_name}"
# Registration output goes to the log only (see nm_run_logged,
# lib_common.sh). The --force clear-out skips logs/, so earlier attempts'
# logs stay in place.
log="${tpl_dir}/${NM_SUBDIR_LOGS}/build.log"
echo "Log: $(nm_rel "${log}")"
nm_run_logged "${log}" nm_build_intermediate_template \
  "${_t1}" "${tpl_dir}" "${_name}" "${_mask}" "${_force}"
echo ""
echo "Done: $(nm_rel "${tpl_dir}")"
echo "Check $(nm_rel "${tpl_dir}/qc/qc_template_build_report.txt") before processing a cohort."
echo ""
echo "Pass this to every nm_1_anat.sh"
echo "invocation that should use this template:"
echo "  --intermediate-template $(nm_rel "${tpl_dir}")"
