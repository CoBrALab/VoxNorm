#!/usr/bin/env bash
# d01_prepare_dwi.sh — normalize raw DWI inputs and build everything topup/eddy
# need before any field estimation happens.
#
# Usage:
#   d01_prepare_dwi.sh <outdir> <dwi> <bval> <bvec> <pe_dir> <readout_time> <route> \
#                      [<dwi_rev> <bval_rev> <bvec_rev> <pe_dir_rev> <readout_time_rev>]
#
# <route> is "topup" or "synb0" and is decided by nm_0_dwi.sh.
# The reverse-scan arguments are required when and only when route == topup.
# An empty <bval_rev> and <bvec_rev> mean the reverse scan is b0-only (a
# spin-echo fieldmap): its first volume is the reverse b0.
#
# The inputs are read where they are, never copied into the output tree.
#
# Outputs, per src/lib/lib_paths.sh:
#   dwi/dwi.bval, dwi.bvec          - links to the main series' gradient tables
#   dwi/dwi_pad.nii.gz              - main series with an even slice count: a
#                                          padded image, or (already even) a link to
#                                          a .nii.gz input / the .nii.gz copy of
#                                          a .nii one
#   dwi/dwi_rev.bval, dwi_rev.bvec, dwi_rev_pad.nii.gz
#                                        - the same for the reverse series (topup route
#                                          only; no .bval/.bvec for a b0-only one)
#   dwi/shells.txt                  - "<nominal_b> <n_directions>" per shell
#   dwi/topup/b0_main.nii.gz        - first b0 of the main series
#   dwi/topup/b0_pair.nii.gz        - main+reverse b0 pair (topup route only)
#   dwi/topup/acqparams.txt         - 2 rows, FSL format
#   dwi/topup/index.txt             - one row per main volume, all "1"
#
# If neither series has a b0, this stage stops early (WARN QC row, exit 0,
# nothing past dwi_pad.nii.gz written) -- topup/eddy have nothing to
# estimate a field from. See the "Extract b0s" section below.

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
source "${NM_LIB_DIR}/lib_dwi.sh"
nm_install_failure_trap

outdir=$1
dwi=$2
bval=$3
bvec=$4
pe_dir=$5
readout_time=$6
route=$7
dwi_rev=${8:-}
bval_rev=${9:-}
bvec_rev=${10:-}
pe_dir_rev=${11:-}
readout_time_rev=${12:-}
nm_subject_paths "${outdir}" --create dwi
dwidir="${NM_D_DWI}"
topupdir="${NM_D_TOPUP}"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env
# --- Read the inputs in place ----------------------------------------------
#
# NIfTI images are read where they are, and
# the gradient tables are linked under the fixed names later stages read.

dwi_img=$(nm_dwi_nifti_input "${dwi}" "${tmpdir}" dwi)
nm_link_input "${bval}" "${dwidir}/dwi.bval"
nm_link_input "${bvec}" "${dwidir}/dwi.bvec"

if [[ "${route}" == "topup" ]]; then
  dwi_rev_img=$(nm_dwi_nifti_input "${dwi_rev}" "${tmpdir}" dwi-rev)
  if [[ -n "${bval_rev}" ]]; then
    nm_link_input "${bval_rev}" "${dwidir}/dwi_rev.bval"
    nm_link_input "${bvec_rev}" "${dwidir}/dwi_rev.bvec"
  else
    # Drop links a run with a gradient table may have left.
    rm -f -- "${dwidir}/dwi_rev.bval" "${dwidir}/dwi_rev.bvec"
  fi
fi

# --- Check the gradient table actually describes the image -----------------
n_vol=$(fslval "${dwi_img}" dim4 | tr -d '[:space:]')
n_bval=$(awk '{ n += NF } END { print n + 0 }' "${dwidir}/dwi.bval")
n_bvec=$(awk 'NR == 1 { print NF; exit }' "${dwidir}/dwi.bvec")
n_bvec_rows=$(awk 'NF > 0 { n++ } END { print n + 0 }' "${dwidir}/dwi.bvec")

# shellcheck disable=SC2055  # n_bval and n_bvec are distinct counts; both must match n_vol
if [[ "${n_vol}" != "${n_bval}" || "${n_vol}" != "${n_bvec}" ]]; then
  echo "Error: volume/gradient count mismatch for ${dwi}" >&2
  echo "  image volumes (dim4): ${n_vol}" >&2
  echo "  b-values  ($(nm_rel "${dwidir}/dwi.bval")): ${n_bval}" >&2
  echo "  b-vectors ($(nm_rel "${dwidir}/dwi.bvec")): ${n_bvec}" >&2
  exit 1
fi
if ((n_bvec_rows != 3)); then
  echo "Error: $(nm_rel "${dwidir}/dwi.bvec") has ${n_bvec_rows} rows, expected 3 (FSL layout: x, y, z)" >&2
  exit 1
fi

nm_msg "DWI: ${n_vol} volumes, gradient table checks out"

# --- Detect shells ---------------------------------------------------------

nm_dwi_detect_shells "${dwidir}/dwi.bval" "${NM_DWI_SHELL_TOLERANCE}" > "${dwidir}/shells.txt"
mapfile -t shell_lines < <(sed 's/^/  b=/' "${dwidir}/shells.txt")
nm_msg "Detected shells (nominal b, n directions):" "${shell_lines[@]}"

# --- Pad to an even slice count if needed ----------------------------------
#
# Without padding, <output> is never a copy of the input: a link to a .nii.gz
# input, or (an uncompressed .nii) its gzipped form, since later stages read
# <output> as .nii.gz.
pad_if_odd() {
  local input=$1 output=$2
  local dim3
  rm -f -- "${output}"   # never write through a link left by an earlier run
  dim3=$(fslval "${input}" dim3 | tr -d '[:space:]')
  if ((dim3 % 2 != 0)); then
    echo "Padding one slice (odd slice count ${dim3}): ${input}"
    fslroi "${input}" "${output}" 0 -1 0 -1 -1 $((dim3 + 1))
  else
    echo "No padding needed (even slice count ${dim3}): ${input}"
    if [[ "${input}" == *.nii.gz ]]; then
      nm_link_input "${input}" "${output}"
    else
      gzip -c -- "${input}" > "${output}"
    fi
  fi
}

pad_if_odd "${dwi_img}" "${dwidir}/dwi_pad.nii.gz"
if [[ "${route}" == "topup" ]]; then
  pad_if_odd "${dwi_rev_img}" "${dwidir}/dwi_rev_pad.nii.gz"
fi

# --- Extract b0s -----------------------------------------------------------

if ! b0_idx=$(nm_dwi_first_b0 "${dwidir}/dwi.bval" "${NM_DWI_B0_THRESHOLD}"); then
  nm_warn "WARNING: no b0 volume in the main series ($(nm_rel "${dwidir}/dwi.bval")) -- topup/eddy" \
    "  need at least one to estimate the field. Nothing further can be done for" \
    "  this subject+timepoint without a b0 in the acquisition." \
    "  (recorded as a WARN QC row by nm_qc_checks_d01, lib_qc.sh)"
  exit 0
fi
echo "First b0 of the main series: volume ${b0_idx}"
fslroi "${dwidir}/dwi_pad.nii.gz" "${topupdir}/b0_main.nii.gz" "${b0_idx}" 1

if [[ "${route}" == "topup" && -z "${bval_rev}" ]]; then
  echo "Reverse series is b0-only (no gradient table): volume 0 is its b0"
  fslroi "${dwidir}/dwi_rev_pad.nii.gz" "${tmpdir}/b0_rev.nii.gz" 0 1
  fslmerge -t "${topupdir}/b0_pair.nii.gz" "${topupdir}/b0_main.nii.gz" "${tmpdir}/b0_rev.nii.gz"
elif [[ "${route}" == "topup" ]]; then
  if ! b0_idx_rev=$(nm_dwi_first_b0 "${dwidir}/dwi_rev.bval" "${NM_DWI_B0_THRESHOLD}"); then
    nm_warn "WARNING: no b0 volume in the reverse series ($(nm_rel "${dwidir}/dwi_rev.bval")) -- topup" \
      "  needs one from each series to form its b0 pair. Nothing further can be done" \
      "  for this subject+timepoint without a b0 in the reverse acquisition." \
      "  (recorded as a WARN QC row by nm_qc_checks_d01, lib_qc.sh)"
    exit 0
  fi
  echo "First b0 of the reverse series: volume ${b0_idx_rev}"
  fslroi "${dwidir}/dwi_rev_pad.nii.gz" "${tmpdir}/b0_rev.nii.gz" "${b0_idx_rev}" 1
  fslmerge -t "${topupdir}/b0_pair.nii.gz" "${topupdir}/b0_main.nii.gz" "${tmpdir}/b0_rev.nii.gz"
fi

# --- acqparams.txt ---------------------------------------------------------
#
# Row 1 is always the main series. Row 2 differs by route:
#   topup - the reverse series, with its own direction and readout time
#   synb0 - Synb0-DisCo's synthetic undistorted b0: same direction as the
#           main series, readout time 0 (infinite bandwidth, no distortion).
#           The port builds these two rows itself from row 1 (d02_estimate_fieldmap.mjs),
#           and eddy reads row 1 only (index.txt).
pe_vec=$(nm_dwi_pe_to_vector "${pe_dir}")
if [[ "${route}" == "topup" ]]; then
  pe_vec_rev=$(nm_dwi_pe_to_vector "${pe_dir_rev}")
  printf '%s %s\n' "${pe_vec}" "${readout_time}" > "${topupdir}/acqparams.txt"
  printf '%s %s\n' "${pe_vec_rev}" "${readout_time_rev}" >> "${topupdir}/acqparams.txt"
else
  printf '%s %s\n' "${pe_vec}" "${readout_time}" > "${topupdir}/acqparams.txt"
  printf '%s %s\n' "${pe_vec}" "0" >> "${topupdir}/acqparams.txt"
fi

echo "acqparams.txt:"
sed 's/^/  /' "${topupdir}/acqparams.txt"

# --- index.txt -------------------------------------------------------------
awk -v n="${n_vol}" 'BEGIN { for (i = 0; i < n; i++) print 1 }' > "${topupdir}/index.txt"
