#!/usr/bin/env bash
# lib_dwi.sh — shared helpers for VoxNorm's DWI reconstruction stages (d01-d05).
#
# Not meant to be executed directly. Source it after lib_common.sh, once
# `set -uo pipefail` / `set -eE -o functrace` are already active in the caller:
#
#   source "${NM_LIB_DIR}/lib_dwi.sh"
#
# Design note — there is no readout-time derivation and no phase-encoding
# detection from scanner-specific sidecar fields: both are inputs (in BIDS
# mode, PhaseEncodingDirection and TotalReadoutTime, read by nm_bids.py).
# The two quantities are NOT equally dangerous, and VoxNorm treats them
# differently on purpose:
#
#   READOUT TIME — an argument with a default, and a wrong value is harmless
#   here. It exists only to rescale topup's displacement field into Hz, and
#   topup/applytopup/eddy all scale back and forth identically, so the error
#   cancels and the correction stays correct. FSL's own topup FAQ says to just
#   pick "some arbitrary but reasonable value (we use 0.05)" when the true one
#   is unavailable and the output only feeds eddy; MRtrix3's dwifslpreproc
#   defaults to 0.1 s on the same reasoning. What actually matters is the RATIO
#   between the two acqparams rows, which is why --readout-time-rev exists and
#   defaults to matching --readout-time rather than being guessed separately.
#   The one case where the true value is
#   critical is exporting topup_fieldcoef.nii.gz as an Hz fieldmap to other
#   software, which VoxNorm never does.
#
#   PHASE-ENCODING DIRECTION — mandatory, never defaulted, never inferred. It
#   does not cancel: on the synb0 route the sign of row 1 decides which way the
#   data is unwarped, and on the topup route the relative polarity of the two
#   rows is the entire basis for separating distortion from anatomy. Get it
#   wrong and the output is confidently, silently wrong.
#
# In flag mode the only JSON reading is nm_dwi_check_pe_json below, which
# warns and never decides.

# --- Phase encoding -------------------------------------------------------
#
# --pe-dir takes anatomical labels (AP, PA, LR, RL, SI, IS) rather than
# BIDS's i/i-/j/j-/k/k- axis codes -- more intuitive for a field that
# otherwise never touches BIDS conventions directly, and it's the vocabulary
# a scanner console/protocol sheet and a radiographer already use. The rule
# is "<from><to>": the label names the direction the phase encoding travels,
# e.g. PA = posterior-to-anterior, as in series names such as
# "Axial MB DTI PA".
#
# The label -> axis mapping below is FIXED, not derived from each image's
# own orientation (qform/sform) -- nm_dwi_pe_to_vector never reads a
# volume, it only maps a string to a string. This assumes a standard axial
# acquisition in the scanner's native RAS-like convention (true of every
# cohort VoxNorm has processed so far); an image reoriented or resampled
# before being handed to nm_0_dwi.sh could make LR/AP/etc mean
# something other than the table below expects for THAT file. i/i-/j/j-/k/k-
# are not accepted as a fallback -- pick the anatomical label that matches
# the acquisition, or open an issue if that assumption doesn't hold for your
# data.
#
#   Label  Axis  Vector      Label  Axis  Vector
#   PA     j     0  1  0     AP     j-    0 -1  0
#   LR     i     1  0  0     RL     i-   -1  0  0
#   IS     k     0  0  1     SI     k-    0  0 -1

# Maps VoxNorm's anatomical phase-encoding label to the 3-vector FSL's
# acqparams.txt wants in its first three columns.
#
# Usage: vec=$(nm_dwi_pe_to_vector AP)   # -> "0 -1 0"
nm_dwi_pe_to_vector() {
  local pe_dir=$1
  case "${pe_dir}" in
    PA) echo "0 1 0" ;;
    AP) echo "0 -1 0" ;;
    LR) echo "1 0 0" ;;
    RL) echo "-1 0 0" ;;
    IS) echo "0 0 1" ;;
    SI) echo "0 0 -1" ;;
    *)
      echo "Error: invalid phase-encoding direction '${pe_dir}'. Must be one of: AP PA LR RL SI IS" >&2
      return 1
      ;;
  esac
}

# Maps VoxNorm's anatomical phase-encoding label to the equivalent BIDS
# PhaseEncodingDirection axis code (i/i-/j/j-/k/k-) -- used to compare
# against a JSON sidecar's own BIDS-style fields in
# nm_dwi_check_pe_json below. nm_dwi_pe_from_bids is its inverse;
# this pair is the only place the two vocabularies are mapped.
#
# Usage: bids=$(nm_dwi_pe_to_bids AP)   # -> "j-"
nm_dwi_pe_to_bids() {
  local pe_dir=$1
  case "${pe_dir}" in
    PA) echo "j" ;;
    AP) echo "j-" ;;
    LR) echo "i" ;;
    RL) echo "i-" ;;
    IS) echo "k" ;;
    SI) echo "k-" ;;
    *)
      echo "Error: invalid phase-encoding direction '${pe_dir}'. Must be one of: AP PA LR RL SI IS" >&2
      return 1
      ;;
  esac
}

# Inverse of nm_dwi_pe_to_bids: a BIDS PhaseEncodingDirection code to
# VoxNorm's anatomical label. Used by --bids mode (src/lib/lib_bids.sh),
# which takes the direction from the sidecar.
#
# Usage: pe=$(nm_dwi_pe_from_bids j-)   # -> "AP"
nm_dwi_pe_from_bids() {
  local code=$1 pe
  for pe in PA AP LR RL IS SI; do
    if [[ "$(nm_dwi_pe_to_bids "${pe}")" == "${code}" ]]; then
      echo "${pe}"
      return 0
    fi
  done
  echo "Error: invalid BIDS PhaseEncodingDirection '${code}'. Must be one of: i i- j j- k k-" >&2
  return 1
}

# The anatomical opposite of a phase-encoding label (PA<->AP, LR<->RL,
# IS<->SI) -- used only as a suggestion when --pe-dir-rev is missing on the
# topup route (nm_0_dwi.sh); topup itself never assumes the
# reverse scan actually is the exact opposite, --pe-dir-rev is still read
# independently.
#
# Usage: opp=$(nm_dwi_pe_opposite PA)   # -> "AP"
nm_dwi_pe_opposite() {
  local pe_dir=$1
  case "${pe_dir}" in
    PA) echo "AP" ;;
    AP) echo "PA" ;;
    LR) echo "RL" ;;
    RL) echo "LR" ;;
    IS) echo "SI" ;;
    SI) echo "IS" ;;
    *)
      echo "Error: invalid phase-encoding direction '${pe_dir}'. Must be one of: AP PA LR RL SI IS" >&2
      return 1
      ;;
  esac
}

# Advisory cross-check of a user-supplied --pe-dir against a JSON sidecar.
# NEVER decides anything and never fails the run — it only warns, so that a
# typo'd --pe-dir has a chance of being noticed before an hour of eddy.
#
# Silent when the sidecar is absent, or says nothing about phase encoding
# (some Siemens XA30 exports give only "PhaseEncodingAxis": "j", with no
# polarity).
#
# Deliberately ignores dcm2niix's "BidsGuess" field, which can label both the
# PA and the AP series "dir-AP".
#
# Usage: nm_dwi_check_pe_json <json_or_empty> <pe-dir> <label>
nm_dwi_check_pe_json() {
  local json=$1 pe_dir=$2 label=$3
  local json_pe json_axis pe_bids

  [[ -z "${json}" || ! -f "${json}" ]] && return 0

  # The sidecar speaks BIDS codes; nm_dwi_pe_to_bids converts the
  # anatomical label to the same vocabulary so the comparison below still
  # works. Its own validation already ran (in nm_0_dwi.sh)
  # before this is ever called, so pe_dir is known-good here.
  pe_bids=$(nm_dwi_pe_to_bids "${pe_dir}") || return 0

  json_pe=$(grep -Po '"PhaseEncodingDirection"\s*:\s*"\K[^"]+' "${json}" 2>/dev/null || true)
  if [[ -n "${json_pe}" ]]; then
    if [[ "${json_pe}" != "${pe_bids}" ]]; then
      echo "WARNING: ${label}: --pe-dir '${pe_dir}' (${pe_bids}) disagrees with $(nm_rel "${json}")" >&2
      echo "WARNING: ${label}: which reports PhaseEncodingDirection '${json_pe}'. Proceeding with '${pe_dir}'." >&2
    fi
    return 0
  fi

  # No polarity available — check the axis only.
  json_axis=$(grep -Po '"PhaseEncodingAxis"\s*:\s*"\K[^"]+' "${json}" 2>/dev/null || true)
  if [[ -n "${json_axis}" && "${json_axis}" != "${pe_bids%-}" ]]; then
    echo "WARNING: ${label}: --pe-dir '${pe_dir}' (${pe_bids}) is on a different axis than $(nm_rel "${json}")" >&2
    echo "WARNING: ${label}: which reports PhaseEncodingAxis '${json_axis}'. Proceeding with '${pe_dir}'." >&2
  fi
  return 0
}

# --- b-value handling -----------------------------------------------------

# Index (0-based, for fslroi) of the first volume whose b-value is below the
# b0 threshold. Errors if the series contains no b0 at all.
#
# Volume 0 need not be a b0.
#
# Usage: idx=$(nm_dwi_first_b0 dwi.bval 50)
nm_dwi_first_b0() {
  local bval=$1 threshold=$2
  local idx

  idx=$(awk -v thr="${threshold}" '
    { for (i = 1; i <= NF; i++) if ($i + 0 < thr) { print i - 1; exit } }
  ' "${bval}")

  if [[ -z "${idx}" ]]; then
    echo "Error: no b0 volume found in $(nm_rel "${bval}") (no b-value below ${threshold})" >&2
    return 1
  fi
  echo "${idx}"
}

# Groups the b-values into shells and prints "<nominal_b> <count>" per shell,
# ascending. Nominal b is the rounded mean of the group's members, so a shell
# acquired as 995/1000/1005 reports as 1000.
#
# Greedy single pass over the sorted unique b-values: a value joins the
# current shell if it is within <tolerance> of that shell's first member,
# otherwise it opens a new one (the UKB pipeline's +/-100 notion of a shell).
#
# Usage: nm_dwi_detect_shells dwi.bval 100
nm_dwi_detect_shells() {
  local bval=$1 tolerance=$2

  tr -s '[:space:]' '\n' < "${bval}" | grep -v '^$' | sort -g | awk -v tol="${tolerance}" '
    NR == 1 { anchor = $1; sum = $1; n = 1; next }
    {
      if ($1 - anchor <= tol) { sum += $1; n++ }
      else {
        printf "%d %d\n", int(sum / n + 0.5), n
        anchor = $1; sum = $1; n = 1
      }
    }
    END { if (n > 0) printf "%d %d\n", int(sum / n + 0.5), n }
  '
}

# Chooses the NODDI shells from a shells.txt ("<nominal_b> <n_directions>"
# per line, ascending, as nm_dwi_detect_shells writes it): every b0
# shell, plus, for each target b-value, the detected shell nearest to it among
# those with at least <min_dirs> directions -- the same nearest-shell rule d04
# uses for DTI. Prints the chosen nominal b-values, comma-separated and
# ascending, on stdout; notes on what was substituted or left out go to
# stderr. Single-shell data maps every target to that one shell.
#
# Usage: shells=$(nm_dwi_select_noddi_shells shells.txt "1000,2000" 12 50)
nm_dwi_select_noddi_shells() {
  local shells_txt=$1 targets=$2 min_dirs=$3 b0_threshold=$4

  awk -v targets="${targets}" -v min="${min_dirs}" -v thr="${b0_threshold}" '
    NF >= 2 { n++; b[n] = $1; dirs[n] = $2 }
    END {
      nt = split(targets, t, ",")
      for (j = 1; j <= nt; j++) {
        best = ""; sel = ""
        for (i = 1; i <= n; i++) {
          if (b[i] + 0 < thr || dirs[i] + 0 < min) continue
          d = b[i] - t[j]; if (d < 0) d = -d
          if (best == "" || d < best) { best = d; sel = i }
        }
        if (sel == "") continue
        if (b[sel] + 0 != t[j] + 0)
          printf "Note: requested NODDI shell b=%s; nearest acquired shell is b=%s\n", t[j], b[sel] > "/dev/stderr"
        used[sel] = 1
      }
      out = ""
      for (i = 1; i <= n; i++) {
        if (b[i] + 0 < thr || used[i]) { out = (out == "" ? b[i] : out "," b[i]); continue }
        if (dirs[i] + 0 < min)
          printf "Leaving out shell b=%s (%s directions < %s)\n", b[i], dirs[i], min > "/dev/stderr"
        else
          printf "Leaving out shell b=%s (not the nearest to any of %s)\n", b[i], targets > "/dev/stderr"
      }
      print out
    }
  ' "${shells_txt}"
}

# Comma-separated volume indices whose b-value falls within <tolerance> of any
# shell in <shell_list> (a comma-separated list of nominal b-values), ready to
# hand to `fslselectvols --vols=`.
#
# d04 and d05 both select volumes this way.
#
# Usage: vols=$(nm_dwi_vol_indices dwi.bval "0,1000" 100)
nm_dwi_vol_indices() {
  local bval=$1 shell_list=$2 tolerance=$3
  local vols

  vols=$(awk -v shells="${shell_list}" -v tol="${tolerance}" '
    BEGIN { n_shells = split(shells, s, ",") }
    {
      for (i = 1; i <= NF; i++)
        for (j = 1; j <= n_shells; j++) {
          d = $i - s[j]
          if (d < 0) d = -d
          if (d <= tol) { out = (out == "" ? i - 1 : out "," (i - 1)); break }
        }
    }
    END { print out }
  ' "${bval}")

  if [[ -z "${vols}" ]]; then
    echo "Error: no volumes in $(nm_rel "${bval}") match shells '${shell_list}' (tolerance ${tolerance})" >&2
    return 1
  fi
  echo "${vols}"
}

# Writes the <vols>-subset of a bval file and a bvec file to <out>.bval /
# <out>.bvec, so dtifit/AMICO get gradient tables matching the subsetted
# NIfTI that fslselectvols produced from the same index list.
#
# bvec is the FSL 3-rows-by-N-columns layout; both files are subset by column.
#
# Usage: nm_dwi_subset_gradients dwi.bval rotated.bvec "0,5,9" /tmp/for_dti
nm_dwi_subset_gradients() {
  local bval=$1 bvec=$2 vols=$3 out=$4

  awk -v vols="${vols}" '
    BEGIN { n = split(vols, v, ","); for (i = 1; i <= n; i++) keep[v[i] + 1] = 1 }
    {
      sep = ""
      for (i = 1; i <= NF; i++) if (i in keep) { printf "%s%s", sep, $i; sep = " " }
      printf "\n"
    }
  ' "${bval}" > "${out}.bval"

  awk -v vols="${vols}" '
    BEGIN { n = split(vols, v, ","); for (i = 1; i <= n; i++) keep[v[i] + 1] = 1 }
    {
      sep = ""
      for (i = 1; i <= NF; i++) if (i in keep) { printf "%s%s", sep, $i; sep = " " }
      printf "\n"
    }
  ' "${bvec}" > "${out}.bvec"
}

# --- Misc -----------------------------------------------------------------

# Renders qc/dwi/<kind>.png -- one row per marker, via dwi_render_qc.py --
# over d03's fitting mask, or the mask given with --mask=. Called at the end
# of d04 (kind "dti") and d05 ("noddi"), only once their maps exist, and of
# d02 on the synb0 route ("field", over d02's eddy mask).
#
# Non-fatal by design, like d03's eddy_quad: a QC picture that failed to render
# is not a reason to throw away a good fit. A failure is a WARNING here and a
# WARN row from nm_qc_checks_d04/d05 (lib_qc.sh). Renders to a temporary
# name and renames, so a crash never leaves a truncated PNG behind.
#
# Activates the DWI venv (matplotlib), so call it last in a stage.
#
# Usage: nm_dwi_qc_montage <tp_root> <dti|noddi|field> [--mask=<mask>] <MARKER=map.nii.gz> [...]
nm_dwi_qc_montage() {
  local root=$1 kind=$2
  local mask="${NM_D_EDDY}/b0_brain_mask.nii.gz"
  shift 2
  if [[ "${1:-}" == --mask=* ]]; then
    mask=${1#--mask=}
    shift
  fi
  local out="${NM_D_QC_DWI}/${kind}.png"
  local partial="${out%.png}.partial.png"
  local tp id title
  # <tp_root> is <OUT>/<ID>/<TIMEPOINT> (lib_paths.sh), so the title needs no
  # extra arguments.
  tp=$(basename "${root}")
  id=$(basename "$(dirname "${root}")")
  title="${id} / ${tp} -- ${kind^^}"

  rm -f "${out}" "${partial}"
  echo "QC montage: ${out}"
  if nm_activate_venv dwi \
    && "${NM_PYTHON}" "${NM_SRC_DIR}/dwi/dwi_render_qc.py" \
      --out "${partial}" \
      --mask "${mask}" \
      --title "${title}" \
      "$@"; then
    mv -f "${partial}" "${out}"
  else
    rm -f "${partial}"
    echo "WARNING: could not render ${out}; continuing without it" >&2
    echo "  (recorded as a WARN row in ${NM_SUBDIR_QC_DWI}/checks.tsv)" >&2
  fi
}

# The path FSL should read for one image input, without copying it into the
# output tree: a link to a .nii/.nii.gz input inside <tmpdir> (nm_fsl_input
# in lib_common.sh says why); anything else is an error (VoxNorm is
# NIfTI only).
#
# Usage: img=$(nm_dwi_nifti_input dwi.nii.gz "${tmpdir}" dwi)
nm_dwi_nifti_input() {
  local input=$1 tmpdir=$2 label=$3
  case "${input}" in
    *.nii.gz|*.nii)
      if [[ ! -f "${input}" ]]; then
        echo "Error: --${label} file not found: $(nm_rel "${input}")" >&2
        return 1
      fi
      # A link in the tmpdir, not the input's own path: see nm_fsl_input.
      nm_fsl_input "${input}" "${tmpdir}" "input_${label}"
      ;;
    *)
      echo "Error: --${label} has invalid file '$(nm_rel "${input}")'. Must be .nii or .nii.gz" >&2
      return 1
      ;;
  esac
}

# Makes <dest> a link to <src> (absolute target), replacing whatever <dest>
# was. For inputs the output tree refers to under a fixed name (dwi.bval,
# ...) without holding a copy. The rm comes first so nothing ever writes
# THROUGH an old link into an input.
#
# Usage: nm_link_input /data/sub01/dwi.bval "${dwidir}/dwi.bval"
nm_link_input() {
  rm -f -- "$2"
  ln -s -- "$(realpath -- "$1")" "$2"
}

# Copies one image input to .nii.gz at <dest>, accepting .nii or .nii.gz.
#
# Usage: nm_dwi_to_nifti input.nii /path/to/dwi.nii.gz dwi
nm_dwi_to_nifti() {
  local input=$1 dest=$2 label=$3

  if [[ ! -f "${input}" ]]; then
    echo "Error: --${label} file not found: $(nm_rel "${input}")" >&2
    return 1
  fi

  case "${input}" in
    *.nii.gz)
      cp -f "${input}" "${dest}"
      ;;
    *.nii)
      gzip -c "${input}" > "${dest}"
      ;;
    *)
      echo "Error: --${label} has invalid file '$(nm_rel "${input}")'. Must be .nii or .nii.gz" >&2
      return 1
      ;;
  esac
}
