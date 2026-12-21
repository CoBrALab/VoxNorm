#!/usr/bin/env bash
# lib_qc.sh — quality checks. Do the values look sane?
#
# Not meant to be executed. Sourced at the end of nm_config.sh.
#
# ---------------------------------------------------------------------------
# THIS FILE NEVER BLOCKS A RUN
# ---------------------------------------------------------------------------
#
# There are two distinct mechanisms and conflating them is the mistake this
# design exists to avoid:
#
#                  output gate                     quality check
#   asks           did the stage produce files?    do the values look sane?
#   blocks?        YES                             NEVER
#   runs           before nm_mark_stage_done  after it
#   lives in       nm_require_outputs         here
#                  (lib_common.sh)
#
# A stage that silently produced nothing is a BUG -- marking it done would
# poison every later resume. A brain volume of 900 cc is a QUALITY concern:
# maybe the subject really is atrophic. The first must stop the run; the second
# must never do more than write a line in a report.
#
# Every call site therefore ends in `|| true`, and stage_end removes the ERR
# trap on entry and reinstalls it on exit -- otherwise `set -eE -o functrace`
# prints a stack trace for every intentionally-failing probe.
#
# ---------------------------------------------------------------------------
# THRESHOLDS COME FROM A SMALL SAMPLE
# ---------------------------------------------------------------------------
#
# Every threshold in nm_config.sh was calibrated on a small sample (187
# step-1 sessions, far fewer with DWI; the config header has the counts). They
# are CATASTROPHE DETECTORS, not normative ranges. A PASS means "this does not look
# like a failed registration", never "this brain is normal". The report footer
# says so, and it must keep saying so.
#
# ---------------------------------------------------------------------------
# Primitives — thin wrappers over src/lib/nm_imgstat.py (NIfTI, ITK affines).
# Each prints one number and returns non-zero when it cannot.
# ---------------------------------------------------------------------------

nm_qc__imgstat() {
  "${NM_NM_VENV}/bin/python" -I "${NM_LIB_DIR}/nm_imgstat.py" "$@" 2>/dev/null
}

nm_qc_volume_cc() { nm_qc__imgstat volume_cc "$1"; }

# Dice overlap of two binary masks on the same grid.
nm_qc_dice() {
  [[ -f "$1" && -f "$2" ]] || return 1
  nm_qc__imgstat dice "$1" "$2"
}

# One statistic. mask is optional; when given, restricted to mask > 0.5.
# Usage: nm_qc_stat <file> <-mean|-stddev|-min|-max|-sum|-median> [mask]
nm_qc_stat() {
  local f=$1 what=$2 mask=${3:-}
  [[ -f "${f}" ]] || return 1
  if [[ -n "${mask}" && -f "${mask}" ]]; then
    nm_qc__imgstat stat "${f}" "${what#-}" "${mask}"
  else
    nm_qc__imgstat stat "${f}" "${what#-}"
  fi
}

# True when a value is a finite number (not empty, nan, inf).
nm_qc_finite() {
  local v=$1
  [[ -z "${v}" ]] && return 1
  awk -v x="${v}" 'BEGIN{ if (x+0 != x) exit 1; if (x ~ /[nN][aA][nN]|[iI][nN][fF]/) exit 1; exit 0 }' <<< "" 2>/dev/null
}

# Inclusive range test on floats.
nm_qc_in_range() {
  local v=$1 lo=$2 hi=$3
  nm_qc_finite "${v}" || return 1
  awk -v x="${v}" -v l="${lo}" -v h="${hi}" 'BEGIN{ exit !(x >= l && x <= h) }'
}

# Determinant of an ITK affine (.mat/.txt), fixed -> moving as ANTs writes it.
nm_qc_affine_det() {
  [[ -f "$1" ]] || return 1
  nm_qc__imgstat det "$1"
}

# One numeric field out of a JSON file. Reuses the grep -Po idiom at
# lib_dwi.sh:91 -- which is why GNU grep with PCRE is a hard dependency.
nm_qc_json_num() {
  local f=$1 key=$2
  [[ -f "${f}" ]] || return 1
  # sed -n '1p' + `|| true`, not head -1 -- avoids both a SIGPIPE-under-
  # pipefail abort and an abort when the key is simply absent (grep exits 1
  # with no match -- expected whenever eddy_quad didn't run, which d03
  # already tolerates by design, see nm_dependencies.sh). See
  # nm_dependencies.sh's probe functions' header comment for the full
  # SIGPIPE mechanism.
  grep -Po "\"${key}\"\s*:\s*\K[-0-9.eE+]+" "${f}" 2>/dev/null | sed -n '1p' || true
}

# ---------------------------------------------------------------------------
# Record API
# ---------------------------------------------------------------------------
#
# Checks append to <outdir>/logs/.state/qc_<tag>.tsv, which is APPEND-ONLY
# and PERSISTS ACROSS RESUMES. That is deliberate: a resumed run must produce
# a report covering all stages, not just the handful it re-ran. Duplicates
# are resolved at report time by (stage, check), keeping the last.
#
# <tag> is NM_QC_TAG, the pipeline key: "anat" by default,
# nm_0_dwi.sh sets it to "dwi" before qc_init. The DWI and anatomical
# orchestrators can be
# pointed at the same TP root, and each needs its own worklog so the second
# run does not overwrite the first's. The PUBLIC report/checks/provenance
# files do not carry this tag -- they land in one of two separate
# directories, picked by NM_QC_DIR (see nm_qc_write_report and
# lib_provenance.sh's nm_write_provenance): qc/dwi/ for the DWI
# orchestrator, qc/anat/ for the anatomical one (the default when
# NM_QC_DIR is unset -- src/lib/lib_paths.sh's
# NM_SUBDIR_QC_ANAT).
#
# status:
#   PASS     checked, within threshold
#   WARN     checked, outside threshold -- never blocks
#   FAIL     checked, badly outside threshold, or an expected output is absent
#   SKIP     deliberately not applicable (e.g. no FA in --t1-only mode)
#   UNKNOWN  the probe itself failed. NEVER silently PASS -- an unreadable
#            file and a good file must not look the same in the report.

nm_qc_enabled() { [[ "${NM_QC:-on}" != "off" ]]; }

nm_qc_init() {
  local outdir=$1
  nm_qc_enabled || return 0
  local logdir="${outdir}/${NM_SUBDIR_STATE}"
  mkdir -p "${logdir}"
  NM_QC_FILE="${logdir}/qc_${NM_QC_TAG:-anat}.tsv"
  export NM_QC_FILE
  if [[ ! -f "${NM_QC_FILE}" ]]; then
    printf 'stage\tcheck\tstatus\tvalue\tthreshold\tfile\tmessage\n' > "${NM_QC_FILE}"
  fi
}

# nm_qc_record <stage> <check> <status> [value] [threshold] [file] [message]
nm_qc_record() {
  nm_qc_enabled || return 0
  [[ -n "${NM_QC_FILE:-}" ]] || return 0
  local stage=$1 check=$2 status=$3 value=${4:-} thr=${5:-} file=${6:-} msg=${7:-}
  # Strip tabs/newlines from free text so one bad message cannot corrupt the TSV.
  msg=${msg//$'\t'/ }; msg=${msg//$'\n'/ }
  file=${file//$'\t'/ }
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "${stage}" "${check}" "${status}" "${value}" "${thr}" "${file}" "${msg}" \
    >> "${NM_QC_FILE}"
}

nm_qc_stage_begin() {
  nm_qc_enabled || return 0
  NM_CURRENT_STAGE=$2
  export NM_CURRENT_STAGE
  nm_qc_init "$1"
}

nm_qc_stage_skipped() {
  nm_qc_enabled || return 0
  nm_qc_init "$1"
  nm_qc_record "$2" "stage" "SKIP" "" "" "" "${3:-skipped}"
}

# Runs the checks for one stage. NEVER propagates a failure.
#
# The ERR trap is removed on entry and reinstalled on exit. Without this,
# `set -eE -o functrace` prints a stack trace for every probe that fails on
# purpose -- and probes failing on purpose is the normal case here.
nm_qc_stage_end() {
  nm_qc_enabled || return 0
  local outdir=$1 stage=$2
  trap - ERR
  nm_qc_init "${outdir}"
  local fn="nm_qc_checks_${stage}"
  if declare -F "${fn}" >/dev/null 2>&1; then
    "${fn}" "${outdir}" || true
  fi
  nm_install_failure_trap 2>/dev/null || true
  return 0
}

# Helper: record one numeric check against a range in a single call.
# _num <stage> <check> <value> <lo> <hi> [file] [note]
nm_qc__num() {
  local stage=$1 check=$2 val=$3 lo=$4 hi=$5 file=${6:-} note=${7:-}
  if [[ -z "${val}" ]] || ! nm_qc_finite "${val}"; then
    nm_qc_record "${stage}" "${check}" "UNKNOWN" "${val}" "[${lo}, ${hi}]" "${file}" \
      "probe failed or produced a non-numeric value${note:+; ${note}}"
    return 0
  fi
  if nm_qc_in_range "${val}" "${lo}" "${hi}"; then
    nm_qc_record "${stage}" "${check}" "PASS" "${val}" "[${lo}, ${hi}]" "${file}" "${note}"
  else
    nm_qc_record "${stage}" "${check}" "WARN" "${val}" "[${lo}, ${hi}]" "${file}" \
      "outside expected range${note:+; ${note}}"
  fi
}


# ---------------------------------------------------------------------------
# Expected outputs, per stage
# ---------------------------------------------------------------------------
#
# These feed BOTH the blocking output gate (nm_require_outputs) and the
# report, so the two can never disagree about what a stage was supposed to
# produce.

nm_qc_expected_outputs_a01() {
  local o=$1
  printf '%s\n' "${o}/${NM_SUBDIR_T1}/t1_norm.nii.gz" "${o}/${NM_SUBDIR_T1}/t1_mask_nocsf.nii.gz" \
    "${o}/${NM_SUBDIR_SEG}/synthseg_labels.nii.gz" \
    "${o}/${NM_SUBDIR_SEG}/synthseg_probCSF.nii.gz" "${o}/${NM_SUBDIR_SEG}/synthseg_probWM.nii.gz"
}
nm_qc_expected_outputs_a02() {
  local o=$1
  printf '%s\n' "${o}/${NM_SUBDIR_FA}/FA_linregT1_nlm_extracted_1mm.nii.gz" \
    "${o}/${NM_SUBDIR_REG}/FA_linregT1_0GenericAffine.mat"
}
nm_qc_expected_outputs_a03() {
  local o=$1
  printf '%s\n' "${o}/${NM_SUBDIR_REG}/T1_NLregUKBB_0GenericAffine.mat" "${o}/${NM_SUBDIR_REG}/T1_NLregUKBB_1Warp.nii.gz"
}
nm_qc_expected_outputs_a04() {
  local o=$1
  printf '%s\n' "${o}/${NM_SUBDIR_REG}/jacobians_abs.nii.gz" "${o}/${NM_SUBDIR_REG}/jacobians_rel.nii.gz" \
    "${o}/${NM_SUBDIR_UKB}/maps_UKB_jacobians_abs.nii.gz" "${o}/${NM_SUBDIR_UKB}/maps_UKB_jacobians_rel.nii.gz"
}
nm_qc_expected_outputs_a05() {
  local o=$1
  printf '%s\n' "${o}/${NM_SUBDIR_UKB}/maps_UKB_mask.nii.gz" \
    "${o}/${NM_SUBDIR_UKB}/maps_UKB_probCSF.nii.gz" "${o}/${NM_SUBDIR_UKB}/maps_UKB_probWM.nii.gz"
  # No FA in T1-only mode (--t1-only).
  [[ "${NM_T1_ONLY:-no}" == "yes" ]] || printf '%s\n' "${o}/${NM_SUBDIR_UKB}/maps_UKB_dti_FA.nii.gz"
  # The 1 mm maps, read by stage a06's QC images.
  local m
  for m in t1 label probCSF probWM probGM jacobians_abs jacobians_rel; do
    printf '%s\n' "${o}/${NM_SUBDIR_UKB}/maps_UKB_${m}_1mm.nii.gz"
  done
}
nm_qc_expected_outputs_a06() {
  local o=$1
  printf '%s\n' "${o}/${NM_SUBDIR_QC_ANAT}/anat_native.png" "${o}/${NM_SUBDIR_QC_ANAT}/ukb_anat.png"
  # No DWI maps, so no DWI image, in T1-only mode (--t1-only).
  [[ "${NM_T1_ONLY:-no}" == "yes" ]] || printf '%s\n' "${o}/${NM_SUBDIR_QC_ANAT}/ukb_dwi.png"
}

# ---------------------------------------------------------------------------
# Per-stage checks. Each is a PURE READ-ONLY function over a finished output
# directory -- which is what makes them developable and calibratable against an
# existing tree without re-running a single pipeline stage.
# ---------------------------------------------------------------------------

# Step 1 keeps only the checks that can tell a good run from a bad one. Stage
# outputs that merely exist are the output gate's job (nm_require_outputs,
# fed by nm_qc_expected_outputs_aNN above), so a02 and a06 have no checks of
# their own.

# One column of a one-row SynthSeg CSV (--qc or --vol output).
nm_qc__synthseg_csv() {
  local f=$1 col=$2
  [[ -f "${f}" ]] || return 1
  "${NM_NM_VENV}/bin/python" -I -c '
import csv, sys
row = next(csv.DictReader(open(sys.argv[1])))
if sys.argv[2] == "@min":
    k, v = min(((k, float(v)) for k, v in row.items() if k != "subject"), key=lambda kv: kv[1])
    print(f"{v}\t{k}")
else:
    print(row[sys.argv[2]])
' "${f}" "${col}" 2>/dev/null
}

nm_qc_checks_a01() {
  local o=$1
  local nocsf="${o}/${NM_SUBDIR_T1}/t1_mask_nocsf.nii.gz"
  local seg="${o}/${NM_SUBDIR_SEG}"
  # An empty mask reads 0 cc and is flagged like any other out-of-range volume.
  local vol; vol=$(nm_qc_volume_cc "${nocsf}")
  nm_qc__num a01 brain_volume_cc "${vol}" \
    "${NM_QC_BRAIN_VOL_MIN_CC}" "${NM_QC_BRAIN_VOL_MAX_CC}" "${nocsf}"

  # SynthSeg's own quality scores: the lowest structure-group score.
  local q score struct
  q=$(nm_qc__synthseg_csv "${seg}/synthseg_qc.csv" @min) || q=""
  score=${q%%$'\t'*}; struct=${q#*$'\t'}
  nm_qc__num a01 synthseg_qc_min "${score}" "${NM_QC_SYNTHSEG_SCORE_MIN}" 1.0 \
    "${seg}/synthseg_qc.csv" "lowest SynthSeg QC score (${struct:-?})"

  # Two independent tools: SynthStrip's mask vs SynthSeg's intracranial volume.
  local icv ratio=""
  icv=$(nm_qc__synthseg_csv "${seg}/synthseg_volumes.csv" "total intracranial") || icv=""
  if nm_qc_finite "${vol}" && nm_qc_finite "${icv}"; then
    ratio=$(awk -v v="${vol}" -v i="${icv}" 'BEGIN{ if (i > 0) printf "%.4f", v * 1000 / i }')
  fi
  nm_qc__num a01 mask_icv_ratio "${ratio}" \
    "${NM_QC_MASK_ICV_RATIO_MIN}" "${NM_QC_MASK_ICV_RATIO_MAX}" "${nocsf}" \
    "SynthStrip no-CSF mask volume / SynthSeg total intracranial volume"
}

nm_qc_checks_a03() {
  local o=$1
  local reg="${o}/${NM_SUBDIR_REG}"
  # Through an intermediate template, T1_NLregUKBB_0GenericAffine.mat is an
  # identity placeholder (a03_register_multispectral.sh); the affine that
  # carries the subject's scaling is then the subject -> intermediate one.
  local aff="${reg}/T1_NLregUKBB_0GenericAffine.mat" note="scaling of T1 -> UKB affine"
  if [[ -f "${reg}/T1_NLregIntermediate_0GenericAffine.mat" ]]; then
    aff="${reg}/T1_NLregIntermediate_0GenericAffine.mat"
    note="scaling of T1 -> intermediate-template affine"
  fi
  nm_qc__num a03 affine_det "$(nm_qc_affine_det "${aff}")" \
    "${NM_QC_AFFINE_DET_MIN}" "${NM_QC_AFFINE_DET_MAX}" "${aff}" "${note}"
}

nm_qc_checks_a04() {
  local o=$1
  local jr="${o}/${NM_SUBDIR_REG}/jacobians_rel.nii.gz"
  # a04's jacobians are on the 1 mm UKB template grid, so the 1 mm UKB mask.
  local mask="${NM_UKB_MASK}"
  [[ -f "${mask}" ]] || mask=""
  local sd; sd=$(nm_qc_stat "${jr}" -stddev "${mask}")
  nm_qc__num a04 jac_rel_sd "${sd}" 0 "${NM_QC_JAC_SD_MAX}" "${jr}" \
    "sd of relative jacobian; a diverged warp inflates this"
}

# Stage a05 is the decisive one. reg_dice_ukb_template is the whole answer to
# "a failed nonlinear registration produces valid-looking, silently wrong
# output" -- both volumes are already on the identical UKB 2 mm grid, so it
# costs about a second.
nm_qc_checks_a05() {
  local o=$1
  local ukb="${o}/${NM_SUBDIR_UKB}"
  local mask="${ukb}/maps_UKB_mask.nii.gz"

  if [[ -f "${mask}" && -f "${NM_MASK_2MM}" ]]; then
    local d; d=$(nm_qc_dice "${mask}" "${NM_MASK_2MM}")
    nm_qc__num a05 reg_dice_ukb_template "${d}" "${NM_QC_REG_DICE_MIN}" 1.0 "${mask}" \
      "overlap with the UKB 2mm template mask -- the primary registration check"
  else
    nm_qc_record a05 reg_dice_ukb_template UNKNOWN "" "" "${mask}" "mask or template absent"
  fi

  # One mean inside the brain mask per DWI marker present. A wrong unit, a
  # failed fit or a misregistered map moves the mean.
  local entry mk var f
  for entry in dti_FA:FA dti_MD:MD noddi_ICVF:ICVF noddi_ISOVF:ISOVF noddi_OD:OD; do
    mk=${entry%%:*}; var=${entry#*:}
    f="${ukb}/maps_UKB_${mk}.nii.gz"
    [[ -f "${f}" && -f "${mask}" ]] || continue
    local lo_v="NM_QC_${var}_MEAN_MIN" hi_v="NM_QC_${var}_MEAN_MAX"
    nm_qc__num a05 "${var,,}_mean_in_mask" "$(nm_qc_stat "${f}" -mean "${mask}")" \
      "${!lo_v}" "${!hi_v}" "${f}" ""
  done
}

# Synb0-DisCo's registration check, and its QC image (synb0 route only; the
# topup route writes no synb0.json). On the topup route both are SKIP rows,
# which replace any left by an earlier synb0 run of the same session.
nm_qc_checks_d02() {
  local o=$1
  local j="${o}/${NM_SUBDIR_TOPUP}/synb0.json"
  local png="${o}/${NM_SUBDIR_QC_DWI}/field.png"
  if [[ ! -f "${j}" ]]; then
    nm_qc_record d02 synb0_registration_dice SKIP "" "" "" "topup route"
    nm_qc_record d02 field_qc_image SKIP "" "" "" "topup route"
    return 0
  fi
  nm_qc__num d02 synb0_registration_dice "$(nm_qc_json_num "${j}" registration_dice)" \
    "${NM_QC_SYNB0_DICE_MIN}" 1.0 "${j}" \
    "T1 brain vs the template's brain on the network's grid; when low, check qc/dwi/field.png"
  if [[ -f "${png}" ]]; then
    nm_qc_record d02 field_qc_image PASS "" "" "${png}" ""
  else
    nm_qc_record d02 field_qc_image WARN "" "" "${png}" "the field QC image did not render"
  fi
}

# The free win: eddy_quad already computes these on every DWI run and nothing
# had ever read them. SKIP when absent -- d03 tolerates eddy_quad failing.
nm_qc_checks_d03() {
  local o=$1
  local j="${o}/${NM_SUBDIR_QC_DWI}/eddy.json"
  if [[ ! -f "${j}" ]]; then
    nm_qc_record d03 eddy_qc SKIP "" "" "${j}" "eddy_quad did not run or produced no eddy.json"
    return 0
  fi
  nm_qc__num d03 eddy_mot_abs "$(nm_qc_json_num "${j}" qc_mot_abs)" \
    0 "${NM_QC_EDDY_MOT_ABS_MAX}" "${j}" "mean absolute motion, mm"
  nm_qc__num d03 eddy_mot_rel "$(nm_qc_json_num "${j}" qc_mot_rel)" \
    0 "${NM_QC_EDDY_MOT_REL_MAX}" "${j}" "mean relative motion, mm"
  nm_qc__num d03 eddy_outliers "$(nm_qc_json_num "${j}" qc_outliers_tot)" \
    0 "${NM_QC_EDDY_OUTLIERS_MAX}" "${j}" "total outlier slices, %"
}

# d01/d04/d05 warn and skip (exit 0, no crash) rather than abort when the
# acquisition can't support what that stage does -- no b0 at all (d01), no
# non-zero shell (d04), or no shell surviving --min-shell-dirs (d05). Each
# check here is the pure-read-only-over-a-finished-directory counterpart of
# that in-script decision: absence of the stage's own defining output IS the
# condition, so there's nothing to recompute that the stage script didn't
# already act on -- these just make it visible in the report, same as every
# other check in this file.
nm_qc_checks_d01() {
  local o=$1
  local f="${o}/${NM_SUBDIR_TOPUP}/acqparams.txt"
  if [[ -f "${f}" ]]; then
    nm_qc_record d01 b0_present PASS "" ">=1 b0 volume" "${f}" ""
  else
    nm_qc_record d01 b0_present WARN "" ">=1 b0 volume" "${f}" \
      "no b0 volume in the main or reverse series -- topup/eddy have nothing to estimate a field from"
  fi
  # topup route: how the reverse b0 reached the main series' grid (d01's
  # reverse_grid.tsv). d01 removes the file first, so its absence means this
  # run wrote none (synb0 route, or no b0): a SKIP row, which supersedes any
  # row an earlier topup run left in the append-only worklog.
  local g="${o}/${NM_SUBDIR_TOPUP}/reverse_grid.tsv" resampled="" offset="" rotated=""
  if [[ ! -f "${g}" ]]; then
    nm_qc_record d01 reverse_grid SKIP "" "" "${g}" "no reverse b0 on this run (synb0 route, or no b0)"
    return 0
  fi
  IFS=$'\t' read -r resampled offset rotated < <(sed -n 2p "${g}") || true
  if [[ ! "${resampled}" =~ ^[01]$ || ! "${rotated}" =~ ^[01]$ ]] || ! nm_qc_finite "${offset}"; then
    nm_qc_record d01 reverse_grid UNKNOWN "${offset}" "" "${g}" "reverse_grid.tsv is empty or malformed"
  elif [[ "${rotated}" == 1 ]]; then
    nm_qc_record d01 reverse_grid WARN "${offset}" "" "${g}" \
      "the reverse series' axes turn against the main series': its b0 was resampled, and the field may be less accurate"
  elif [[ "${resampled}" == 1 ]]; then
    nm_qc_record d01 reverse_grid PASS "${offset}" "" "${g}" "reverse b0 resampled onto the main series' grid (field of view moved)"
  else
    nm_qc_record d01 reverse_grid PASS "${offset}" "" "${g}" "reverse b0 on the main series' grid"
  fi
}

nm_qc_checks_d04() {
  local o=$1
  local f="${o}/${NM_SUBDIR_DTI}/dti_FA.nii.gz"
  if [[ -f "${f}" ]]; then
    nm_qc_record d04 dwi_shell_present PASS "" ">=1 non-zero shell" "${f}" ""
  else
    nm_qc_record d04 dwi_shell_present WARN "" ">=1 non-zero shell" "${f}" \
      "no non-zero shell in the acquisition -- dti_FA/dti_MD not produced"
  fi
}

nm_qc_checks_d05() {
  local o=$1
  local f="${o}/${NM_SUBDIR_NODDI}/noddi_ICVF.nii.gz"
  if [[ -f "${f}" ]]; then
    nm_qc_record d05 noddi_shell_coverage PASS "" ">=2 (b0 + >=1 DW shell)" "${f}" ""
  else
    nm_qc_record d05 noddi_shell_coverage WARN "" ">=2 (b0 + >=1 DW shell)" "${f}" \
      "no diffusion-weighted shell survived --min-shell-dirs -- noddi_{ICVF,ISOVF,OD} not produced"
  fi
}

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
#
# Writes <QC_DIR>/report.txt (human) and <QC_DIR>/checks.tsv (machine), from
# the worklog at logs/.state/qc_<tag>.tsv. <tag> is NM_QC_TAG, and
# <QC_DIR> is NM_QC_DIR (defaults to NM_SUBDIR_QC_ANAT) -- see
# nm_qc_init's header for why both exist.
#
# Convention: one row per metric, TSV, fread-able in R.
#
# Usage: nm_qc_write_report <outdir> <rc> [id] [timepoint]
nm_qc_write_report() {
  nm_qc_enabled || return 0
  local outdir=$1 rc=${2:-0} id=${3:-} tp=${4:-}
  local work="${outdir}/${NM_SUBDIR_STATE}/qc_${NM_QC_TAG:-anat}.tsv"
  [[ -f "${work}" ]] || return 0

  local qcdir="${outdir}/${NM_QC_DIR:-${NM_SUBDIR_QC_ANAT}}"
  mkdir -p "${qcdir}"
  local tsv="${qcdir}/checks.tsv"
  local txt="${qcdir}/report.txt"

  # Deduplicate on (stage, check), keeping the LAST occurrence -- so a resumed
  # run's re-check supersedes the original without losing stages it did not
  # re-run.
  {
    head -1 "${work}"
    tail -n +2 "${work}" | awk -F'\t' '{ key=$1 FS $2; line[key]=$0; order[key]=NR }
      END { n=0; for (k in line) { idx[++n]=k }
            for (i=1;i<=n;i++) for (j=i+1;j<=n;j++)
              if (order[idx[i]]>order[idx[j]]) { t=idx[i]; idx[i]=idx[j]; idx[j]=t }
            for (i=1;i<=n;i++) print line[idx[i]] }'
  } > "${tsv}"

  local n_pass n_warn n_fail n_skip n_unknown n_total
  n_total=$(tail -n +2 "${tsv}" | grep -c . || true)
  n_pass=$(awk -F'\t' 'NR>1 && $3=="PASS"' "${tsv}" | wc -l)
  n_warn=$(awk -F'\t' 'NR>1 && $3=="WARN"' "${tsv}" | wc -l)
  n_fail=$(awk -F'\t' 'NR>1 && $3=="FAIL"' "${tsv}" | wc -l)
  n_skip=$(awk -F'\t' 'NR>1 && $3=="SKIP"' "${tsv}" | wc -l)
  n_unknown=$(awk -F'\t' 'NR>1 && $3=="UNKNOWN"' "${tsv}" | wc -l)

  {
    echo "VoxNorm QC report"
    echo "================="
    echo ""
    [[ -n "${id}" ]] && echo "subject      : ${id}${tp:+ / ${tp}}"
    echo "directory    : ${outdir}"
    echo "written      : $(date -Is)"
    echo "VoxNorm      : $(nm_version 2>/dev/null || echo unknown)"
    if (( rc == 0 )); then
      echo "run status   : completed (exit 0)"
    else
      echo "run status   : FAILED (exit ${rc})${NM_CURRENT_STAGE:+ during stage ${NM_CURRENT_STAGE}}"
    fi
    echo ""
    echo "checks       : ${n_total} total -- ${n_pass} PASS, ${n_warn} WARN, ${n_fail} FAIL, ${n_skip} SKIP, ${n_unknown} UNKNOWN"
    echo ""

    if (( n_fail + n_warn + n_unknown > 0 )); then
      echo "WARNINGS"
      echo "--------"
      awk -F'\t' 'NR>1 && ($3=="FAIL" || $3=="WARN" || $3=="UNKNOWN") {
        printf "  [%-7s] %-6s %-28s value=%-14s expected=%-16s %s\n", $3, $1, $2, ($4==""?"-":$4), ($5==""?"-":$5), $7 }' "${tsv}"
      echo ""
    fi

    echo "BY STAGE"
    echo "--------"
    local stg
    for stg in $(awk -F'\t' 'NR>1 {print $1}' "${tsv}" | awk '!seen[$0]++'); do
      echo ""
      echo "  stage ${stg}"
      awk -F'\t' -v s="${stg}" 'NR>1 && $1==s {
        printf "    %-7s %-30s %-16s %s\n", $3, $2, ($4==""?"-":$4), ($5==""?"":"expected " $5) }' "${tsv}"
    done

    cat <<'FOOTER'

--------------------------------------------------------------------------
READ THIS BEFORE TRUSTING A PASS

Every threshold behind this report was calibrated on a small sample: 187
sessions for the anatomical checks, 11 for the DWI marker means, two for
the eddy checks (counts in bin/nm_config.sh). They are
CATASTROPHE DETECTORS, not normative ranges.

  PASS means "this does not look like a failed registration".
  PASS does NOT mean "this brain is normal".

Cohort-scale validation has not been done. Interpreting these numbers as
clinical or statistical normality is a misuse of them.

WARN and UNKNOWN never stop a run. A FAIL on an expected output means a stage
produced nothing -- that IS a bug, and the blocking output gate
(nm_require_outputs) should have caught it before this report was written.
FOOTER
  } > "${txt}"

  return 0
}
