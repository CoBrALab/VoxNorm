#!/usr/bin/env bash
# lib_paths.sh — the single definition of nm_pipeline's per-subject output
# layout: {OUT}/<ID>/<TIMEPOINT>/...
#
# Not meant to be executed directly. Sourced early from nm_config.sh
# (before lib_qc.sh and lib_provenance.sh, which both use the constants
# below), so every entry point gets it for free.
#
# Two ways to use this file:
#
#   1. Code that owns ONE subject/timepoint directory (stage scripts, the
#      three orchestrators) calls nm_subject_paths with that root and
#      writes to the exported ${NM_D_*} absolute paths. This is how
#      lib_common.sh, the stage scripts under src/anat and
#      src/dwi, and the three bin/nm_{0,1}*.sh
#      orchestrators do it.
#
#   2. Code that reads an arbitrary subject directory handed to it (a
#      manifest row, a lib_qc check function called once per stage) uses the
#      plain ${NM_SUBDIR_*} relative-path constants directly, e.g.
#      "${dir}/${NM_SUBDIR_T1}/t1_norm.nii.gz". This keeps those
#      functions pure functions of the directory they are given, rather than
#      depending on whatever nm_subject_paths was last called with.
#
# The constants are plain assignments, not the ":=" pattern used for
# user-overridable config elsewhere in this file's sibling
# nm_config.sh: this layout is NOT user-overridable. Existing
# manifests and matrices all assume it, so letting an environment
# variable silently change it would desync them.

NM_SUBDIR_DWI="dwi"
NM_SUBDIR_TOPUP="dwi/topup"
NM_SUBDIR_EDDY="dwi/eddy"
NM_SUBDIR_DTI="dwi/dti"
NM_SUBDIR_NODDI="dwi/noddi"

NM_SUBDIR_T1="anat/t1"
NM_SUBDIR_FA="anat/fa"
NM_SUBDIR_REG="anat/registration"
NM_SUBDIR_SEG="anat/segmentation"
NM_SUBDIR_UKB="anat/maps_ukb_space"

NM_SUBDIR_DEV="maps_deviations"

NM_SUBDIR_QC="qc"
NM_SUBDIR_QC_DWI="qc/dwi"
NM_SUBDIR_QC_ANAT="qc/anat"

# logs/ holds the input records (inputs.tsv, bids_resolution.tsv) at its top
# level, one subdir of stage logs per pipeline, and .state/ for the
# machine-only files: done-markers (done_<stage>) and QC worklogs
# (qc_<pipeline>.tsv).
NM_SUBDIR_LOGS="logs"
NM_SUBDIR_LOGS_DWI="logs/dwi"
NM_SUBDIR_LOGS_ANAT="logs/anat"
NM_SUBDIR_STATE="logs/.state"

export NM_SUBDIR_DWI NM_SUBDIR_TOPUP NM_SUBDIR_EDDY NM_SUBDIR_DTI NM_SUBDIR_NODDI \
       NM_SUBDIR_T1 NM_SUBDIR_FA NM_SUBDIR_REG NM_SUBDIR_SEG NM_SUBDIR_UKB \
       NM_SUBDIR_DEV \
       NM_SUBDIR_QC NM_SUBDIR_QC_DWI NM_SUBDIR_QC_ANAT \
       NM_SUBDIR_LOGS NM_SUBDIR_LOGS_DWI NM_SUBDIR_LOGS_ANAT NM_SUBDIR_STATE

# nm_subject_paths <tp_root> [--create anat|dwi|all]
#
# Exports NM_D_{ROOT,DWI,TOPUP,EDDY,DTI,NODDI,T1,FA,REG,SEG,
# UKB,DEV,QC,QC_DWI,QC_ANAT,LOGS,LOGS_DWI,LOGS_ANAT,STATE} as absolute paths under <tp_root>.
#
# qc/ is split into one subdir per pipeline (qc/dwi/ for
# nm_0_dwi.sh, qc/anat/ for nm_1_anat.sh),
# each holding that stage's own report.txt/checks.tsv/provenance.*. This
# replaces the old scheme of one shared QC/ dir with a "_dwi" filename tag
# distinguishing the two runs -- lib_qc.sh/lib_provenance.sh now pick their
# directory from NM_QC_DIR (set by the orchestrator) instead.
#
# --create makes the directories a stage actually needs before writing:
#   anat  logs/{.state,anat} + the anat/* dirs + qc/anat
#   dwi   logs/{.state,dwi} + the dwi/* dirs + qc/dwi
#   all   both
# Omit --create entirely for read-only use (nothing is created) -- this is
# what lib_qc's checks and any multi-subject reader should do.
#
# maps_deviations/ is never pre-created: only n02_zscore_volumes.sh writes
# there, and only when it has something to write.
nm_subject_paths() {
  local root=${1:?nm_subject_paths: missing <tp_root>}
  local create=""
  if [[ "${2:-}" == "--create" ]]; then
    create=${3:?nm_subject_paths: --create needs anat|dwi|all}
  fi
  root=${root%/}

  NM_D_ROOT="${root}"

  NM_D_DWI="${root}/${NM_SUBDIR_DWI}"
  NM_D_TOPUP="${root}/${NM_SUBDIR_TOPUP}"
  NM_D_EDDY="${root}/${NM_SUBDIR_EDDY}"
  NM_D_DTI="${root}/${NM_SUBDIR_DTI}"
  NM_D_NODDI="${root}/${NM_SUBDIR_NODDI}"

  NM_D_T1="${root}/${NM_SUBDIR_T1}"
  NM_D_FA="${root}/${NM_SUBDIR_FA}"
  NM_D_REG="${root}/${NM_SUBDIR_REG}"
  NM_D_SEG="${root}/${NM_SUBDIR_SEG}"
  NM_D_UKB="${root}/${NM_SUBDIR_UKB}"

  NM_D_DEV="${root}/${NM_SUBDIR_DEV}"

  NM_D_QC="${root}/${NM_SUBDIR_QC}"
  NM_D_QC_DWI="${root}/${NM_SUBDIR_QC_DWI}"
  NM_D_QC_ANAT="${root}/${NM_SUBDIR_QC_ANAT}"

  NM_D_LOGS="${root}/${NM_SUBDIR_LOGS}"
  NM_D_LOGS_DWI="${root}/${NM_SUBDIR_LOGS_DWI}"
  NM_D_LOGS_ANAT="${root}/${NM_SUBDIR_LOGS_ANAT}"
  NM_D_STATE="${root}/${NM_SUBDIR_STATE}"

  export NM_D_ROOT \
         NM_D_DWI NM_D_TOPUP NM_D_EDDY NM_D_DTI NM_D_NODDI \
         NM_D_T1 NM_D_FA NM_D_REG NM_D_SEG NM_D_UKB \
         NM_D_DEV \
         NM_D_QC NM_D_QC_DWI NM_D_QC_ANAT \
         NM_D_LOGS NM_D_LOGS_DWI NM_D_LOGS_ANAT NM_D_STATE

  local common=("${NM_D_LOGS}" "${NM_D_STATE}")
  local anat_dirs=("${NM_D_LOGS_ANAT}" "${NM_D_T1}" "${NM_D_FA}" "${NM_D_REG}" "${NM_D_SEG}" "${NM_D_UKB}" "${NM_D_QC_ANAT}")
  local dwi_dirs=("${NM_D_LOGS_DWI}" "${NM_D_DWI}" "${NM_D_TOPUP}" "${NM_D_EDDY}" "${NM_D_DTI}" "${NM_D_NODDI}" "${NM_D_QC_DWI}")

  case "${create}" in
    "") ;;
    anat) mkdir -p "${common[@]}" "${anat_dirs[@]}" ;;
    dwi)  mkdir -p "${common[@]}" "${dwi_dirs[@]}" ;;
    all)  mkdir -p "${common[@]}" "${anat_dirs[@]}" "${dwi_dirs[@]}" ;;
    *) echo "nm_subject_paths: bad --create '${create}' (want anat|dwi|all)" >&2; return 1 ;;
  esac
}

# nm_rel <path>
#
# Prints <path> for a terminal message, relative to the current directory:
# "sub-01/..." inside it, "../other_bids/..." beside it. A path that shares
# nothing with the current directory but / (e.g. /tmp/x seen from /scratch)
# stays absolute, since a run of ../../.. is harder to read. Only for what
# a person reads -- files and logs keep absolute paths, because they are
# read from anywhere. The path does not need to exist.
#
# Both the logical and the physical current directory are tried, so a run
# started through a symlinked path (e.g. ~/links/scratch/... for
# /scratch/...) still shortens; the shortest result wins. Only the parent
# directory is resolved, never the file itself, so a symlinked input (a
# datalad/git-annex file, say) prints under its own name, not its target's.
nm_rel() {
  local p=$1 here cand best="" r
  [[ -n "${p}" ]] || { printf '\n'; return 0; }
  for here in "${PWD}" "$(pwd -P)"; do
    for cand in "$(realpath -m -s -- "${p}")" \
                "$(realpath -m -- "$(dirname -- "${p}")")/$(basename -- "${p}")"; do
      r=$(_nm_rel_from "${cand%/.}" "${here}") || continue
      [[ -z "${best}" || ${#r} -lt ${#best} ]] && best=${r}
    done
  done
  printf '%s\n' "${best:-${p}}"
}

# _nm_rel_from <abs path> <abs dir>: <path> relative to <dir>, or
# status 1 when the two share only /.
_nm_rel_from() {
  local target=$1 base=$2 up=""
  [[ "${target}" == "${base}" ]] && { printf '.\n'; return 0; }
  while [[ "${target}" != "${base}" && "${target}" != "${base}/"* ]]; do
    base=${base%/*}
    [[ -n "${base}" ]] || return 1
    up+="../"
  done
  if [[ "${target}" == "${base}" ]]; then
    printf '%s\n' "${up%/}"
  else
    printf '%s\n' "${up}${target#"${base}"/}"
  fi
}
