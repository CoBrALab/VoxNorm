#!/usr/bin/env bash
# list_inputs.sh — scan a BIDS dataset (or a flat cohort directory) of raw
# MRI inputs and report, per subject+session, which inputs exist and whether
# it has everything nm_0_dwi.sh / nm_1_anat.sh need
# to run. In BIDS mode it can also write the joblists to run them.
#
# BIDS mode (the default way to use it):
#   list_inputs.sh --bids DIR [--out inputs.tsv]
#                      [--results DIR --joblist-dwi FILE --joblist-anat FILE
#                       [--intermediate-template DIR] [--nthreads-anat N]
#                       [--force]]
#
#   Every session is resolved by src/lib/nm_bids.py, the same code
#   nm_0_dwi.sh --bids and nm_1_anat.sh --bids use,
#   so a session listed as complete here is exactly one those scripts accept.
#   --out defaults to ./inputs.tsv (never inside the dataset). Columns:
#
#     id timepoint t1 dwi dwi_rev pe_dir pe_dir_rev readout readout_rev
#     dwi_has_b0 dwi_route complete_dwi complete_anat issue
#
#   id/timepoint are sub-X/ses-Y; t1/dwi/dwi_rev are 1/0; pe_dir is the
#   label the sidecar's PhaseEncodingDirection maps to; readout is
#   TotalReadoutTime (empty: stage 0 uses its default). issue explains why a
#   session cannot run as-is (ambiguous series, no PhaseEncodingDirection,
#   SynB0 route without a T1w, ...); fix it or pass the explicit flag it names.
#   complete_anat additionally needs a T1w.
#
#   --joblist-dwi / --joblist-anat write one nm_0_dwi.sh /
#   step-1 --bids command per complete_dwi / complete_anat session, with
#   --out set to --results (required with either). The step-1 script is
#   nm_1_anat.sh. Sessions with an issue are left out and listed
#   in the summary.
#
#   A session whose step already ran to completion under --results is also
#   left out of that step's joblist (DWI and anat are checked separately),
#   so re-running after a partial run lists only the unfinished sessions.
#   "Ran to completion" means the step's last stage left its done-marker
#   (logs/.state/done_d05 for step 0, done_a06 for step 1). No output file is
#   checked: single-shell DWI finishes d05 without NODDI maps. A partly
#   finished session stays in, and its job resumes.
#   --force lists every ready session regardless.
#
#   Run in the container, each joblist line is an `apptainer run --cleanenv`
#   of the same image (APPTAINER_CONTAINER), with the dataset, the results
#   folder (or its nearest existing parent) and any intermediate template
#   bound, so the joblist runs from the host.
#
#   --intermediate-template DIR adds the same flag to every --joblist-anat
#   command, so step 1 registers each subject through that intermediate
#   template. The template must already be built with
#   nm_prep_intermediate_template.sh: this script runs the same
#   read-only check step 1 runs, and stops before writing anything if the
#   directory is not a finished template.
#
#   --nthreads-anat N adds --nthreads N to every --joblist-anat command, so
#   each step-1 job runs on N threads. Without it the commands carry no
#   --nthreads and step 1 uses NM_NTHREADS, else 1.
#
# Flat-cohort mode (for data not in BIDS) -- everything below describes it:
# scans <ID>_<TIMEPOINT>/ subdirectories.
#
# This is the input-side counterpart to nm_2_matrices.sh's manifest_completeness.tsv, which
# reports on already-PROCESSED output. Nothing downstream reads this
# script's output automatically -- it is a diagnostic for deciding what is
# ready to submit, not a gate. It never writes to results/ or any other
# VoxNorm output; in BIDS mode it only reads --results to skip finished
# sessions.
#
# Usage:
#   list_inputs.sh --cohort DIR [--out inputs.tsv]
#                      [--t1-name NAME] [--dwi-name NAME]
#
#   --cohort DIR        required. A flat directory of <ID>_<TIMEPOINT>/
#                        subdirectories. id/timepoint are split at the LAST
#                        underscore in each subdirectory's basename, so
#                        TIMEPOINTS must contain no underscore (true of an
#                        ISO date, ses-2, tp1, ...). An id with underscores
#                        (e.g. 123_S_4567) is fine, since only the LAST
#                        underscore is the split point.
#   --out PATH           default: <cohort>/inputs.tsv
#   --t1-name NAME        default: t1.nii.gz
#   --dwi-name NAME        default: dwi.nii.gz -- bval/bvec/json are the
#                        same stem with .bval/.bvec/.json; the reverse
#                        series is the same stem with a _rev suffix before
#                        the extension (dwi_rev.nii.gz). This naming is this
#                        lister's own convention: nm_0_dwi.sh's
#                        flag mode guesses nothing, so pass each of these
#                        files to it explicitly.
#                        Either .nii.gz or .nii is accepted for --dwi-name
#                        and its _rev sibling, independently of each other.
#
# Output: a headered TSV at --out (never stdout -- stdout is the human
# summary below), one row per <ID>_<TIMEPOINT>/ subdirectory found:
#
#   id timepoint dir
#   t1
#   dwi dwi_bval dwi_bvec dwi_json
#   dwi_rev dwi_rev_bval dwi_rev_bvec
#   dwi_has_b0 dwi_route
#   complete_dwi complete_anat
#
# t1/dwi*/dwi_rev* are 1/0 for present/absent (dwi_json is optional
# everywhere downstream, reported for visibility only). dwi_has_b0 checks
# the MAIN series' bval against NM_DWI_B0_THRESHOLD using the exact
# same threshold and first-match logic as src/lib/lib_dwi.sh's
# nm_dwi_first_b0 -- this is the same condition
# nm_0_dwi.sh's d01 stage would warn-and-stop the whole run on
# (see bin/nm_0_dwi.sh's "Extract b0s" section), caught
# here before anything is submitted rather than after an eddy run that
# never had anything to correct.
#
# dwi_route is "topup" (dwi_rev + dwi_rev_bval + dwi_rev_bvec all present),
# "synb0" (no usable reverse series, but t1 is present), or "-" (dwi itself
# is missing, so there is nothing to route; or a main series exists but
# neither route has what it needs).
#
# complete_dwi = dwi + dwi_bval + dwi_bvec + dwi_has_b0, AND either the
#   topup route's three reverse-series files or the synb0 route's t1
#   (whichever dwi_route resolved to; "-" makes complete_dwi 0).
# complete_anat = t1 + complete_dwi (FA comes from the DWI
#   reconstruction, so preprocessing needs both).

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
source "${NM_LIB_DIR}/lib_dwi.sh"
nm_install_failure_trap

print_help() {
  cat <<'EOF'
Lists, per subject/session, which raw inputs exist and whether
nm_0_dwi.sh / nm_1_anat.sh can run.

Usage:
  nm_list_inputs.sh --bids DIR [--out inputs.tsv]
      [--results DIR --joblist-dwi FILE --joblist-anat FILE
       [--intermediate-template DIR] [--nthreads-anat N] [--force]]
  nm_list_inputs.sh --cohort DIR [--out inputs.tsv]
      [--t1-name NAME] [--dwi-name NAME]

Inputs:
  --bids DIR         BIDS dataset (default mode)
  --cohort DIR       flat directory of <ID>_<TIMEPOINT>/ folders (non-BIDS)
  --results DIR      --out written into the joblist commands (needed for joblists)
  --intermediate-template DIR
                     intermediate template passed to every --joblist-anat
                     command (build it first with
                     nm_prep_intermediate_template.sh)
  --nthreads-anat N  --nthreads N added to every --joblist-anat command
                     (default: none, so step 1 uses NM_NTHREADS, else 1)
  --force            also list sessions whose step already finished in --results
                     (default: a joblist holds only the unfinished sessions)
  --*-name NAME      expected filenames in --cohort mode
                     (defaults: t1.nii.gz, dwi.nii.gz)

Outputs:
  --out FILE             one row per session (default: ./inputs.tsv with --bids,
                         <cohort>/inputs.tsv with --cohort)
  --joblist-dwi FILE     one step-0 command per session ready for it (--bids only)
  --joblist-anat FILE     one step-1 command per session ready for it (--bids only)

Full reference: docs/reference/cli/nm_list_inputs.md
EOF
}

for _arg in "$@"; do
  if [[ "${_arg}" == "-h" || "${_arg}" == "--help" ]]; then
    print_help
    exit 0
  fi
done

nm_setup_env
nm_preflight --stages list_inputs --quiet || exit 1

# --- BIDS mode ----------------------------------------------------------------

# nearest_existing <path>: the path, or its nearest ancestor that exists.
# apptainer -B needs an existing source; the step creates the rest.
nearest_existing() {
  local p=$1
  while [[ ! -e "${p}" ]]; do p=$(dirname "${p}"); done
  printf '%s' "${p}"
}

# bind_source <path> <option>: the host directory a joblist line binds for
# <path>. Inside the container a path is the same on the host only if it sits
# on a bind mount that keeps its path (-B /a, not -B /a:/b); a path that
# resolves into the image (same device as /) would make every line bind the
# wrong host directory, or /. The device check cannot see a remapped bind.
# apptainer -B also splits on "," (between binds) and ":" (source:destination).
bind_source() {
  local p=$1 opt=$2 src
  src=$(nearest_existing "${p}")
  if [[ ! -d "${src}" ]]; then
    echo "Error: ${opt} ${p}: ${src} exists and is not a directory" >&2
    return 1
  fi
  if [[ "${src}" == "/" || "$(stat -L -c %d -- "${src}")" == "$(stat -L -c %d /)" ]]; then
    echo "Error: ${opt} ${p} is not on a directory bound into the container, so the" >&2
    echo "       joblist cannot name it on the host. Bind its parent (apptainer -B) and rerun." >&2
    return 1
  fi
  if [[ "${src}" == *[,:]* ]]; then
    echo "Error: ${opt} ${src} contains ',' or ':', which apptainer -B cannot bind" >&2
    return 1
  fi
  printf '%s' "${src}"
}

# list_bids <bids> <out.tsv> <results> <joblist_dwi> <joblist_anat> <step-1 script> <extra step-1 args> <force>
list_bids() {
  local bids=$1 out=$2 results=$3 jl_dwi=$4 jl_pre=$5 pre_script=$6 pre_extra=${7:-} force=${8:-off}
  local rows sub ses dwi dwi_rev route bval pe pe_rev ro ro_rev t1 issue
  local has_b0 complete_dwi complete_anat pe_dir pe_dir_rev
  local n_total=0 n_topup=0 n_synb0=0 n_dwi=0 n_pre=0
  local n_dwi_done=0 n_pre_done=0 n_dwi_host=0 tp_root in_container=0
  local -a issues=() host_only=()

  if ! bids=$(nm_bids_root "${bids}"); then return 1; fi
  if [[ ( -n "${jl_dwi}" || -n "${jl_pre}" ) && -z "${results}" ]]; then
    echo "Error: --joblist-dwi/--joblist-anat need --results DIR (the --out of the generated commands)" >&2
    return 1
  fi
  # Absolute, like the script and dataset paths, so a joblist runs from anywhere.
  [[ -n "${results}" ]] && results=$(realpath -m -- "${results}")
  if ! rows=$(python3 -I "${NM_LIB_DIR}/nm_bids.py" list "${bids}"); then return 1; fi

  # The command each joblist line starts with. In the container, the script
  # paths exist only inside the image, so each line runs the image instead.
  # Paths are shell-quoted (%q) so a space cannot split a line.
  local dwi_cmd pre_cmd
  dwi_cmd=$(printf '%q' "${NM_BIN_DIR}/nm_0_dwi.sh")
  pre_cmd=$(printf '%q' "${NM_BIN_DIR}/${pre_script}")
  if [[ "${NM_ENV_MODE:-}" == "container" && ( -n "${jl_dwi}" || -n "${jl_pre}" ) ]]; then
    in_container=1
    # The runtime that set the variable runs the joblist line too.
    local sif runtime binds b_it="" b
    local -a bind_list=()
    if [[ -n "${APPTAINER_CONTAINER:-}" ]]; then
      sif=${APPTAINER_CONTAINER} runtime=apptainer
    elif [[ -n "${SINGULARITY_CONTAINER:-}" ]]; then
      sif=${SINGULARITY_CONTAINER} runtime=singularity
    else
      echo "Error: in the container, but APPTAINER_CONTAINER is not set: cannot name the image in the joblists" >&2
      return 1
    fi
    b=$(bind_source "${bids}" --bids) || return 1
    bind_list+=("${b}")
    b=$(bind_source "${results}" --results) || return 1
    bind_list+=("${b}")
    if [[ -n "${_intermediate_template}" ]]; then
      b_it=$(bind_source "${_intermediate_template}" --intermediate-template) || return 1
    fi
    # Bind each folder once: --results may not exist yet inside --bids, so
    # both resolve to the same folder. The template binds only for step 1.
    binds=""
    for b in "${bind_list[@]}"; do
      [[ " ${binds} " == *" -B $(printf '%q' "${b}") "* ]] || binds+=" -B $(printf '%q' "${b}")"
    done
    dwi_cmd=$(printf '%s run --cleanenv%s %q dwi' "${runtime}" "${binds}" "${sif}")
    if [[ -n "${b_it}" && " ${binds} " != *" -B $(printf '%q' "${b_it}") "* ]]; then
      binds+=" -B $(printf '%q' "${b_it}")"
    fi
    pre_cmd=$(printf '%s run --cleanenv%s %q anat' "${runtime}" "${binds}" "${sif}")
  fi

  mkdir -p "$(dirname "${out}")"
  printf 'id\ttimepoint\tt1\tdwi\tdwi_rev\tpe_dir\tpe_dir_rev\treadout\treadout_rev\tdwi_has_b0\tdwi_route\tcomplete_dwi\tcomplete_anat\tissue\n' > "${out}"
  [[ -n "${jl_dwi}" ]] && : > "${jl_dwi}"
  [[ -n "${jl_pre}" ]] && : > "${jl_pre}"

  local line
  local -a fields
  while IFS= read -r line; do
    # mapfile, not `read`: tab is whitespace to read, which would merge the
    # empty fields between consecutive tabs. Field order: LIST_FIELDS in
    # nm_bids.py.
    mapfile -d $'\t' -t fields < <(printf '%s' "${line}")
    sub=${fields[0]:-} ses=${fields[1]:-} dwi=${fields[2]:-} dwi_rev=${fields[3]:-}
    route=${fields[4]:-} bval=${fields[5]:-} pe=${fields[6]:-} pe_rev=${fields[7]:-}
    ro=${fields[8]:-} ro_rev=${fields[9]:-} t1=${fields[10]:-}
    issue=${fields[11]:-}
    n_total=$((n_total + 1))

    pe_dir=""; [[ -n "${pe}" ]] && pe_dir=$(nm_dwi_pe_from_bids "${pe}")
    pe_dir_rev=""; [[ -n "${pe_rev}" ]] && pe_dir_rev=$(nm_dwi_pe_from_bids "${pe_rev}")
    if [[ "${route}" == "synb0" && -z "${t1}" ]]; then
      issue="${issue:+${issue} | }SynB0 route (no reverse scan) but no anat/*_T1w"
    fi
    has_b0=0
    if [[ -n "${bval}" ]] && nm_dwi_first_b0 "${bval}" "${NM_DWI_B0_THRESHOLD}" > /dev/null 2>&1; then
      has_b0=1
    elif [[ -n "${bval}" ]]; then
      issue="${issue:+${issue} | }no b0 volume (no b-value < ${NM_DWI_B0_THRESHOLD})"
    fi
    complete_dwi=$([[ -z "${issue}" && -n "${dwi}" && "${has_b0}" == 1 ]] && echo 1 || echo 0)
    complete_anat=$([[ "${complete_dwi}" == 1 && -n "${t1}" ]] && echo 1 || echo 0)

    [[ "${route}" == "topup" ]] && n_topup=$((n_topup + 1))
    [[ "${route}" == "synb0" ]] && n_synb0=$((n_synb0 + 1))
    [[ -n "${issue}" ]] && issues+=("${sub}/${ses}: ${issue}")
    # Whole-step completion only: the last stage's done-marker.
    tp_root="${results}/${sub}/${ses}"
    if [[ "${complete_dwi}" == 1 ]]; then
      n_dwi=$((n_dwi + 1))
      if [[ -n "${jl_dwi}" && "${force}" != "on" && -f "${tp_root}/${NM_SUBDIR_STATE}/done_d05" ]]; then
        n_dwi_done=$((n_dwi_done + 1))
      elif [[ -n "${jl_dwi}" && "${in_container}" == 1 && "${route}" == "synb0" ]]; then
        # Step 0 refuses the SynB0 route in the container: run it on the host.
        n_dwi_host=$((n_dwi_host + 1))
        host_only+=("${sub}/${ses}")
      elif [[ -n "${jl_dwi}" ]]; then
        printf '%s --bids %q --id %q --timepoint %q --out %q\n' \
          "${dwi_cmd}" "${bids}" "${sub}" "${ses}" "${results}" >> "${jl_dwi}"
      fi
    fi
    if [[ "${complete_anat}" == 1 ]]; then
      n_pre=$((n_pre + 1))
      if [[ -n "${jl_pre}" && "${force}" != "on" && -f "${tp_root}/${NM_SUBDIR_STATE}/done_a06" ]]; then
        n_pre_done=$((n_pre_done + 1))
      elif [[ -n "${jl_pre}" ]]; then
        printf '%s --bids %q --id %q --timepoint %q --out %q%s\n' \
          "${pre_cmd}" "${bids}" "${sub}" "${ses}" "${results}" "${pre_extra}" >> "${jl_pre}"
      fi
    fi

    printf '%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%d\t%s\t%d\t%d\t%s\n' \
      "${sub}" "${ses}" "$([[ -n "${t1}" ]] && echo 1 || echo 0)" \
      "$([[ -n "${dwi}" ]] && echo 1 || echo 0)" "$([[ -n "${dwi_rev}" ]] && echo 1 || echo 0)" \
      "${pe_dir}" "${pe_dir_rev}" "${ro}" "${ro_rev}" "${has_b0}" "${route:--}" \
      "${complete_dwi}" "${complete_anat}" "${issue}" >> "${out}"
  done < <(tail -n +2 <<< "${rows}")

  echo "Wrote $(nm_rel "${out}")"
  [[ -n "${jl_dwi}" ]] && echo "Wrote $(nm_rel "${jl_dwi}") ($((n_dwi - n_dwi_done - n_dwi_host)) commands$(skipped_note "${n_dwi_done}" "${results}"))"
  [[ -n "${jl_pre}" ]] && echo "Wrote $(nm_rel "${jl_pre}") ($((n_pre - n_pre_done)) commands$(skipped_note "${n_pre_done}" "${results}"))"
  echo ""
  echo "=== Summary ==="
  echo "subject+sessions found : ${n_total}"
  echo "route: topup           : ${n_topup}"
  echo "route: synb0           : ${n_synb0}"
  echo "complete_dwi           : ${n_dwi} / ${n_total}"
  echo "complete_anat       : ${n_pre} / ${n_total}"
  if ((${#issues[@]} > 0)); then
    echo ""
    echo "Sessions with an issue (${#issues[@]}; left out of any joblist):"
    printf '  %s\n' "${issues[@]:0:20}"
    if ((${#issues[@]} > 20)); then echo "  ... (${#issues[@]} total, see the issue column of $(nm_rel "${out}"))"; fi
  fi
  if ((${#host_only[@]} > 0)); then
    echo ""
    echo "SynB0-route sessions left out of $(nm_rel "${jl_dwi}") (${#host_only[@]}): step 0 cannot"
    echo "run them in the container. Run bin/nm_0_dwi.sh for them on a native install"
    echo "(see docs/installation.md and external/README_SYNB0.md)."
    [[ -n "${jl_pre}" ]] && echo "Their step-1 lines stay in $(nm_rel "${jl_pre}")."
    printf '  %s\n' "${host_only[@]:0:20}"
    if ((${#host_only[@]} > 20)); then echo "  ... (${#host_only[@]} total, dwi_route synb0 in $(nm_rel "${out}"))"; fi
  fi
}

# skipped_note <n> <results>: the joblist summary's "already done" suffix.
skipped_note() {
  (($1 > 0)) && printf '; %d already done in %s left out, --force to include them' "$1" "$(nm_rel "$2")"
  return 0
}

_bids="" _results="" _joblist_dwi="" _joblist_anat="" _force="off"
_intermediate_template="" _nthreads_anat=""
_cohort="" _out="" _t1_name="t1.nii.gz" _dwi_name="dwi.nii.gz"

while (($#)); do
  case "$1" in
    --bids) _bids=$2; shift 2 ;;
    --results) _results=$2; shift 2 ;;
    --joblist-dwi) _joblist_dwi=$2; shift 2 ;;
    --joblist-anat) _joblist_anat=$2; shift 2 ;;
    --intermediate-template) _intermediate_template=$2; shift 2 ;;
    --nthreads-anat) _nthreads_anat=$2; shift 2 ;;
    --force) _force="on"; shift ;;
    --cohort) _cohort=$2; shift 2 ;;
    --out) _out=$2; shift 2 ;;
    --t1-name) _t1_name=$2; shift 2 ;;
    --dwi-name) _dwi_name=$2; shift 2 ;;
    -h|--help) print_help; exit 0 ;;
    *) echo "Error: unrecognized argument '$1'" >&2; print_help; exit 1 ;;
  esac
done

if [[ -n "${_bids}" && -n "${_cohort}" ]]; then
  echo "Error: --bids and --cohort are mutually exclusive" >&2
  exit 1
fi
if [[ -z "${_bids}" && ( -n "${_joblist_dwi}" || -n "${_joblist_anat}" ) ]]; then
  echo "Error: --joblist-dwi/--joblist-anat need --bids" >&2
  exit 1
fi

# --intermediate-template: only for a step-1 joblist.
_anat_extra=""
if [[ -n "${_intermediate_template}" ]]; then
  if [[ -z "${_joblist_anat}" ]]; then
    echo "Error: --intermediate-template only applies to --joblist-anat, which was not given" >&2
    exit 1
  fi
  # Fail here, not in every submitted job: the directory must be a finished
  # template (the same read-only check step 1 runs). Absolute, like the other
  # joblist paths, so a joblist runs from anywhere.
  _intermediate_template=$(nm_intermediate_template_resolve "${_intermediate_template}") || exit 1
  _anat_extra=$(printf ' --intermediate-template %q' "${_intermediate_template}")
fi

# --nthreads-anat: only for a step-1 joblist. Checked here with step 1's own
# rule, so a bad value fails now rather than in every submitted job.
if [[ -n "${_nthreads_anat}" ]]; then
  if [[ -z "${_joblist_anat}" ]]; then
    echo "Error: --nthreads-anat only applies to --joblist-anat, which was not given" >&2
    exit 1
  fi
  if [[ ! "${_nthreads_anat}" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: --nthreads-anat must be a positive integer, got '${_nthreads_anat}'" >&2
    exit 1
  fi
  _anat_extra+=" --nthreads ${_nthreads_anat}"
fi

if [[ -n "${_bids}" ]]; then
  # shellcheck source=/dev/null
  source "${NM_LIB_DIR}/lib_bids.sh"
  list_bids "${_bids}" "${_out:-inputs.tsv}" "${_results}" "${_joblist_dwi}" "${_joblist_anat}" \
    "nm_1_anat.sh" "${_anat_extra}" "${_force}"
  exit $?
fi

if [[ -z "${_cohort}" ]]; then
  echo "Error: --cohort or --bids is required" >&2
  print_help
  exit 1
fi
if [[ ! -d "${_cohort}" ]]; then
  echo "Error: --cohort directory not found: $(nm_rel "${_cohort}")" >&2
  exit 1
fi
_cohort="$(cd "${_cohort}" && pwd)"
_out="${_out:-${_cohort}/inputs.tsv}"

# Strip a known image extension (.nii.gz first -- it must be checked before
# the plain .nii case, since it also ends in a shorter valid suffix).
strip_ext() {
  local f=$1
  case "${f}" in
    *.nii.gz) echo "${f%.nii.gz}" ;;
    *.nii) echo "${f%.nii}" ;;
    *) echo "${f}" ;;
  esac
}

# Prints 1 if <dir>/<stem>.{nii.gz,nii} exists (any one extension),
# 0 otherwise.
have_any_ext() {
  local dir=$1 stem=$2 ext
  for ext in nii.gz nii; do
    [[ -f "${dir}/${stem}.${ext}" ]] && { echo 1; return; }
  done
  echo 0
}

dwi_stem=$(strip_ext "${_dwi_name}")

mkdir -p "$(dirname "${_out}")"
printf 'id\ttimepoint\tdir\tt1\tdwi\tdwi_bval\tdwi_bvec\tdwi_json\tdwi_rev\tdwi_rev_bval\tdwi_rev_bvec\tdwi_has_b0\tdwi_route\tcomplete_dwi\tcomplete_anat\n' \
  > "${_out}"

n_total=0
n_complete_dwi=0
n_complete_anat=0
n_topup=0
n_synb0=0
n_no_route=0
n_no_dwi=0
declare -a missing_t1=() missing_dwi=() missing_bval_bvec=() missing_b0=() missing_route=()

for sub_dir in "${_cohort}"/*/; do
  [[ -d "${sub_dir}" ]] || continue
  name=$(basename "${sub_dir%/}")
  # Split at the LAST underscore -- see the header comment for why.
  id=${name%_*}
  timepoint=${name##*_}
  [[ "${id}" == "${name}" ]] && continue  # no underscore at all: not <ID>_<TP>, skip

  n_total=$((n_total + 1))
  dir="${sub_dir%/}"

  t1=0; [[ -f "${dir}/${_t1_name}" ]] && t1=1

  dwi=$(have_any_ext "${dir}" "${dwi_stem}")
  dwi_bval=0; [[ -f "${dir}/${dwi_stem}.bval" ]] && dwi_bval=1
  dwi_bvec=0; [[ -f "${dir}/${dwi_stem}.bvec" ]] && dwi_bvec=1
  dwi_json=0; [[ -f "${dir}/${dwi_stem}.json" ]] && dwi_json=1

  dwi_rev=$(have_any_ext "${dir}" "${dwi_stem}_rev")
  dwi_rev_bval=0; [[ -f "${dir}/${dwi_stem}_rev.bval" ]] && dwi_rev_bval=1
  dwi_rev_bvec=0; [[ -f "${dir}/${dwi_stem}_rev.bvec" ]] && dwi_rev_bvec=1

  dwi_has_b0=0
  if ((dwi == 1 && dwi_bval == 1)); then
    for ext in nii.gz nii; do
      [[ -f "${dir}/${dwi_stem}.${ext}" ]] || continue
      if nm_dwi_first_b0 "${dir}/${dwi_stem}.bval" "${NM_DWI_B0_THRESHOLD}" > /dev/null 2>&1; then
        dwi_has_b0=1
      fi
      break
    done
  fi

  have_rev=$((dwi_rev == 1 && dwi_rev_bval == 1 && dwi_rev_bvec == 1 ? 1 : 0))
  dwi_route="-"
  if ((dwi == 1)); then
    # Route is meaningful only once a main series actually exists --
    # otherwise there is nothing to route, regardless of what a reverse
    # series or t1 might suggest (counted separately, as n_no_dwi/
    # missing_dwi below).
    if ((have_rev == 1)); then
      dwi_route="topup"
      n_topup=$((n_topup + 1))
    elif ((t1 == 1)); then
      dwi_route="synb0"
      n_synb0=$((n_synb0 + 1))
    else
      n_no_route=$((n_no_route + 1))
      missing_route+=("${id}/${timepoint}")
    fi
  else
    n_no_dwi=$((n_no_dwi + 1))
  fi

  complete_dwi=0
  if ((dwi == 1 && dwi_bval == 1 && dwi_bvec == 1 && dwi_has_b0 == 1)); then
    if [[ "${dwi_route}" == "topup" || "${dwi_route}" == "synb0" ]]; then
      complete_dwi=1
    fi
  fi
  if ((complete_dwi == 1)); then n_complete_dwi=$((n_complete_dwi + 1)); fi

  complete_anat=$((t1 == 1 && complete_dwi == 1 ? 1 : 0))
  if ((complete_anat == 1)); then n_complete_anat=$((n_complete_anat + 1)); fi

  [[ "${t1}" == 0 ]] && missing_t1+=("${id}/${timepoint}")
  [[ "${dwi}" == 0 ]] && missing_dwi+=("${id}/${timepoint}")
  if ((dwi == 1 && (dwi_bval == 0 || dwi_bvec == 0))); then
    missing_bval_bvec+=("${id}/${timepoint}")
  fi
  if ((dwi == 1 && dwi_bval == 1 && dwi_has_b0 == 0)); then
    missing_b0+=("${id}/${timepoint}")
  fi

  printf '%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%d\t%d\n' \
    "${id}" "${timepoint}" "${dir}" "${t1}" \
    "${dwi}" "${dwi_bval}" "${dwi_bvec}" "${dwi_json}" \
    "${dwi_rev}" "${dwi_rev_bval}" "${dwi_rev_bvec}" \
    "${dwi_has_b0}" "${dwi_route}" "${complete_dwi}" "${complete_anat}" \
    >> "${_out}"
done

echo "Wrote $(nm_rel "${_out}")"
echo ""
echo "=== Summary ==="
echo "subject+timepoints found : ${n_total}"
echo "route: topup             : ${n_topup}"
echo "route: synb0              : ${n_synb0}"
echo "route: neither (no rev, no t1) : ${n_no_route}"
echo "no dwi series at all      : ${n_no_dwi}"
echo "complete_dwi               : ${n_complete_dwi} / ${n_total}"
echo "complete_anat            : ${n_complete_anat} / ${n_total}"

print_list() {
  local title=$1; shift
  local items=("$@")
  if ((${#items[@]} == 0)); then return 0; fi
  echo ""
  echo "${title} (${#items[@]}):"
  printf '  %s\n' "${items[@]:0:20}"
  if ((${#items[@]} > 20)); then echo "  ... (${#items[@]} total, showing first 20)"; fi
}

print_list "Missing ${_t1_name}" "${missing_t1[@]}"
print_list "Missing ${_dwi_name} entirely" "${missing_dwi[@]}"
print_list "DWI present but missing .bval/.bvec" "${missing_bval_bvec[@]}"
print_list "DWI+bval present but no b0 (no b-value < ${NM_DWI_B0_THRESHOLD})" "${missing_b0[@]}"
print_list "Neither topup nor synb0 route available (no reverse series, no ${_t1_name})" "${missing_route[@]}"
