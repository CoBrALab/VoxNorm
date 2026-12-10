#!/usr/bin/env bash
# lib_bids.sh — --bids mode: turn a BIDS dataset into the values of the
# existing per-subject flags.
#
# Not meant to be executed. Sourced by the orchestrators that take --bids
# (nm_0_dwi.sh, nm_1_anat.sh) and by the input
# lister. The BIDS rules themselves (which file is the main DWI series,
# sidecar inheritance, ...) live in nm_bids.py, the single place both
# the pipeline and the lister read them from; this file only fills the
# orchestrator's variables from its answers.
#
# Contract: every nm_bids_fill_* function sets ONLY the orchestrator
# variables the user left empty (_dwi, _bval, _pe_dir, _t1, _fa, ...), so an
# explicit flag always wins over what the dataset says. Every value filled
# is also recorded in NM_BIDS_RESOLVED, which
# nm_bids_write_resolution writes to logs/bids_resolution.tsv once the
# output directory exists. All functions return 1 after printing their own
# error message; call them as `if ! nm_bids_fill_... ; then exit 1; fi`
# so the ERR trap does not add a second, less useful message.
#
# nm_bids_fill_dwi needs lib_dwi.sh (nm_dwi_pe_from_bids).

NM_BIDS_RESOLVED=()

# Runs a nm_bids.py subcommand and loads its key<TAB>value output into
# the associative array named by $1. `note` lines accumulate, one per line.
_nm_bids_query() {
  local -n _nm_bids_q=$1
  shift
  local out k v
  out=$(python3 -I "${NM_LIB_DIR}/nm_bids.py" "$@") || return 1
  _nm_bids_q=()
  while IFS=$'\t' read -r k v; do
    [[ -z "${k}" ]] && continue
    if [[ "${k}" == "note" ]]; then
      _nm_bids_q["note"]+="${v}"$'\n'
    else
      _nm_bids_q[${k}]="${v}"
    fi
  done <<< "${out}"
}

# Fills variable $1 with $2 if it is empty, and records where the value came
# from. Records an explicit value as such, so the log shows every input.
_nm_bids_fill() {
  local var=$1 value=$2 source=$3
  if [[ -n "${!var}" ]]; then
    NM_BIDS_RESOLVED+=("${var#_}"$'\t'"${!var}"$'\t'"explicit flag")
  elif [[ -n "${value}" ]]; then
    printf -v "${var}" '%s' "${value}"
    NM_BIDS_RESOLVED+=("${var#_}"$'\t'"${value}"$'\t'"${source}")
  fi
}

# Usage: label=$(nm_bids_label 123S4567 sub)   # -> sub-123S4567
# Accepts the label with or without its prefix.
nm_bids_label() {
  local value=$1 prefix=$2 bare
  bare=${value#"${prefix}-"}
  if [[ ! "${bare}" =~ ^[A-Za-z0-9]+$ ]]; then
    echo "Error: '${value}' is not a valid BIDS ${prefix} label (letters and digits only, optional '${prefix}-' prefix)" >&2
    return 1
  fi
  printf '%s-%s\n' "${prefix}" "${bare}"
}

# Checks --bids points at a dataset; prints its absolute path.
nm_bids_root() {
  local bids=$1
  if [[ ! -f "${bids}/dataset_description.json" ]]; then
    echo "Error: --bids $(nm_rel "${bids}") is not a BIDS dataset (no dataset_description.json)" >&2
    return 1
  fi
  (cd "${bids}" && pwd)
}

# Fills one DWI series' companions and phase-encoding metadata from its
# (inherited) sidecar. $1 is "" for the main series or "_rev" for the reverse.
_nm_bids_fill_series() {
  local bids=$1 sfx=$2 image=$3
  local -A meta=()
  local pe_var="_pe_dir${sfx}" ro_var="_readout_time${sfx}" label="main"
  [[ -n "${sfx}" ]] && label="reverse"

  _nm_bids_query meta sidecar "${bids}" "${image}" || return 1
  _nm_bids_fill "_bval${sfx}" "${meta[bval]}" "BIDS"
  _nm_bids_fill "_bvec${sfx}" "${meta[bvec]}" "BIDS"
  _nm_bids_fill "_json${sfx}" "${meta[json]}" "BIDS"

  if [[ -z "${!pe_var}" ]]; then
    if [[ -z "${meta[pe]}" ]]; then
      echo "Error: ${label} DWI series $(nm_rel "${image}"): ${meta[pe_detail]}." >&2
      echo "  --bids mode takes the phase-encoding direction from the sidecar's PhaseEncodingDirection." >&2
      echo "  Pass --pe-dir${sfx:+-rev} explicitly if you know it." >&2
      return 1
    fi
    _nm_bids_fill "${pe_var}" "$(nm_dwi_pe_from_bids "${meta[pe]}")" \
      "BIDS PhaseEncodingDirection ${meta[pe]}"
  else
    # An explicit --pe-dir that disagrees with the sidecar is reported by
    # the orchestrator's existing nm_dwi_check_pe_json.
    _nm_bids_fill "${pe_var}" "" ""
  fi

  if [[ -z "${!ro_var}" ]]; then
    if [[ -n "${meta[readout]}" ]]; then
      _nm_bids_fill "${ro_var}" "${meta[readout]}" "BIDS TotalReadoutTime"
    elif [[ -z "${sfx}" ]]; then
      echo "WARNING: no TotalReadoutTime in the sidecar of $(nm_rel "${image}");" \
           "using the default ${NM_DWI_READOUT_TIME} s." >&2
    fi
  else
    _nm_bids_fill "${ro_var}" "" ""
  fi
}

# Usage: nm_bids_fill_dwi <bids> <sub-X> <ses-Y> <no_rev on|off>
# Sets _dwi, _dwi_rev and, for each series, bval/bvec/json/pe_dir/readout_time.
# With an explicit --dwi, the dataset's series selection is skipped and the
# reverse scan is only what --dwi-rev gives.
nm_bids_fill_dwi() {
  local bids=$1 sub=$2 ses=$3 no_rev=$4
  local -A sel=()

  if [[ -z "${_dwi}" ]]; then
    _nm_bids_query sel dwi "${bids}" "${sub}" "${ses}" || return 1
    _nm_bids_fill _dwi "${sel[dwi]}" "BIDS"
    if [[ "${no_rev}" != "on" ]]; then
      _nm_bids_fill _dwi_rev "${sel[dwi_rev]}" "BIDS"
    fi
    if [[ -n "${sel[note]:-}" ]]; then
      printf 'Note: %s' "${sel[note]}"
    fi
  else
    _nm_bids_fill _dwi "" ""
    _nm_bids_fill _dwi_rev "" ""
  fi

  _nm_bids_fill_series "${bids}" "" "${_dwi}" || return 1
  if [[ -n "${_dwi_rev}" ]]; then
    _nm_bids_fill_series "${bids}" "_rev" "${_dwi_rev}" || return 1
  fi
}

# Usage: nm_bids_fill_anat <bids> <sub-X> <ses-Y> t1
# Fills _t1 from anat/. A missing image is left empty -- the
# caller's own required-argument check reports it -- but two candidates for
# an image the caller asked for is an error.
nm_bids_fill_anat() {
  local bids=$1 sub=$2 ses=$3 key suffix
  shift 3
  local -A anat=()
  _nm_bids_query anat anat "${bids}" "${sub}" "${ses}" || return 1
  for key in "$@"; do
    local var="_${key}"
    if [[ -z "${!var}" && -n "${anat[${key}_error]:-}" ]]; then
      echo "Error (BIDS): ${anat[${key}_error]}" >&2
      return 1
    fi
    case "${key}" in t1) suffix=T1w ;; esac
    _nm_bids_fill "${var}" "${anat[${key}]:-}" "BIDS anat/*_${suffix}"
  done
}

# Usage: nm_bids_fill_dwi_maps <tp_root>
# Fills _fa/_md and _icvf/_isovf/_od from nm_0_dwi.sh's output
# in the same <out>/sub-X/ses-Y/ root. FA is required (stage 1 cannot run
# without it); the NODDI maps are used when present.
nm_bids_fill_dwi_maps() {
  local root=$1
  local dti="${root}/${NM_SUBDIR_DTI}" noddi="${root}/${NM_SUBDIR_NODDI}"
  local var file
  for var in fa md; do
    file="${dti}/dti_${var^^}.nii.gz"
    [[ -f "${file}" ]] || file=""
    _nm_bids_fill "_${var}" "${file}" "nm_0_dwi.sh output"
  done
  for var in icvf isovf od; do
    file="${noddi}/noddi_${var^^}.nii.gz"
    [[ -f "${file}" ]] || file=""
    _nm_bids_fill "_${var}" "${file}" "nm_0_dwi.sh output"
  done
  if [[ -z "${_fa}" ]]; then
    echo "Error: no FA map at $(nm_rel "${dti}/dti_FA.nii.gz")." >&2
    echo "  Run nm_0_dwi.sh with the same --bids/--id/--timepoint/--out first" >&2
    echo "  (or point --dwi-out at the --out it used), or pass --fa (and --md/--icvf/" >&2
    echo "  --isovf/--od) explicitly." >&2
    return 1
  fi
}

# Usage: nm_bids_write_resolution <tp_root> <stage>
# Appends what --bids resolved (and what was given explicitly) to
# logs/bids_resolution.tsv: date, stage, role, value, source.
nm_bids_write_resolution() {
  local root=$1 stage=$2 log entry now
  log="${root}/${NM_SUBDIR_LOGS}/bids_resolution.tsv"
  now=$(date -Is)
  mkdir -p "$(dirname "${log}")"
  [[ -f "${log}" ]] || printf 'date\tstage\trole\tvalue\tsource\n' > "${log}"
  for entry in "${NM_BIDS_RESOLVED[@]}"; do
    printf '%s\t%s\t%s\n' "${now}" "${stage}" "${entry}" >> "${log}"
  done
}

# Prints the resolved inputs, for the run's stdout/log.
nm_bids_print_resolution() {
  local entry role value source
  echo "Inputs resolved from BIDS:"
  for entry in "${NM_BIDS_RESOLVED[@]}"; do
    IFS=$'\t' read -r role value source <<< "${entry}"
    printf '  %-14s %s  (%s)\n' "${role}" "$(nm_rel "${value}")" "${source}"
  done
}

# Usage: nm_bids_write_derivative_description <out> <bids>
# Writes <out>/dataset_description.json once, marking the results folder as
# a BIDS derivatives dataset. Never overwrites: parallel jobs race to create
# it, and whichever lands first is kept.
nm_bids_write_derivative_description() {
  local out=$1 bids=$2 dest tmp
  dest="${out%/}/dataset_description.json"
  [[ -e "${dest}" ]] && return 0
  mkdir -p "${out}"
  tmp=$(mktemp "${dest}.XXXXXX")
  python3 -I -c '
import json, sys
json.dump({
    "Name": "nm_pipeline derivatives",
    "BIDSVersion": "1.10.0",
    "DatasetType": "derivative",
    "GeneratedBy": [{"Name": "nm_pipeline", "Version": sys.argv[1]}],
    "SourceDatasets": [{"URL": "file://" + sys.argv[2]}],
}, sys.stdout, indent=2)
print()' "$(nm_version)" "${bids}" > "${tmp}"
  # mv -n exits 1 when it does not replace dest (coreutils >= 9.2), which is
  # the expected outcome for every job that loses the race.
  mv -n "${tmp}" "${dest}" 2>/dev/null || [[ -e "${dest}" ]]
  rm -f "${tmp}"
}
