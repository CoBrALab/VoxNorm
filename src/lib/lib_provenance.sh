#!/usr/bin/env bash
# lib_provenance.sh — nm_write_provenance(): what produced this subject?
#
# Not meant to be executed. Sourced at the end of nm_config.sh.
#
# Writes two files into a subject's <QC_DIR> directory -- NM_QC_DIR,
# defaulting to src/lib/lib_paths.sh's NM_SUBDIR_QC_ANAT
# (qc/anat/); nm_0_dwi.sh points it at
# NM_SUBDIR_QC_DWI (qc/dwi/) instead, so the DWI and anatomical
# orchestrators never share a directory even when pointed at the same TP
# root:
#
#   provenance.txt   human-readable, for a reader six months from now
#   provenance.tsv   machine-readable, for aggregating across a cohort
#
# ---------------------------------------------------------------------------
# PROBE DEPTH
# ---------------------------------------------------------------------------
#
#   NM_PROVENANCE=off    write nothing
#                      light  (default) probe the anchor tools that can report
#                             a version, record manifest-pinned values for the
#                             rest. ~1 s.
#                      full   additionally pip-freeze the venvs. ~15 s.
#
# A version that could not be probed is recorded as `declared` rather than
# `probed`, so the record always distinguishes what was verified from what
# was assumed. Several tools have no --version, so some rows are
# necessarily `declared`.

# Version of nm_pipeline itself. CalVer tags (YYYY.MM.DD); --always so a clone with
# no tags still records something usable, --dirty so uncommitted edits are
# visible in the record rather than silently misattributed to the last commit.
nm_version() {
  local v
  if ! v=$(_nm_git describe --tags --always --dirty); then v=$(_nm_stamp 1); fi
  printf '%s\n' "${v:-unknown}"
}

nm_git_commit() {
  local c
  if ! c=$(_nm_git rev-parse HEAD); then c=$(_nm_stamp 2); fi
  printf '%s\n' "${c:-unknown}"
}

nm_git_dirty() {
  local s
  if s=$(_nm_git status --porcelain); then
    [[ -n "${s}" ]] && printf 'yes\n' || printf 'no\n'
  else
    s=$(_nm_stamp 3)
    printf '%s\n' "${s:-unknown}"
  fi
}

# git in NM_ROOT; fails quietly when git or the repository is missing. Called
# only as an `if` condition, so a failure does not fire the ERR trap.
_nm_git() {
  command -v git >/dev/null 2>&1 || return 1
  (cd "${NM_ROOT}" 2>/dev/null && git "$@" 2>/dev/null)
}

# Line N of NM_ROOT/.nm_version (version, commit, dirty): the container image
# has no git, so its build writes the values there.
_nm_stamp() {
  if [[ -f "${NM_ROOT}/.nm_version" ]]; then sed -n "${1}p" "${NM_ROOT}/.nm_version"; fi
}

# Joins argv into one space-separated line, quoting anything containing
# whitespace. A local IFS is essential: every stage script sets IFS=$'\n\t',
# under which "${array[*]}" joins with NEWLINES. That silently corrupted the
# TSV -- a multi-line value inside a row truncates the field at the first
# newline and breaks every downstream parser.
nm_provenance_join_argv() {
  local IFS=' '
  local out="" a
  for a in "$@"; do
    if [[ "${a}" =~ [[:space:]] ]]; then
      out+="'${a}' "
    else
      out+="${a} "
    fi
  done
  printf '%s\n' "${out% }"
}

# Usage: nm_write_provenance <outdir> [argv...]
nm_write_provenance() {
  local outdir=$1; shift
  local argv=("$@")

  [[ "${NM_PROVENANCE:-light}" == "off" ]] && return 0
  [[ -d "${outdir}" ]] || return 0

  local qcdir="${outdir}/${NM_QC_DIR:-${NM_SUBDIR_QC_ANAT}}"
  mkdir -p "${qcdir}"
  local txt="${qcdir}/provenance.txt"
  local tsv="${qcdir}/provenance.tsv"
  local depth="${NM_PROVENANCE:-light}"
  local now; now=$(date -Is)

  # --- human-readable -------------------------------------------------------
  {
    echo "nm_pipeline provenance"
    echo "=================="
    echo ""
    echo "nm_pipeline version   : $(nm_version)"
    echo "git commit        : $(nm_git_commit)"
    echo "working tree dirty: $(nm_git_dirty)"
    echo "written           : ${now}"
    echo "probe depth       : ${depth}"
    echo ""
    echo "Host"
    echo "----"
    echo "hostname          : $(hostname 2>/dev/null || echo unknown)"
    echo "os                : $(uname -sr 2>/dev/null || echo unknown)"
    echo "user              : ${USER:-unknown}"
    echo "slurm job id      : ${SLURM_JOB_ID:-none}"
    echo "cpus              : $(nm_nthreads)"
    echo ""
    echo "Environment"
    echo "-----------"
    echo "mode              : ${NM_ENV_MODE:-unknown}"
    if [[ "${NM_ENV_MODE:-}" == "modules" ]]; then
      echo "module list       : ${NM_MODULE_LIST_STR:-}"
    fi
    echo "python            : ${NM_PYTHON:-<not activated>}"
    echo ""
    if ((${#argv[@]} > 0)); then
      echo "Invocation"
      echo "----------"
      nm_provenance_join_argv "${argv[@]}"
      echo ""
    fi
    echo "Non-default NM_* settings"
    echo "------------------------------"
    nm_provenance_nondefault_vars || echo "(none)"
    echo ""
    echo "Tools"
    echo "-----"
    printf '%-46s %-16s %-14s %s\n' "NAME" "PROVIDER" "VERSION" "SOURCE"
    nm_deps_emit_tsv --probe \
      | awk -F'\t' 'NR>1 && $2=="bin" {printf "%-46s %-16s %-14s %s\n", $1, $3, $7, $8}'
    echo ""
    echo "Note: 'declared' means the manifest's pinned value -- the tool cannot"
    echo "report its own version (ANTs binaries have no --version). 'probed'"
    echo "means the tool was asked and answered."
  } > "${txt}"

  # --- machine-readable -----------------------------------------------------
  {
    printf 'key\tvalue\n'
    printf 'nm_version\t%s\n'  "$(nm_version)"
    printf 'git_commit\t%s\n'       "$(nm_git_commit)"
    printf 'git_dirty\t%s\n'        "$(nm_git_dirty)"
    printf 'written\t%s\n'          "${now}"
    printf 'probe_depth\t%s\n'      "${depth}"
    printf 'hostname\t%s\n'         "$(hostname 2>/dev/null || echo unknown)"
    printf 'os\t%s\n'               "$(uname -sr 2>/dev/null || echo unknown)"
    printf 'slurm_job_id\t%s\n'     "${SLURM_JOB_ID:-none}"
    printf 'nthreads\t%s\n'         "$(nm_nthreads)"
    printf 'env_mode\t%s\n'         "${NM_ENV_MODE:-unknown}"
    printf 'module_list\t%s\n'      "${NM_MODULE_LIST_STR:-}"
    printf 'argv\t%s\n'             "$(nm_provenance_join_argv "${argv[@]:-}")"
    printf '\n'
    nm_deps_emit_tsv --probe
  } > "${tsv}"

  if [[ "${depth}" == "full" ]]; then
    nm_provenance_full "${outdir}"
  fi
}

# Every NM_* variable whose value differs from what nm_config.sh
# would have chosen on its own. This is the half of the record that explains
# why two subjects processed by the same commit came out different.
nm_provenance_nondefault_vars() {
  local defaults current
  # Serialise every NM_* variable with `declare -p` in BOTH a pristine
  # environment and this one, then diff the serialisations. Comparing with
  # ${!v} instead would read only element 0 of an array, which made every
  # array in nm_config.sh (NM_DEPS, NM_MARKER_NAMES, ...) look
  # permanently overridden.
  #
  # `declare -p` flags are normalised away (-x vs --) because exporting is not
  # a value difference.
  defaults=$(env -i HOME="${HOME}" PATH="${PATH}" bash -c \
    "source '${NM_ROOT}/bin/nm_config.sh' >/dev/null 2>&1
     for v in \$(compgen -v | grep '^NM_' | sort); do
       declare -p \"\$v\" 2>/dev/null | sed 's/^declare -[a-zA-Z-]* //'
     done" 2>/dev/null)

  current=$(for v in $(compgen -v | grep '^NM_' | sort); do
              declare -p "$v" 2>/dev/null | sed 's/^declare -[a-zA-Z-]* //'
            done)

  local diff_out
  diff_out=$(comm -13 <(printf '%s\n' "${defaults}" | sort) \
                      <(printf '%s\n' "${current}"  | sort) 2>/dev/null \
             | grep -vE '^NM_(ENV_READY|ENV_MODE|PYTHON|ROOT_DIR|MODULE_LIST|D_[A-Z0-9_]+|QC_TAG|QC_FILE|CURRENT_STAGE)=')

  if [[ -n "${diff_out}" ]]; then
    printf '%s\n' "${diff_out}"
    return 0
  fi
  return 1
}

# Expensive extras: exact package lists for both Python environments and R.
nm_provenance_full() {
  local outdir=$1
  {
    echo ""
    echo "Full package inventory (NM_PROVENANCE=full)"
    echo "================================================"
    local venv
    for venv in "${NM_DWI_VENV:-}" "${NM_COMBAT_VENV:-}" "${NM_NM_VENV:-}"; do
      [[ -x "${venv}/bin/python" ]] || continue
      echo ""
      echo "--- ${venv}"
      # `uv venv` does not install pip, so `python -m pip freeze` fails in a
      # normally-built nm_pipeline venv. Try uv first, then pip, then read the
      # dist-info directories directly -- that last one always works because
      # it is just the filesystem.
      if command -v uv >/dev/null 2>&1 && uv pip freeze --python "${venv}/bin/python" 2>/dev/null | grep -q .; then
        uv pip freeze --python "${venv}/bin/python" 2>/dev/null
      elif "${venv}/bin/python" -m pip freeze 2>/dev/null | grep -q .; then
        "${venv}/bin/python" -m pip freeze 2>/dev/null
      else
        find "${venv}/lib" -maxdepth 2 -name '*.dist-info' -printf '%f\n' 2>/dev/null \
          | sed 's/\.dist-info$//; s/-\([0-9]\)/==\1/' | sort
      fi
    done
  } >> "${outdir}/${NM_QC_DIR:-${NM_SUBDIR_QC_ANAT}}/provenance.txt"
}
