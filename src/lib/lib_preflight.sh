#!/usr/bin/env bash
# lib_preflight.sh — nm_preflight(), the runtime "is everything here?" check.
#
# Not meant to be executed. Sourced at the end of nm_config.sh (after
# nm_dependencies.sh and lib_env.sh, both of which it needs), so every
# entry point can call nm_preflight as a function immediately after
# nm_setup_env.
#
# nm_preflight.sh at the repo root is the standalone CLI wrapper around
# this. The function lives here rather than there because config.sh cannot
# source the CLI script -- the CLI script sources config.sh, and that would be
# circular.
#
# Cost is roughly 100 ms. What it buys: a missing template currently fails 40
# minutes into stage a04, and a clean-shell run fails at the first missing
# tool. Both become an immediate, complete list instead.

# True unless this is an x86-64 Linux CPU that lacks the avx flag. Anything we
# cannot check (no /proc/cpuinfo, another architecture) passes.
nm_cpu_has_avx() {
  [[ "$(uname -m)" == "x86_64" && -r /proc/cpuinfo ]] || return 0
  grep -qw avx /proc/cpuinfo
}

nm_preflight() {
  local stages="all" want_versions=off want_tsv=off quiet=off

  while (($#)); do
    case "$1" in
      --stages)   stages=$2; shift 2 ;;
      --all)      stages="all"; shift ;;
      --versions) want_versions=on; shift ;;
      --tsv)      want_tsv=on; want_versions=on; shift ;;
      --quiet)    quiet=on; shift ;;
      -h|--help)
        cat <<'USAGE'
Checks that every tool and data file the requested stages need is present.

Usage: nm_preflight [--stages a01,a02,d03|--all] [--versions] [--tsv] [--quiet]

  --stages LIST   only check what these stages need (default: --all)
  --all           check everything in the manifest
  --versions      also print the resolved version of each tool
  --tsv           machine-readable output (implies --versions)
  --quiet         print nothing on success

Exit status: 0 everything present, 1 something required is missing.
USAGE
        return 0 ;;
      *) echo "nm_preflight: unrecognized argument '$1'" >&2; return 1 ;;
    esac
  done

  local mode
  mode="$(nm_detect_env_mode)"

  # Expand the requested stage list into the set of things to check.
  local -a stage_list
  if [[ "${stages}" == "all" ]]; then
    stage_list=("all")
  else
    local IFS=','
    read -r -a stage_list <<< "${stages}"
  fi

  # SynthSeg's TensorFlow (stage a01) needs AVX: on an x86-64 CPU without it,
  # `import tensorflow` dies with SIGILL ("Illegal instruction"). The
  # dependency rows below cannot express a CPU requirement, so check it here.
  local s
  for s in "${stage_list[@]}"; do
    nm_deps_stage_matches "a01" "${s}" || continue
    if ! nm_cpu_has_avx; then
      echo "Error: this CPU has no AVX. SynthSeg (stage a01) would crash with" \
        "'Illegal instruction'. Run on a machine with AVX." >&2
      return 1
    fi
    break
  done

  local -a missing_bins=() missing_files=() found_rows=()
  local rec name kind provider pinned probe stg req notes
  local -A seen=()

  for rec in "${NM_DEPS[@]}"; do
    [[ -z "${rec// }" ]] && continue
    nm_deps_parse "${rec}" name kind provider pinned probe stg req notes
    nm_deps_is_required "${req}" "${mode}" || continue

    # Does any requested stage need this row?
    local wanted=off s
    for s in "${stage_list[@]}"; do
      if nm_deps_stage_matches "${stg}" "${s}"; then wanted=on; break; fi
    done
    [[ "${wanted}" == "on" ]] || continue

    # Only check things that are actually resolvable at runtime. Python
    # libraries live inside venvs that may not be built yet;
    # checking them here would make preflight fail for reasons the user cannot
    # act on from this message. The venv activator reports those instead.
    case "${kind}" in
      bin)
        [[ -n "${seen[bin:$name]:-}" ]] && continue
        seen[bin:$name]=1
        if command -v "${name}" >/dev/null 2>&1; then
          found_rows+=("${name}|${provider}|${pinned}|${probe}")
        else
          missing_bins+=("${name}  (${provider})")
        fi
        ;;
      datafile)
        [[ -n "${seen[file:$name]:-}" ]] && continue
        seen[file:$name]=1
        local path=""
        # A datafile row's `name` is either a NM_* variable holding the
        # path, or a literal filename resolved against a provider's root.
        if [[ "${name}" == NM_* ]]; then
          path="${!name:-}"
        elif [[ "${name}" == "b02b0.cnf" ]]; then
          path="${FSLDIR:-}/etc/flirtsch/b02b0.cnf"
        fi
        # Only check absolute paths. A relative value means the consuming tool
        # resolves it itself against its own install dir. nm_pipeline never
        # resolves such a value, so nm_pipeline cannot meaningfully check it, and
        # asserting -e against $PWD is a false failure.
        [[ -z "${path}" || "${path}" != /* ]] && continue
        if [[ -e "${path}" ]]; then
          found_rows+=("${name}|${provider}|${pinned}|-")
        else
          missing_files+=("${name} -> $(nm_rel "${path}")")
        fi
        ;;
    esac
  done

  # --- TSV output -----------------------------------------------------------
  if [[ "${want_tsv}" == "on" ]]; then
    printf 'name\tprovider\tpinned\tinstalled\tverified\tstatus\n'
    local row n p pin pr installed verified
    for row in "${found_rows[@]}"; do
      IFS='|' read -r n p pin pr <<< "${row}"
      installed="${pin}"; verified="declared"
      if [[ -n "${pr}" && "${pr}" != "-" ]] && declare -F "${pr}" >/dev/null 2>&1; then
        # sed -n '1p' + `|| true`, not head -1 -- avoids both a SIGPIPE-under-
        # pipefail abort AND an abort when the probed tool is simply absent
        # (e.g. exit 127) -- see nm_dependencies.sh's probe functions'
        # header comment and nm_deps_emit_tsv's matching call site.
        local probed; probed="$("${pr}" 2>/dev/null | sed -n '1p')" || true
        [[ -n "${probed}" ]] && { installed="${probed}"; verified="probed"; }
      fi
      printf '%s\t%s\t%s\t%s\t%s\tOK\n' "${n}" "${p}" "${pin}" "${installed}" "${verified}"
    done
    local m
    for m in "${missing_bins[@]}"; do printf '%s\t-\t-\t-\t-\tMISSING\n' "${m%% *}"; done
    for m in "${missing_files[@]}"; do printf '%s\t-\t-\t-\t-\tMISSING\n' "${m%% *}"; done
    (( ${#missing_bins[@]} + ${#missing_files[@]} == 0 )) && return 0 || return 1
  fi

  # --- Success --------------------------------------------------------------
  if (( ${#missing_bins[@]} + ${#missing_files[@]} == 0 )); then
    if [[ "${quiet}" != "on" ]]; then
      echo "nm_pipeline preflight OK  [mode: ${mode}]  ${#found_rows[@]} dependencies resolved (stages: ${stages})"
      if [[ "${want_versions}" == "on" ]]; then
        local row n p pin pr installed tag
        for row in "${found_rows[@]}"; do
          IFS='|' read -r n p pin pr <<< "${row}"
          installed="${pin}"; tag="declared"
          if [[ -n "${pr}" && "${pr}" != "-" ]] && declare -F "${pr}" >/dev/null 2>&1; then
            # sed -n '1p' + `|| true` -- see the other occurrence of this
            # comment a few lines up in this same file.
            local probed; probed="$("${pr}" 2>/dev/null | sed -n '1p')" || true
            [[ -n "${probed}" ]] && { installed="${probed}"; tag="probed"; }
          fi
          printf '  %-46s %-16s %-12s %s\n' "${n}" "${p}" "${installed}" "${tag}"
        done
      fi
    fi
    return 0
  fi

  # --- One consolidated failure ---------------------------------------------
  # Style follows nm_require_outputs: list everything, then say what to
  # do about it, keyed to the environment we actually detected.
  {
    echo "Error: nm_pipeline cannot run -- required dependencies are missing."
    echo ""
    if ((${#missing_bins[@]} > 0)); then
      echo "Missing executables (${#missing_bins[@]}):"
      printf '  %s\n' "${missing_bins[@]}"
      echo ""
    fi
    if ((${#missing_files[@]} > 0)); then
      echo "Missing data files (${#missing_files[@]}):"
      printf '  %s\n' "${missing_files[@]}"
      echo ""
    fi
    echo "Detected environment: ${mode}"
    case "${mode}" in
      modules)
        echo "  Your module list did not provide these:"
        echo "    NM_MODULE_LIST_STR=\"${NM_MODULE_LIST_STR}\""
        echo "  Check the module names are right for this system, or set"
        echo "  NM_MODULE_LIST_STR to whatever your site uses."
        ;;
      container)
        echo "  This image is incomplete -- it should have been built with all of"
        echo "  these present. Rebuild it; container/*.def asserts the full list at"
        echo "  build time precisely so this cannot reach a user."
        ;;
      manual)
        echo "  nm_pipeline expects these on PATH. Put them on PATH, or load them"
        echo "  from your module system with NM_ENV_MODE=modules and"
        echo "  NM_MODULE_LIST_STR=\"<module names>\"."
        ;;
    esac
    if ((${#missing_files[@]} > 0)); then
      echo ""
      echo "  A missing templates/ file means an incomplete clone. A missing FSL"
      echo "  file means FSLDIR is unset or wrong. A missing external asset is"
      echo "  listed in docs/installation.md (External assets)."
    fi
  } >&2
  return 1
}

