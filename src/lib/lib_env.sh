#!/usr/bin/env bash
# lib_env.sh — all environment setup for nm_pipeline: which tools to bring onto
# PATH, which Python environment to activate, and how many threads to use.
#
# Not meant to be executed. It is sourced automatically at the END of
# nm_config.sh, so every script that already does
#
#   source .../nm_config.sh
#
# gets these functions for free. There are deliberately ZERO new `source`
# lines anywhere in the pipeline as a result.
#
# ---------------------------------------------------------------------------
# THREE ENVIRONMENTS
# ---------------------------------------------------------------------------
#
# nm_pipeline has to run in three places, and this file is the only one that knows
# the difference:
#
#   container  inside the nm_pipeline image. Detected via APPTAINER_CONTAINER /
#              SINGULARITY_CONTAINER / NM_IN_CONTAINER. Setup is a no-op.
#   manual     the default on a host: the tools are already on PATH. Setup is
#              a no-op; nm_preflight.sh catches a missing tool.
#   modules    opt-in (NM_ENV_MODE=modules): setup runs
#              `module load $NM_MODULE_LIST_STR`.
#
# Set NM_ENV_MODE=modules|container|manual to override detection.

# ---------------------------------------------------------------------------
# Module list
# ---------------------------------------------------------------------------
#
# Used only in modules mode. Bash arrays do not survive `export`, so the list
# is a space-separated string:
#
#   export NM_ENV_MODE=modules NM_MODULE_LIST_STR="mysite/ants mysite/fsl"
#
# Splitting is done with an explicit local IFS. This is not paranoia: every
# stage script sets `IFS=$'\n\t'`, under which a bare unquoted expansion would
# NOT split on spaces and the whole list would become one bogus module name.

: "${NM_MODULE_LIST_STR:=}"
export NM_MODULE_LIST_STR

nm_module_list() {
  local IFS=' '
  read -r -a NM_MODULE_LIST <<< "${NM_MODULE_LIST_STR}"
}

# ---------------------------------------------------------------------------
# Mode detection
# ---------------------------------------------------------------------------

nm_detect_env_mode() {
  if [[ -n "${NM_ENV_MODE:-}" ]]; then
    printf '%s\n' "${NM_ENV_MODE}"
    return 0
  fi
  if [[ -n "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}${NM_IN_CONTAINER:-}" ]]; then
    printf 'container\n'
  else
    printf 'manual\n'
  fi
}

# ---------------------------------------------------------------------------
# The one entry point every script calls
# ---------------------------------------------------------------------------
#
# Idempotent. Stage scripts are invoked by orchestrators that have already run
# this, so `module load` must not run again in each stage. NM_ENV_READY
# is exported, so children inherit the already-mutated PATH/LD_LIBRARY_PATH and
# correctly skip the reload. A stage script run standalone still sets up normally,
# because it starts with the flag unset.

nm_setup_env() {
  if [[ "${NM_ENV_READY:-0}" == "1" ]]; then
    return 0
  fi

  NM_ENV_MODE="$(nm_detect_env_mode)"
  export NM_ENV_MODE

  case "${NM_ENV_MODE}" in
    modules)
      nm_module_list
      if ((${#NM_MODULE_LIST[@]} == 0)); then
        echo "Error: NM_ENV_MODE=modules needs NM_MODULE_LIST_STR (space-separated module names)" >&2
        return 1
      fi
      if ! command -v module >/dev/null 2>&1; then
        echo "Error: NM_ENV_MODE=modules, but no 'module' command is available" >&2
        return 1
      fi
      module load "${NM_MODULE_LIST[@]}" || return 1
      ;;
    container|manual)
      # Tools are expected to be on PATH already. nm_preflight.sh is
      # what turns a wrong expectation into a fast, readable failure.
      ;;
    *)
      echo "Error: unknown NM_ENV_MODE '${NM_ENV_MODE}' (expected modules|container|manual)" >&2
      return 1
      ;;
  esac

  nm_apply_thread_env
  nm_apply_cache_env
  NM_ENV_READY=1
  export NM_ENV_READY
}


# ---------------------------------------------------------------------------
# Thread control
# ---------------------------------------------------------------------------
#
# One definition of the thread count, for every tool that takes one.

nm_nthreads() {
  printf '%s\n' "${NM_NTHREADS:-${SLURM_CPUS_PER_TASK:-$(nproc)}}"
}

# Sets the thread count for this process and everything it starts: checks that
# <n> is a positive integer, exports NM_NTHREADS, and applies it to OpenMP,
# numexpr and ITK at once (so it takes effect even after nm_setup_env).
# Usage: nm_set_nthreads <n>
nm_set_nthreads() {
  if [[ ! "${1:-}" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: the thread count (--nthreads or NM_NTHREADS) must be a positive integer, got '${1:-}'" >&2
    return 1
  fi
  export NM_NTHREADS="$1"
  nm_apply_thread_env
}

nm_apply_thread_env() {
  local n
  n="$(nm_nthreads)"
  export OMP_NUM_THREADS="${n}"
  export NUMEXPR_MAX_THREADS="${n}"
  # ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS was not set anywhere before. ANTs is
  # non-deterministic across thread counts, so leaving it unset made the
  # host-vs-container comparison in Phase 4 unreproducible for reasons that
  # had nothing to do with the container.
  export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${n}"
}

# ---------------------------------------------------------------------------
# Cache directories (arviz / matplotlib / pytensor / numba)
# ---------------------------------------------------------------------------
#
# Several of the nm venv's dependencies write small cache/stamp files
# straight to $HOME by default: arviz stamps a once-a-day "still refactoring"
# warning to ~/.cache/arviz, matplotlib caches fonts to ~/.cache/matplotlib,
# numba JIT-caches to a path next to its cache config, and pytensor (pymc's
# backend -- the actual normative-model fitting in n01_transfer_models.py)
# compiles C extensions into ~/.pytensor. None of them consult
# NM_TMPDIR_ROOT or anything else nm_pipeline already sets. That is harmless
# on a login node, but on this cluster $HOME is mounted READ-ONLY on compute
# nodes, so the first `import arviz` inside a qbatch job (transitively pulled
# in by pcntoolkit) dies on that stamp-file write with a permission error --
# surfacing as "pcntoolkit is not importable", a red herring: the venv is
# fine, only the incidental cache write failed. Point all of these at one
# writable, scratch-backed directory instead, once, here.
: "${NM_CACHE_DIR:=${NM_DATA_DIR:-${NM_ROOT}/data}/scratch/cache}"
export NM_CACHE_DIR

nm_apply_cache_env() {
  mkdir -p "${NM_CACHE_DIR}"
  export XDG_CACHE_HOME="${NM_CACHE_DIR}"
  export MPLCONFIGDIR="${NM_CACHE_DIR}/matplotlib"
  export NUMBA_CACHE_DIR="${NM_CACHE_DIR}/numba"
  # pytensor ignores XDG_CACHE_HOME entirely -- only PYTENSOR_FLAGS or
  # ~/.pytensorrc override its default ~/.pytensor. Don't clobber a value the
  # user set deliberately. A shared compiledir across the concurrent array
  # tasks one qbatch joblist submits is a supported, file-locked use case on
  # pytensor's end, not a race condition nm_pipeline needs to work around.
  if [[ -z "${PYTENSOR_FLAGS:-}" ]]; then
    export PYTENSOR_FLAGS="base_compiledir=${NM_CACHE_DIR}/pytensor"
  fi
}

# ---------------------------------------------------------------------------
# Python environments
# ---------------------------------------------------------------------------
#
# One venv serves every step: env/requirements_pipeline.txt, Python 3.12,
# which pins the PCNtoolkit fork the priors were fitted with. NM_DWI_VENV,
# NM_COMBAT_VENV and NM_NM_VENV all default to it; each can still point at
# another venv.
#
# PYTHONPATH is cleared, and that is load-bearing, not tidiness. A module tree
# can put the cluster's own scipy-stack site-packages on PYTHONPATH,
# which takes priority over the venv: AMICO imports dipy, dipy probes for
# pandas, and it finds the SYSTEM pandas compiled against numpy 1.x while the
# venv supplies numpy 2.x. The import then dies with
#
#   ValueError: numpy.dtype size changed, may indicate binary incompatibility.
#               Expected 96 from C header, got 88 from PyObject
#
# which reads like a broken install rather than a path-precedence problem.
# Unsetting PYTHONPATH fixes it without assuming a module system exists, so it
# also holds in a container. (dipy treats pandas as optional, so losing the
# system copy costs nothing here.)
#
# Usage: nm_activate_venv dwi|combat|nm
nm_activate_venv() {
  local which=$1 venv reqs pyver

  case "${which}" in
    dwi)    venv="${NM_DWI_VENV:-}" ;;
    combat) venv="${NM_COMBAT_VENV:-}" ;;
    nm)     venv="${NM_NM_VENV:-}" ;;
    *)
      echo "Error: nm_activate_venv expects 'dwi', 'combat', or 'nm', got '${which}'" >&2
      return 1
      ;;
  esac
  reqs="${NM_ROOT}/env/requirements_pipeline.txt"
  pyver="3.12"

  [[ -z "${venv}" ]] && return 0

  if [[ ! -f "${venv}/bin/activate" ]]; then
    echo "Error: ${which} Python environment not found at $(nm_rel "${venv}")" >&2
    echo "Build it with:" >&2
    echo "  uv venv $(nm_rel "${venv}") --python ${pyver} --managed-python" >&2
    echo "  uv pip install --python $(nm_rel "${venv}/bin/python") --no-deps -r $(nm_rel "${reqs}")" >&2
    echo "" >&2
    echo "--managed-python matters: without it uv may pick a cluster Python" >&2
    echo "(e.g. from CVMFS), producing a venv that only works on this machine." >&2
    return 1
  fi

  # shellcheck disable=SC1091
  source "${venv}/bin/activate"
  unset PYTHONPATH

  # Explicit interpreter, so nothing downstream relies on `python` resolving
  # to the right thing via PATH order alone.
  NM_PYTHON="${venv}/bin/python"
  export NM_PYTHON
}

