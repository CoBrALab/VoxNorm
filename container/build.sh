#!/usr/bin/env bash
# build.sh — build the nm_pipeline container images.
#
#   container/build.sh base     tools and Python environments (rarely)
#   container/build.sh thin     the code layer (every code change; seconds)
#   container/build.sh priors   nm_priors.sqfs, the priors image
#   container/build.sh all      base, then thin
#
# THE ASYMMETRY THAT MAKES THIS TRACTABLE
# ---------------------------------------
# The THIN layer needs almost no privilege -- copy files, run uv -- and builds
# on most clusters. It is also the layer that changes on every
# code edit. The BASE layer is the one that installs system packages and may
# need a privileged or off-cluster build, and it changes about once a release.
#
# So if the base has to be built somewhere else once per release, that is a
# perfectly acceptable workflow. Do not let a failing base build block you from
# iterating on the thin one.

set -uo pipefail

CONTAINER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NM_ROOT_DIR="$(cd "${CONTAINER_DIR}/.." && pwd)"
cd "${CONTAINER_DIR}"

# --- apptainer selection ----------------------------------------------------
#
# A module tree can shadow the system apptainer (/usr/bin/apptainer) with an
# older build. Apptainer 1.5 builds unprivileged through proot; older ones
# cannot. nm_setup_env loads modules, so purge them first.
if command -v module >/dev/null 2>&1; then
  module purge >/dev/null 2>&1 || true
fi
APPTAINER="${APPTAINER_BIN:-/usr/bin/apptainer}"
[[ -x "${APPTAINER}" ]] || APPTAINER="$(command -v apptainer 2>/dev/null || true)"
if [[ -z "${APPTAINER}" ]]; then
  echo "Error: no apptainer found. Set APPTAINER_BIN to point at one." >&2
  exit 1
fi
echo "Using: ${APPTAINER} ($("${APPTAINER}" --version 2>/dev/null))"

# --- scratch space ----------------------------------------------------------
#
# Without these the build fills /tmp and dies after 40 minutes.
export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-${NM_ROOT_DIR}/data/scratch/apptainer_tmp}"
export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-${NM_ROOT_DIR}/data/scratch/apptainer_cache}"
mkdir -p "${APPTAINER_TMPDIR}" "${APPTAINER_CACHEDIR}"
echo "TMPDIR:   ${APPTAINER_TMPDIR}"
echo "CACHEDIR: ${APPTAINER_CACHEDIR}"

if [[ -z "${SLURM_JOB_ID:-}" ]]; then
  cat >&2 <<'WARN'

WARNING: not inside a SLURM allocation.

Login nodes have a 1 hour CPU ulimit, which has already killed a smoke test in
this project. The base build will exceed it. Get an allocation first:

  salloc --cpus-per-task=8 --mem=32G --time=4:00:00

Continuing in 10 seconds; Ctrl-C to stop.
WARN
  sleep 10
fi

# --- build with escalating fallbacks ---------------------------------------
#
# Attempt order, per the plan:
#   1. plain build      -- apptainer 1.5 auto-selects a proot-backed
#                          unprivileged build
#   2. --fakeroot       -- without an /etc/subuid entry this falls back to
#                          the `fakeroot` binary
#   3. --sandbox        -- writable directory you can `apptainer shell` into to
#                          fix a failing %post interactively instead of
#                          rebuilding from scratch. BUDGET FOR THIS; it is
#                          where the debugging happens.
# NM_SIF_COMP=zstd compresses the image with zstd instead of gzip: a smaller
# file, but every apptainer that runs it must read zstd squashfs.
# NM_BUILD_PROCS caps mksquashfs's threads (default 8). Uncapped, it starts
# threads for every CPU it sees, which can exceed a login node's per-user
# process limit ("Failed to create thread").
SQUASH_ARGS="-processors ${NM_BUILD_PROCS:-8}"
if [[ "${NM_SIF_COMP:-gzip}" == "zstd" ]]; then
  SQUASH_ARGS+=" -comp zstd -Xcompression-level 19"
fi
BUILD_ARGS=(--mksquashfs-args "${SQUASH_ARGS}")

build_with_fallbacks() {
  local sif=$1 def=$2
  # Build to a new file and replace the image only on success: a failed
  # rebuild keeps the old image, and an existing image never blocks a build.
  local new="${sif}.new"

  echo ""
  echo "=== attempt 1/3: plain unprivileged build ==="
  rm -f "${new}"
  if "${APPTAINER}" build "${BUILD_ARGS[@]}" "${new}" "${def}"; then mv -f "${new}" "${sif}"; return 0; fi

  echo ""
  echo "=== attempt 2/3: --fakeroot ==="
  rm -f "${new}"
  if "${APPTAINER}" build "${BUILD_ARGS[@]}" --fakeroot "${new}" "${def}"; then mv -f "${new}" "${sif}"; return 0; fi
  rm -f "${new}"

  echo ""
  echo "=== attempt 3/3: --sandbox (writable, for interactive debugging) ==="
  local sandbox="${sif%.sif}.sandbox"
  if "${APPTAINER}" build --force --sandbox "${sandbox}" "${def}"; then
    echo "" >&2
    echo "No .sif was built. A writable sandbox is at ${sandbox}." >&2
    echo "To find the failing step:     ${APPTAINER} shell --writable ${sandbox}" >&2
    echo "To make an image from it:     ${APPTAINER} build ${sif} ${sandbox}" >&2
    return 2
  fi

  cat >&2 <<EOF

All three build strategies failed for ${def}.

Next steps, in order of effort:

  1. Debug interactively. If a sandbox was produced, shell into it writable
     and re-run the failing %post step by hand:
       ${APPTAINER} shell --writable ${sif%.sif}.sandbox
     This is far faster than rebuilding from scratch each time.

  2. Build the BASE on a machine where you have root (sudo apptainer build
     nm_base.sif nm_base.def, with _synthseg/, _synthstrip/ and _greedy/
     copied alongside), then copy nm_base.sif here. Only the base needs
     this: the thin layer is a copy and builds anywhere.
EOF
  return 1
}

# The image has no git and no .git/: record the code's version for
# lib_provenance.sh (lines: version, commit, dirty).
stamp_version() {
  local root="${CONTAINER_DIR}/.." dirty=no
  [[ -n "$(git -C "${root}" status --porcelain 2>/dev/null)" ]] && dirty=yes
  {
    git -C "${root}" describe --tags --always --dirty 2>/dev/null || echo unknown
    git -C "${root}" rev-parse HEAD 2>/dev/null || echo unknown
    echo "${dirty}"
  } > "${CONTAINER_DIR}/_nm_version"
  echo "Code version: $(head -n 1 "${CONTAINER_DIR}/_nm_version")"
}

# --- Tools copied out of the images the host runs them from ---------------
#
# The base runs SynthSeg, SynthStrip and Greedy natively (apptainer cannot
# nest), from the same files as the host's images. Each is copied out once
# into a gitignored folder that nm_base.def's %files reads.

# SynthSeg: the script, the LUT, and only the models a01 uses
# (mri_synthseg --post --vol --qc, no --robust/--parc/--v1/--photo):
# synthseg_2.0.h5 and synthseg_qc_2.0.h5, plus the label lists (*.npy).
extract_synthseg() {
  local simg="${NM_SYNTHSEG_SIMG:-${NM_ROOT_DIR}/external/synthseg_8.2.0_20261016.simg}"
  local out="${CONTAINER_DIR}/_synthseg"
  if [[ -f "${out}/mri_synthseg" && -f "${out}/models/synthseg_2.0.h5" \
        && ! -f "${out}/models/synthseg_robust_2.0.h5" ]]; then
    echo "SynthSeg: using existing ${out}"
    return 0
  fi
  if [[ ! -f "${simg}" ]]; then
    echo "Error: SynthSeg image not found: ${simg}. Set NM_SYNTHSEG_SIMG." >&2
    return 1
  fi
  echo "SynthSeg: extracting script and models from ${simg}"
  rm -rf "${out:?}"
  mkdir -p "${out}/models"
  "${APPTAINER}" exec --bind "${out}" "${simg}" sh -c \
    "m=/opt/freesurfer-synthseg/models && cp /usr/local/bin/mri_synthseg /opt/freesurfer-synthseg/FreeSurferColorLUT.txt '${out}/' \
     && cp \${m}/synthseg_2.0.h5 \${m}/synthseg_qc_2.0.h5 \${m}/*.npy '${out}/models/'"
}

# SynthStrip 1.8: the script and the --no-csf model (a01 always runs --no-csf).
extract_synthstrip() {
  local simg="${NM_SYNTHSTRIP_SIMG:-${NM_ROOT_DIR}/external/synthstrip_1.8.sif}"
  local out="${CONTAINER_DIR}/_synthstrip"
  if [[ -f "${out}/mri_synthstrip" && -f "${out}/models/synthstrip.nocsf.1.pt" \
        && ! -f "${out}/models/synthstrip.1.pt" ]]; then
    echo "SynthStrip: using existing ${out}"
    return 0
  fi
  if [[ ! -f "${simg}" ]]; then
    echo "Error: SynthStrip image not found: ${simg}. Set NM_SYNTHSTRIP_SIMG." >&2
    return 1
  fi
  echo "SynthStrip: extracting script and model from ${simg}"
  rm -rf "${out:?}"
  mkdir -p "${out}/models"
  "${APPTAINER}" exec --bind "${out}" "${simg}" sh -c \
    "cp /freesurfer/mri_synthstrip '${out}/' && cp /freesurfer/models/synthstrip.nocsf.1.pt '${out}/models/'"
}

# Greedy: one binary that needs only the C++ runtime.
extract_greedy() {
  local simg="${NM_GREEDY_SIMG:-${NM_ROOT_DIR}/external/itksnap_4.4.0_20260117.simg}"
  local out="${CONTAINER_DIR}/_greedy"
  if [[ -x "${out}/greedy" ]]; then
    echo "Greedy: using existing ${out}"
    return 0
  fi
  if [[ ! -f "${simg}" ]]; then
    echo "Error: Greedy image not found: ${simg}. Set NM_GREEDY_SIMG." >&2
    return 1
  fi
  echo "Greedy: extracting the binary from ${simg}"
  mkdir -p "${out}"
  "${APPTAINER}" exec --bind "${out}" "${simg}" sh -c "cp \"\$(command -v greedy)\" '${out}/greedy'"
}

extract_all() {
  extract_synthseg && extract_synthstrip && extract_greedy
}

# --- Priors image ------------------------------------------------------------
#
# The ComBat priors and the normative-model store, packed into one read-only
# squashfs file. Run with  -B nm_priors.sqfs:/opt/nm_priors:image-src=/,ro
# The thin layer's defaults point at /opt/nm_priors/<name>.
build_priors() {
  local combat="${NM_COMBAT_PRIORS_DIR:-${NM_ROOT_DIR}/data/priors/synthseg_mincprep/combat_priors}"
  local models="${NM_NM_PRIORS_DIR:-${NM_ROOT_DIR}/data/priors/synthseg_mincprep/models_v03.zarr}"
  local out="${CONTAINER_DIR}/nm_priors.sqfs"
  local d
  for d in "${combat}" "${models}"; do
    [[ -d "${d}" ]] || { echo "Error: priors folder not found: ${d}" >&2; return 1; }
  done
  command -v mksquashfs >/dev/null || { echo "Error: mksquashfs not found" >&2; return 1; }
  if [[ -e "${out}" ]]; then
    echo "Error: ${out} exists; move it away first" >&2
    return 1
  fi
  # -keep-as-directory puts each folder in the image under its own name.
  mksquashfs "${combat}" "${models}" "${out}" -keep-as-directory -no-xattrs \
    -all-root -processors "${SLURM_CPUS_PER_TASK:-4}"
}

target="${1:-all}"
case "${target}" in
  base)
    extract_all && build_with_fallbacks "${CONTAINER_DIR}/nm_base.sif" "${CONTAINER_DIR}/nm_base.def"
    ;;
  thin)
    if [[ ! -f "${CONTAINER_DIR}/nm_base.sif" ]]; then
      echo "Error: nm_base.sif not found. Build it first: $0 base" >&2
      exit 1
    fi
    stamp_version && build_with_fallbacks "${CONTAINER_DIR}/nm_pipeline.sif" "${CONTAINER_DIR}/nm_pipeline.def"
    ;;
  priors)
    build_priors
    ;;
  all)
    extract_all && build_with_fallbacks "${CONTAINER_DIR}/nm_base.sif" "${CONTAINER_DIR}/nm_base.def" \
      && stamp_version \
      && build_with_fallbacks "${CONTAINER_DIR}/nm_pipeline.sif" "${CONTAINER_DIR}/nm_pipeline.def"
    ;;
  *)
    echo "Usage: $0 {base|thin|priors|all}" >&2
    exit 1
    ;;
esac
rc=$?

if (( rc == 0 )); then
  echo ""
  echo "Build succeeded. Verify with:"
  echo "  ${APPTAINER} exec --cleanenv ${CONTAINER_DIR}/nm_pipeline.sif /opt/nm_pipeline/bin/nm_preflight.sh --all --versions"
  echo "  ${APPTAINER} run  --cleanenv ${CONTAINER_DIR}/nm_pipeline.sif help"
fi
exit ${rc}
