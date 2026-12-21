#!/usr/bin/env bash
# build.sh — build the VoxNorm container images.
#
#   container/build.sh base     tools and Python environments (rarely)
#   container/build.sh thin     the code layer (every code change; seconds)
#   container/build.sh priors   nm_priors.sqfs, the priors image
#   container/build.sh synb0    _synb0/, the Synb0-DisCo port and models (base and
#                               host runs use it; see extract_synb0)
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

# Synb0-DisCo: Neurodesk's port (@neurodesk/sdc, neurodesk/webapps) and its
# model files, in _synb0/:
#   sdc/      a pnpm deploy of @neurodesk/sdc at SYNB0_WEBAPPS_COMMIT, with
#             pepolar's single-threaded WebAssembly (gitignored upstream, so
#             it is copied in) and without the parts Node never loads
#   models/   the five ONNX folds and three MNI 2009c images the port pins,
#             with their notices, checked against SHA256SUMS
# d02 runs it with node (src/dwi/d02_synb0.mjs); on the host, NM_SYNB0_DIR
# points here (bin/nm_config.sh's default).
#
# Needs NM_WEBAPPS_DIR: a neurodesk/webapps checkout at SYNB0_WEBAPPS_COMMIT
# with `pnpm install` done and pepolar built
# (`pnpm --filter @neurodesk/pepolar build:wasm`), plus node and pnpm on
# PATH. The models are downloaded from SYNB0_MODELS_URL, or copied from
# NM_SYNB0_MODELS_SRC, a folder that already holds them.
SYNB0_WEBAPPS_COMMIT=53068cbfe84f872f0618792602afd52c76cdf688
SYNB0_MODELS_URL=https://huggingface.co/datasets/neurodeskorg/webapps/resolve/0ab0b8bdf1ba425681911215fe7c5502ace4a081/sdc/synb0-disco/models
extract_synb0() {
  local out="${CONTAINER_DIR}/_synb0"
  local source_line="webapps ${SYNB0_WEBAPPS_COMMIT}; models ${SYNB0_MODELS_URL}"
  if [[ -f "${out}/sdc/src/synb0/pipeline.js" && -f "${out}/models/SHA256SUMS" \
        && "$(sed -n '1p' "${out}/SOURCE" 2>/dev/null)" == "${source_line}" ]]; then
    echo "Synb0-DisCo: using existing ${out}"
    return 0
  fi
  local web="${NM_WEBAPPS_DIR:-}" t
  if [[ -z "${web}" || ! -d "${web}/packages/sdc" ]]; then
    echo "Error: set NM_WEBAPPS_DIR to a neurodesk/webapps checkout at ${SYNB0_WEBAPPS_COMMIT}" >&2
    return 1
  fi
  if [[ "$(git -C "${web}" rev-parse HEAD 2>/dev/null)" != "${SYNB0_WEBAPPS_COMMIT}" ]]; then
    echo "Error: ${web} is not at ${SYNB0_WEBAPPS_COMMIT}" >&2
    return 1
  fi
  if ! git -C "${web}" diff --quiet HEAD -- ':(glob)packages/*/src/**' ':(glob)packages/*/package.json'; then
    echo "Error: ${web} has changes in packages/*/src or a package.json" >&2
    return 1
  fi
  local wasm="${web}/packages/pepolar/wasm/single"
  if [[ ! -f "${wasm}/pepolar_wasm_bg.wasm" ]]; then
    echo "Error: ${wasm} is missing: run pnpm --filter @neurodesk/pepolar build:wasm in ${web}" >&2
    return 1
  fi
  for t in node pnpm sha256sum; do
    command -v "${t}" >/dev/null || { echo "Error: ${t} not found on PATH" >&2; return 1; }
  done

  local new="${out}.new"
  rm -rf "${new}"
  mkdir -p "${new}/models"
  echo "Synb0-DisCo: deploying @neurodesk/sdc from ${web}"
  (cd "${web}" && pnpm --filter @neurodesk/sdc deploy --prod --legacy --offline "${new}/sdc") || return 1
  local store="${new}/sdc/node_modules/.pnpm" pepolar
  pepolar=$(find "${store}" -maxdepth 4 -type d -path '*/node_modules/@neurodesk/pepolar' | sed -n '1p')
  [[ -n "${pepolar}" ]] || { echo "Error: the deploy has no @neurodesk/pepolar" >&2; return 1; }
  mkdir -p "${pepolar}/wasm/single"
  cp "${wasm}"/pepolar_wasm.js "${wasm}"/pepolar_wasm_bg.wasm "${wasm}"/package.json "${pepolar}/wasm/single/"
  # Never loaded in Node: the browser runtime, ONNX Runtime's other
  # platforms and GPU providers, and the user-interface and build packages
  # @neurodesk/webapp-components depends on. 799 MB -> 136 MB.
  (cd "${store}" && rm -rf onnxruntime-web@* esbuild@* @esbuild+* lightningcss* lucide-react@* \
     tailwindcss@* @tailwindcss+* vite@* rollup@* @rollup+* tsx@* @niivue+* freebrowse@* \
     @radix-ui+* react-router* @types+*)
  local ort
  for ort in "${store}"/onnxruntime-node@*/node_modules/onnxruntime-node/bin/napi-v6; do
    rm -rf "${ort}/darwin" "${ort}/win32" "${ort}/linux/arm64" \
      "${ort}"/linux/x64/libonnxruntime_providers_{cuda,tensorrt}.so
  done
  find "${new}/sdc" -xtype l -delete

  local f
  if [[ -n "${NM_SYNB0_MODELS_SRC:-}" ]]; then
    echo "Synb0-DisCo: copying the model files from ${NM_SYNB0_MODELS_SRC}"
    curl -fsSL -o "${new}/models/SHA256SUMS" "${SYNB0_MODELS_URL}/SHA256SUMS" || return 1
    for f in $(awk '{print $2}' "${new}/models/SHA256SUMS"); do
      if [[ -f "${NM_SYNB0_MODELS_SRC}/${f}" ]]; then
        cp -L "${NM_SYNB0_MODELS_SRC}/${f}" "${new}/models/"
      else
        curl -fsSL -o "${new}/models/${f}" "${SYNB0_MODELS_URL}/${f}" || return 1
      fi
    done
  else
    echo "Synb0-DisCo: downloading the model files (~400 MB) from ${SYNB0_MODELS_URL}"
    curl -fsSL -o "${new}/models/SHA256SUMS" "${SYNB0_MODELS_URL}/SHA256SUMS" || return 1
    for f in $(awk '{print $2}' "${new}/models/SHA256SUMS"); do
      curl -fsSL -o "${new}/models/${f}" "${SYNB0_MODELS_URL}/${f}" || return 1
    done
  fi
  (cd "${new}/models" && sha256sum --quiet -c SHA256SUMS) || {
    echo "Error: the model files do not match SHA256SUMS" >&2
    return 1
  }
  {
    echo "${source_line}"
    echo "@neurodesk/sdc $(node -p "require('${new}/sdc/package.json').version")"
  } > "${new}/SOURCE"
  rm -rf "${out}"
  mv "${new}" "${out}"
  echo "Synb0-DisCo: $(du -sh "${out}" | cut -f1) in ${out}"
}

# The base copies _synb0 as one tar file: %files follows symlinks, and the
# pnpm tree in sdc/node_modules resolves packages through them.
pack_synb0() {
  tar -C "${CONTAINER_DIR}/_synb0" -cf "${CONTAINER_DIR}/_synb0.tar" . \
    && echo "Synb0-DisCo: packed ${CONTAINER_DIR}/_synb0.tar"
}

extract_all() {
  extract_synthseg && extract_synthstrip && extract_greedy && extract_synb0 && pack_synb0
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
    stamp_version && build_with_fallbacks "${CONTAINER_DIR}/VoxNorm.sif" "${CONTAINER_DIR}/VoxNorm.def"
    ;;
  priors)
    build_priors
    ;;
  synb0)
    extract_synb0
    ;;
  all)
    extract_all && build_with_fallbacks "${CONTAINER_DIR}/nm_base.sif" "${CONTAINER_DIR}/nm_base.def" \
      && stamp_version \
      && build_with_fallbacks "${CONTAINER_DIR}/VoxNorm.sif" "${CONTAINER_DIR}/VoxNorm.def"
    ;;
  *)
    echo "Usage: $0 {base|thin|priors|synb0|all}" >&2
    exit 1
    ;;
esac
rc=$?

if (( rc == 0 )); then
  echo ""
  echo "Build succeeded. Verify with:"
  echo "  ${APPTAINER} exec --cleanenv ${CONTAINER_DIR}/VoxNorm.sif /opt/VoxNorm/bin/nm_preflight.sh --all --versions"
  echo "  ${APPTAINER} run  --cleanenv ${CONTAINER_DIR}/VoxNorm.sif help"
fi
exit ${rc}
