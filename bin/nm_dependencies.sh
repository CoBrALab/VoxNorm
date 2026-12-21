#!/usr/bin/env bash
# nm_dependencies.sh — the single declarative manifest of everything
# VoxNorm needs from outside itself.
#
# Not meant to be executed. Source it, then use the accessors at the bottom.
#
# FOUR CONSUMERS read this file. That is the entire point: the docs, the
# runtime checks, the container, and the per-subject provenance record all
# derive from one table, so they cannot drift apart.
#
#   nm_dependencies.sh  --+--> nm_preflight.sh    (runtime: is it all here?)
#                              +--> dev/gen_versions_md.sh  (generates VERSIONS.md)
#                              +--> container/*.def         (asserted at BUILD time)
#                              +--> nm_write_provenance (provenance.tsv)
#
# If you add a tool to a stage script, add a row here in the same commit.
# nm_preflight.sh --all is what makes forgetting expensive rather than
# silent: a missing tool then fails in 0.1 s with a list, instead of 40
# minutes into stage a03.
#
# ---------------------------------------------------------------------------
# RECORD FORMAT
# ---------------------------------------------------------------------------
#
#   name | kind | provider | pinned | probe | stages | req | notes
#
#   name      the executable / library / file to look for
#   kind      bin | py | datafile
#   provider  which upstream ships it (groups the VERSIONS.md tables)
#   pinned    version in the reference environment the pipeline was validated in.
#             Where the container deliberately ships something else, that
#             delta is recorded in `notes` -- see "ONE PINNED VERSION" below.
#   probe     name of a shell function (defined below) that prints the
#             installed version, or `-` when the tool cannot report it.
#             NEVER a raw command: probe strings must not contain `|`.
#   stages    comma-separated stage tokens that need it, or `all`
#   req       required | optional | host | container
#             host: required except inside the container (NM_ENV_MODE
#             container); container: required only there. SynthSeg is the
#             case: on the host it runs from its apptainer image, in the
#             container natively, because apptainer cannot nest.
#   notes     free text; `;` instead of `|` if you need a separator
#
# Stage tokens: a01..a06 nm_1_anat.sh (anatomical pipeline),
# d01..d05 DWI reconstruction, m01..m03 the matrix builders (m02 the cohort QC report), prep_it
# nm_prep_intermediate_template.sh (the one-time intermediate-template
# -> UKB build; run before any subject uses --intermediate-template),
# c01 nm_3_combat.sh / src/combat/c01_apply_combat.sh (optional UKB ComBat
# harmonization of matrices/, run after m03), n01/n02/n03
# nm_4_normative.sh (optional normative model transfer, run after m03
# and optionally after c01 -- n01 is src/normative/n01_transfer_models.sh, the
# per-marker extend+predict; n02 is src/normative/n02_zscore_volumes.sh, which turns
# n01's z-score matrices back into per-subject volumes; n03 is
# src/normative/n03_qc_figures.sh, the QC figures).
# list_inputs is src/matrices/list_inputs.sh, a diagnostic over raw
# inputs outside the results-tree chain, hence no number. It and m01 are
# pure bash and need no external tool.
#
# ---------------------------------------------------------------------------
# ONE PINNED VERSION
# ---------------------------------------------------------------------------
#
# `pinned` records the reference environment the pipeline was validated in.
# There is no second column for container versions: nearly every row would
# duplicate. Where the container must ship something else, say so in that
# row's `notes`.
#
# ---------------------------------------------------------------------------
# WHY SOME PROBES ARE `-`
# ---------------------------------------------------------------------------
#
#   N4BiasFieldCorrection --version -> "ANTs Version: 2.6.2"  reliable
#   cat $FSLDIR/etc/fslversion   -> "6.0.7.7"                 reliable
#   bc --version                                              reliable
#   synthstrip --version         -> prints a usage message    no version
#
# Tools that cannot report their own version record the
# `pinned` value flagged as declared-but-unverified, so a provenance record
# always distinguishes "we checked" from "we assumed".

# ---------------------------------------------------------------------------
# Probe functions. Each prints a bare version string on stdout, or nothing.
#
# NEVER pipe a probe's producer into `head -N` here. Every caller runs under
# `set -uo pipefail` + nm_install_failure_trap's ERR trap (installed by
# every entry point), and `producer | head -N` is a real, if occasional,
# SIGPIPE landmine under that combination: if `producer` writes more than N
# lines, `head` exits after reading the Nth and closes its end of the pipe,
# and `producer` can then be killed by SIGPIPE on its next write -- exit 141,
# which `pipefail` reports as the pipeline's status even though `head` itself
# exited 0 and got exactly what it wanted. Under `set -e` + the ERR trap that
# aborts the WHOLE calling script.
# `sed -n '1p'` is the fix: it also stops PRINTING after line 1, but keeps
# READING to EOF, so it never closes the pipe early and can't trigger this.
# ---------------------------------------------------------------------------

nm_probe_ants()     { N4BiasFieldCorrection --version 2>/dev/null | sed -n 's/.*ANTs Version:[[:space:]]*//p' | sed -n '1p'; }
nm_probe_fsl()      { cat "${FSLDIR:-/nonexistent}/etc/fslversion" 2>/dev/null; }
nm_probe_bc()       { bc --version 2>/dev/null | sed -n '1p' | awk '{print $2}'; }
nm_probe_uv()       { uv --version 2>/dev/null | awk '{print $2}'; }
nm_probe_python()   { "${NM_PYTHON:-python}" -V 2>&1 | awk '{print $2}'; }
nm_probe_apptainer(){ apptainer --version 2>/dev/null | awk '{print $NF}'; }
nm_probe_node()     { node --version 2>/dev/null | sed 's/^v//'; }

# ---------------------------------------------------------------------------
# THE MANIFEST
# ---------------------------------------------------------------------------

NM_DEPS=(
# --- ANTs ------------------------------------------------------------------
"antsApplyTransforms|bin|ANTs|2.6.2|nm_probe_ants|d01,a01,a02,a03,a04,a05,a06,prep_it,n02|required|"
"ANTSUseDeformationFieldToGetAffineTransform|bin|ANTs|2.6.2|nm_probe_ants|a04|required|"
"ConvertTransformFile|bin|ANTs|2.6.2|nm_probe_ants|a01,a02,a03,prep_it|required|Greedy affines to ITK .mat; identity affine placeholder (intermediate-template branch)"
"CreateJacobianDeterminantImage|bin|ANTs|2.6.2|nm_probe_ants|a04|required|log=1 is a natural log"
"DenoiseImage|bin|ANTs|2.6.2|nm_probe_ants|a01,a02,a04,a05|required|also d02 on the synb0 route (checked by nm_0_dwi.sh); output differs slightly between ANTs versions (2.6.2 vs 2.6.5: r 0.999996)"
"ImageMath|bin|ANTs|2.6.2|nm_probe_ants|a01,a02,a04,a05|required|also d02 on the synb0 route (checked by nm_0_dwi.sh)"
"N4BiasFieldCorrection|bin|ANTs|2.6.2|nm_probe_ants|a01|required|also d02 on the synb0 route (checked by nm_0_dwi.sh)"
"ResampleImage|bin|ANTs|2.6.2|nm_probe_ants|a02,n02|required|"
"ThresholdImage|bin|ANTs|2.6.2|nm_probe_ants|a02,a05|required|"

# --- FSL -------------------------------------------------------------------
"bet|bin|FSL|6.0.7.7|nm_probe_fsl|d02,d03|required|two deliberately different -f values; see NM_DWI_BET_F_*"
"dtifit|bin|FSL|6.0.7.7|nm_probe_fsl|d04|required|"
"eddy_cpu|bin|FSL|6.0.7.7|nm_probe_fsl|d03|required|"
"eddy_quad|bin|FSL|6.0.7.7|nm_probe_fsl|d03|optional|writes qc/dwi/eddy.json; d03 tolerates its failure by design"
"fslmaths|bin|FSL|6.0.7.7|nm_probe_fsl|d01,d02|required|"
"fslmerge|bin|FSL|6.0.7.7|nm_probe_fsl|d01|required|"
"fslreorient2std|bin|FSL|6.0.7.7|nm_probe_fsl|a01|required|also d02 on the synb0 route (checked by nm_0_dwi.sh); axis permutation only, no resampling"
"fslroi|bin|FSL|6.0.7.7|nm_probe_fsl|d01,d03|required|also replaces MRtrix mrgrid pad"
"fslselectvols|bin|FSL|6.0.7.7|nm_probe_fsl|d04,d05|required|"
"fslval|bin|FSL|6.0.7.7|nm_probe_fsl|d01|required|"
"topup|bin|FSL|6.0.7.7|nm_probe_fsl|d02|required|"

# --- SynthStrip / SynthSeg -------------------------------------------------
"synthstrip|bin|synthstrip|1.8|-|a01|required|also d02 on the synb0 route (checked by nm_0_dwi.sh); no --version flag. In the container: the 1.8 image's script and --no-csf model, run by the Python 3.10 seg venv (env/requirements_seg.txt). Weight redistribution license is an open question"
"NM_SYNTHSEG_SIMG|datafile|FreeSurfer|8.2.0|-|a01|host|apptainer image with mri_synthseg (FreeSurfer 8.2.0, neurodesk synthseg_8.2.0_20261016); run with --post --vol --qc, no --robust/--parc"
"mri_synthseg|bin|FreeSurfer|8.2.0|-|a01|container|the image's own mri_synthseg script and the two models a01 uses, copied out of NM_SYNTHSEG_SIMG at base-build time, run by a Python 3.10 venv with the image's pins (env/requirements_seg.txt)"

# --- Greedy ----------------------------------------------------------------
"NM_GREEDY_SIMG|datafile|ITK-SNAP|4.4.0|-|a01,a02,a03,prep_it|host|apptainer image itksnap_4.4.0_20260117 with greedy 1.3.0-alpha; run by nm_greedy (src/lib/lib_common.sh)"
"greedy|bin|Greedy|1.3.0-alpha|-|a01,a02,a03,prep_it|container|the binary copied out of NM_GREEDY_SIMG at base-build time"

# --- Synb0-DisCo (Neurodesk port) --------------------------------------------
"node|bin|Node.js|24.15.0|nm_probe_node|d02|optional|runs the Synb0-DisCo port (src/dwi/d02_estimate_fieldmap.mjs); synb0 route only, which nm_0_dwi.sh checks before it starts"
"NM_SYNB0_DIR|datafile|neurodesk|@neurodesk/sdc 0.8.20261220 (neurodesk/webapps@53068cbfe)|-|d02|optional|sdc/ (the port, pnpm deploy) and models/ (5 ONNX folds of Synb0-DisCo v3.1 and 3 MNI 2009c images, SHA-256 pinned by the port); assembled by container/build.sh, at /opt/synb0 in the container"

# --- System ----------------------------------------------------------------
"flock|bin|system|-|-|prep_it|required|util-linux; guards nm_prep_intermediate_template.sh against two prep runs racing the same template"
"bc|bin|system|1.07.1|nm_probe_bc|a04,a05|required|nm_denoise's scale factor"
"python|bin|python|3.11/3.12|nm_probe_python|d01,a01,a02,a03,a04,a05,a06,prep_it,d02,d04,d05,m02,m03,c01,n01,n03|required|resolved per-venv via NM_PYTHON / NM_NM_VENV; 3.11 for DWI/combat, 3.12 for nm (the PCNtoolkit fork needs >= 3.12)"
"uv|bin|system|0.8.21|nm_probe_uv||optional|build-time only; needed to create the venvs"
"apptainer|bin|system|1.5.3|nm_probe_apptainer|a01,a02,a03,prep_it|host|runs SynthSeg (a01) and Greedy (a01, a02, a03, prep_it). Build images with modules unloaded (see container/build.sh)"

# --- Python environment (NM_DWI_VENV = NM_COMBAT_VENV = NM_NM_VENV, Python 3.12)
# One venv for every step, built from env/requirements_pipeline.txt (a full
# lock). pcntoolkit is the lab's fork gdevenyi/PCNToolkit@4219457 (reports
# 1.4.0; accelerations, same results), NOT the PyPI 1.4.0 release; the
# normative models were fitted with it.
"dmri-amico|py|python|2.1.1|-|d05|required|AMICO; fit_ICVF was renamed fit_NDI upstream -- d05_fit_noddi.py handles both"
"dipy|py|python|1.12.1|-|d05|required|pulled in by dmri-amico"
"pcntoolkit|py|python|1.4.0 (gdevenyi/PCNToolkit@4219457)|-|n01|required|LOAD-BEARING PIN: the lab's fork, pinned by commit; never the PyPI release. CompositeBasisFunction (nonlinear tissue covariates) comes from it"
"nibabel|py|python|5.4.2|-|d01,a01,a02,a03,a04,a05,a06,prep_it,d02,d04,d05,m03,c01,n02,n03|required|src/lib/nm_imgstat.py, nm_denoise, QC images, the matrices, the z-score volumes"
"numpy|py|python|2.5.3|-|d01,a01,a02,a03,a04,a05,a06,prep_it,d02,d04,d05,m03,c01,n01,n02,n03|required|"
"scipy|py|python|1.18.1|-|a03,a04,a06,d05,n01,n03|required|reads ITK .mat affines (scipy.io.loadmat); AMICO's fits; Shapiro W, densities and sampling bands of the QC figures (n03)"
"pandas|py|python|3.0.6|-|c01,n01,n03|required|"
"pyarrow|py|python|25.0.1|-|m03,c01,n01,n02,n03|required|reads and writes the parquet matrices (src/lib/nm_matrix.py)"
"matplotlib|py|python|3.11.2|-|d02,d04,d05,a06,m02,c01,n03|required|QC images (src/lib/qc_montage.py, src/lib/nm_qcplot.py); Agg backend, no display needed"
"joblib|py|python|1.6.0|-|n01|required|"
"packaging|py|python|26.3|-|n01|required|pulled in by pcntoolkit"

# --- Data files ------------------------------------------------------------
# Every NM_* template path, checked before any stage starts.
"NM_UKB_T1|datafile|VoxNorm|-|-|a03,a05,a06,prep_it|required|templates/UKB/UKB_template_T1.nii.gz"
"NM_UKB_T1_2MM|datafile|VoxNorm|-|-|a04,a05,a06|required|templates/UKB/UKB_template_T1_2mm.nii.gz"
"NM_UKB_FA|datafile|VoxNorm|-|-|a03,a06,prep_it|required|templates/UKB/UKB_template_FA.nii.gz"
"NM_UKB_MASK|datafile|VoxNorm|-|-|a03,a04,a06,prep_it|required|templates/UKB/UKB_template_mask.nii.gz"
"NM_UKB_MASK_NO_CSF_VENT|datafile|VoxNorm|-|-|a04|required|templates/UKB/UKB_template_mask_no_csf_vent.nii.gz"
"NM_UKB_SYNTHSEG_LABELS|datafile|VoxNorm|-|-|a06|required|templates/UKB/UKB_template_synthseg_labels.nii.gz; SynthSeg of the UKB T1 template"
"NM_MNI_T1|datafile|VoxNorm|-|-|a01,a06|required|templates/MNI_ICBM152/mni_icbm152_t1_tal_nlin_sym_09c.nii.gz"
"NM_MNI_MASK|datafile|VoxNorm|-|-|a01,a06|required|templates/MNI_ICBM152/mni_icbm152_t1_tal_nlin_sym_09c_mask.nii.gz"
"NM_MASK_2MM|datafile|VoxNorm|-|-|a04,a05,a06|required|templates/tissue/Mask_2mm.nii.gz; also the stage-a05 Dice target"
"NM_MASK_2MM_DIL2|datafile|VoxNorm|-|-|m03,n02,n03|required|templates/tissue/Mask_2mm_dil2.nii.gz"
"NM_MASK_2MM_VOXEL_INDEX|datafile|VoxNorm|-|-|m03,n02,n03|required|templates/UKB/mask_2mm_voxel_index.parquet; matrix column -> NIfTI voxel"
"NM_COMBAT_PRIORS_DIR|datafile|external|-|-|c01|optional|combat_priors/; 279 UKB ComBat prior JSONs (298 MB), not vendored -- bind-mount/copy in yourself, see docs/installation.md; optional like NM_SYNB0_DIR above so 'preflight --all' still passes at container build time, when it can't be mounted yet -- nm_3_combat.sh's own preflight call still catches it missing at actual run time"
"NM_NM_PRIORS_DIR|datafile|external|-|-|n01|optional|pretrained UKB BLR normative models, one nmzarr store (format 0.3, a .zarr folder, ~0.75 GB per marker), not vendored -- copy/bind-mount your own, see docs/installation.md; optional for the same reason as NM_COMBAT_PRIORS_DIR above (a container build-time 'preflight --all' cannot see a not-yet-mounted external asset) -- nm_4_normative.sh checks it explicitly at run time"
"b02b0.cnf|datafile|FSL|6.0.7.7|-|d02|required|\$FSLDIR/etc/flirtsch/b02b0.cnf; topup config"
)

# ---------------------------------------------------------------------------
# Accessors
# ---------------------------------------------------------------------------

# Splits one record into the caller's named variables.
# Usage: nm_deps_parse "<record>" name kind provider pinned probe stages req notes
nm_deps_parse() {
  local _rec=$1; shift
  local IFS='|'
  # shellcheck disable=SC2206
  local _f=(${_rec})
  local _i=0 _v
  for _v in "$@"; do
    printf -v "${_v}" '%s' "${_f[$_i]-}"
    _i=$((_i + 1))
  done
}

# True when a record with requirement <req> must be present in <mode>
# (modules | container | manual; see nm_detect_env_mode).
nm_deps_is_required() {
  local req=$1 mode=$2
  case "${req}" in
    required)  return 0 ;;
    host)      [[ "${mode}" != "container" ]] ;;
    container) [[ "${mode}" == "container" ]] ;;
    *)         return 1 ;;
  esac
}

# True when a record's `stages` field covers the requested stage.
nm_deps_stage_matches() {
  local stages=$1 want=$2
  [[ "${stages}" == "all" ]] && return 0
  [[ -z "${want}" || "${want}" == "all" ]] && return 0
  [[ ",${stages}," == *",${want},"* ]]
}

# Prints the names of deps of a given kind needed by a stage (or all stages).
# Usage: nm_deps_for_stage <stage|all> [kind]
nm_deps_for_stage() {
  local want=${1:-all} kind_filter=${2:-} rec
  local name kind provider pinned probe stages req notes
  for rec in "${NM_DEPS[@]}"; do
    [[ -z "${rec// }" ]] && continue
    nm_deps_parse "${rec}" name kind provider pinned probe stages req notes
    [[ -n "${kind_filter}" && "${kind}" != "${kind_filter}" ]] && continue
    nm_deps_stage_matches "${stages}" "${want}" || continue
    printf '%s\n' "${name}"
  done
}

# Prints the required executables for a stage (or all). This is what
# nm_preflight.sh iterates, and what container/*.def asserts at build time.
# Usage: nm_deps_required_bins [stage|all] [mode]   (mode default: NM_ENV_MODE)
nm_deps_required_bins() {
  local want=${1:-all} mode=${2:-${NM_ENV_MODE:-}} rec
  local name kind provider pinned probe stages req notes
  for rec in "${NM_DEPS[@]}"; do
    [[ -z "${rec// }" ]] && continue
    nm_deps_parse "${rec}" name kind provider pinned probe stages req notes
    [[ "${kind}" == "bin" ]] && nm_deps_is_required "${req}" "${mode}" || continue
    nm_deps_stage_matches "${stages}" "${want}" || continue
    printf '%s\n' "${name}"
  done
}

# Emits the whole manifest as TSV with a header. Feeds VERSIONS.md generation
# and the machine-readable half of the provenance record.
# With --probe, runs each probe function and adds installed/verified columns.
nm_deps_emit_tsv() {
  local do_probe=off
  [[ "${1:-}" == "--probe" ]] && do_probe=on
  local rec name kind provider pinned probe stages req notes installed verified
  printf 'name\tkind\tprovider\tpinned\tstages\treq\tinstalled\tverified\tnotes\n'
  for rec in "${NM_DEPS[@]}"; do
    [[ -z "${rec// }" ]] && continue
    nm_deps_parse "${rec}" name kind provider pinned probe stages req notes
    installed=""
    verified="declared"
    if [[ "${do_probe}" == "on" && -n "${probe}" && "${probe}" != "-" ]]; then
      if declare -F "${probe}" >/dev/null 2>&1; then
        # sed -n '1p', not head -1 -- see the probe functions' own header
        # comment above for the SIGPIPE-under-pipefail reason why. `|| true`
        # is load-bearing, not decoration: a probe is best-effort by design
        # (line 310 already falls back to the pinned value on empty output),
        # but every caller runs under set -e + an ERR trap, so WITHOUT this,
        # any probe failing for any reason -- its tool missing (exit 127,
        # e.g. N4BiasFieldCorrection on a host without ANTs on PATH), a transient
        # nonzero exit, anything -- aborts the ENTIRE calling script instead
        # of just falling back. Confirmed both ways: `sed -n '1p'` alone
        # stops the SIGPIPE case but this second failure mode reproduces
        # even with it in place, the moment a probed tool is simply absent.
        installed=$("${probe}" 2>/dev/null | sed -n '1p') || true
        [[ -n "${installed}" ]] && verified="probed"
      fi
    fi
    [[ -z "${installed}" ]] && installed="${pinned}"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
      "${name}" "${kind}" "${provider}" "${pinned}" "${stages}" "${req}" \
      "${installed}" "${verified}" "${notes}"
  done
}

# Prints the distinct providers, in manifest order. Used to group VERSIONS.md.
nm_deps_providers() {
  local rec name kind provider pinned probe stages req notes
  for rec in "${NM_DEPS[@]}"; do
    [[ -z "${rec// }" ]] && continue
    nm_deps_parse "${rec}" name kind provider pinned probe stages req notes
    printf '%s\n' "${provider}"
  done | awk '!seen[$0]++'
}
