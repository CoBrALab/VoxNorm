#!/usr/bin/env bash
# smoke_test_transfer.sh — normative model transfer smoke test (step 4,
# nm_4_normative.sh), on matrices built by nm_2_matrices.sh.
#
# Run by hand: it needs a demographics TSV this pipeline cannot generate, a matrix build, and the
# normative-model priors (NM_NM_PRIORS_DIR).
#
# Runs ONE marker over ONE chunk by default. A whole-brain marker is 31
# chunks of BLR fits, which is not a smoke test. Chunk 30 is the
# short tail (4,327 voxels instead of 10,000), so it is also the fastest
# chunk that still exercises the ragged-tail arithmetic.
#
# Two runs, not one: --mode extend, then --mode apply over the models
# it just saved, asserting the two agree cell for cell. See the round-trip
# block below for why that is the check worth paying for.
#
# Prerequisites this script does NOT do for you:
#   1. The priors: NM_NM_PRIORS_DIR (default data/priors/synthseg_mincprep/
#      models_v03.zarr), an nmzarr store with the marker below (not vendored
#      -- see docs/installation.md, "External assets").
#   2. env/.venv (see VERSIONS.md, section 4).
#   3. A demographics TSV: id, timepoint, age, sex, hc_adaptation, qc, scanner, sequence.
#   4. A matrix build: <matrices_dir>/matrices/ (markers and probCSF/probWM)
#      from nm_2_matrices.sh. With fewer than 25 controls, lower --min-hc.
#
# Usage: smoke_test_transfer.sh <demographics.tsv> <matrices_dir> [marker] [chunk] [nm_4 options...]
#   e.g. smoke_test_transfer.sh demographics.tsv data/results/test/matrices FA 30 --min-hc 5

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

usage="Usage: smoke_test_transfer.sh <demographics.tsv> <matrices_dir> [marker] [chunk] [nm_4 options...]"
DEMOGRAPHICS="${1:?${usage}}"
MATRICES="${2:?${usage}}"
MARKER="${3:-FA}"
CHUNK="${4:-30}"
shift $(( $# < 4 ? $# : 4 ))

matrices_dir="${MATRICES}/matrices"
results_dir="data/results/smoke_transfer"
for f in "${matrices_dir}/${MARKER}.parquet" "${matrices_dir}/ids_${MARKER}.txt" \
         "${matrices_dir}/probCSF.parquet" "${matrices_dir}/probWM.parquet"; do
  [[ -f "${f}" ]] || { echo "Error: ${f} not found -- run nm_2_matrices.sh first" >&2; exit 1; }
done

transfer() {
  ./bin/nm_4_normative.sh \
    --demographics "${DEMOGRAPHICS}" \
    --marker "${MARKER}" \
    --matrices "${MATRICES}" \
    --chunk "${CHUNK}" \
    --no-volumes \
    --force \
    "${EXTRA[@]}" \
    "$@"
}
EXTRA=("$@")

echo "=== Transfer (--mode extend): marker ${MARKER}, chunk ${CHUNK} ==="
transfer --results "${results_dir}" --mode extend

# --- round-trip: apply the models that run just saved ---------------------
#
# The strongest check in this file, and the cheapest. --mode extend stamps the
# exact covariate support range into each model before saving it, so replaying
# the SAME cohort through --mode apply must reproduce the extend run
# cell for cell. Any difference means the stamp was skipped or the store is
# not round-tripping, and both would otherwise surface much later as z-scores
# that are subtly wrong for exactly the out-of-range subjects.
apply_dir="${results_dir}_apply"
echo ""
echo "=== Transfer (--mode apply), reusing ${results_dir}/extended_models ==="
transfer --results "${apply_dir}" --mode apply \
  --models "${results_dir}/extended_models"

echo ""
echo "=== Round-trip check ==="
"${NM_NM_VENV:-env/.venv}/bin/python" - "${results_dir}" "${apply_dir}" "${MARKER}" <<'ROUNDTRIP'
import sys
import numpy as np
sys.path.insert(0, "src/lib")
from nm_matrix import read_voxel_parquet
ext, app, marker = sys.argv[1], sys.argv[2], sys.argv[3]
bad = 0
for name in ("zscore", "csf_outside_range", "wm_outside_range"):
    a = read_voxel_parquet(f"{ext}/z_mat/{name}_{marker}.parquet")
    b = read_voxel_parquet(f"{app}/z_mat/{name}_{marker}.parquet")
    na, nb = np.isnan(a), np.isnan(b)
    same_mask = np.array_equal(na, nb)
    m = ~na & ~nb
    worst = float(np.abs(a[m] - b[m]).max()) if m.any() else 0.0
    ok = same_mask and worst < 1e-6
    bad += not ok
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}: nan-mask equal={same_mask} "
          f"max|diff|={worst:.3e} over {int(m.sum())} cells")
sys.exit(1 if bad else 0)
ROUNDTRIP

# --- QC figures (stage n03) -------------------------------------------------
# nm_4_normative.sh only warns when n03 fails, so the z-score volumes are not
# held up by a figure. Here a missing figure fails the test.
echo ""
echo "=== QC figures ==="
qc_bad=0
for d in "${results_dir}" "${apply_dir}"; do
  for f in "z_mat/scans_${MARKER}.tsv" \
           "qc/normative/metrics_${MARKER}.png" "qc/normative/clamping_${MARKER}.png" \
           "qc/normative/calibration_${MARKER}.png" \
           "qc/normative/coverage_${MARKER}.png" "qc/normative/flags_${MARKER}.tsv"; do
    if [[ -s "${d}/${f}" ]]; then
      echo "  ok    ${d}/${f}"
    else
      echo "  FAIL  ${d}/${f} missing or empty"
      qc_bad=1
    fi
  done
done
((qc_bad == 0)) || exit 1

echo ""
echo "=== Output ==="
ls -la "${results_dir}/z_mat/" "${results_dir}/models_metrics/" "${results_dir}/qc/normative/"

echo ""
echo "=== Extended models ==="
ls -la "${results_dir}/extended_models/"

echo ""
echo "=== QC ==="
cat "${results_dir}/qc/normative/stats_${MARKER}.tsv"

echo ""
echo "=== Verify ==="
cat <<VERIFY
1. zscore_${MARKER}.parquet has one row per subject and one column per masked
   voxel (304,327), and is NaN everywhere OUTSIDE chunk ${CHUNK}: --chunk
   runs only that chunk's voxels. Only the chunk's own column range should
   carry numbers.

2. z_sd_per_subject_hc should be near 1 and z_mean_per_subject_hc near 0.
   The extension is fit so this cohort's own controls score ~N(0,1). A mean
   away from 0 or an SD far from 1 means the covariate mapping, the batch
   mapping, or --n-synthesized is wrong -- NOT that the cohort is unusual.
   (An SD somewhat below 1 is expected with a small HC set: the extension
   partly fits its own noise.)

3. n_voxels_modelled + n_voxels_skipped_few_hc_or_split + n_voxels_no_ukb_model
   + n_voxels_errored must equal the chunk's width exactly (4,327 for chunk
   30, 10,000 otherwise). n_voxels_errored should be 0.

4. n_voxels_ill_conditioned counts voxels where the BLR fit was numerically
   shaky. Some is normal, especially at the brain edge. Approaching
   n_voxels_modelled means the cohort is too small for stable per-voxel fits.

5. ${results_dir}/z_mat/ids_${MARKER}.txt must match ${matrices_dir}/ids_${MARKER}.txt
   row for row -- the z-score matrix is in the input matrix's subject order.
   csf_outside_range_/wm_outside_range_${MARKER}.parquet hold how far each
   cell's tissue covariate lay outside the model's support before it was
   clipped (signed, 0 inside, NaN where the voxel's model does not use that
   covariate).

6. metrics_${MARKER}.tsv has one row per modelled voxel. Rho_insample and
   EXPV_insample should be positive; these are IN-SAMPLE, so treat them as an
   upper bound, not an estimate of generalization. Pass --cv for the honest
   out-of-sample versions.

7. The round-trip check above must pass with max|diff| == 0. It is not an
   approximation: --mode apply reloads the very models --mode extend
   saved, with the covariate support stamped in, so the two runs are the same
   arithmetic. A non-zero difference confined to out-of-range subjects means
   the support range was not stamped before save().

8. Open qc/normative/metrics_${MARKER}.png, clamping_${MARKER}.png, calibration_${MARKER}.png and
   coverage_${MARKER}.png. Only chunk ${CHUNK}'s voxels carry values, so
   the brain maps are mostly blank; the figures must still draw, with the
   thresholds in the bar titles. flags_${MARKER}.tsv holds the bar values.

8. ${results_dir}/extended_models/Models_n${MARKER}_c${CHUNK}.zip must exist
   and contain model_<voxel>/model/normative_model.json plus
   model_<voxel>/model/micro/regression_model.json -- and nothing else. An
   empty results/ directory in there means the zip is picking up PCNtoolkit's
   scratch as well as the model.

9. n_extended_models_saved in the QC table should equal n_voxels_modelled.

10. To score against the priors, re-run with --mode apply --models
   "$NM_NM_PRIORS_DIR". Expect relabelled_to Scanner=cheadle in the QC table
   and n_voxels_errored == 0 -- that is what proves the relabelling satisfies
   PCNtoolkit's compatibility check -- and a WORSE z_sd_per_subject_hc than the extend run, since the
   un-extended prior carries no cohort-specific offset. A value suspiciously
   close to 1 would mean the relabelling absorbed a cohort offset it should
   not have.

11. Volumes were skipped here (--no-volumes). To exercise stage n02, re-run
   without it and with --manifest pointing at a real manifest.tsv, then check
   a subject's nm_zscore_${MARKER}_UKB.nii.gz against the UKB template and
   nm_zscore_${MARKER}_native.nii.gz against that subject's own
   anat/t1/t1_norm.nii.gz.
VERIFY
