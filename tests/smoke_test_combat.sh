#!/usr/bin/env bash
# smoke_test_combat.sh — ComBat harmonization smoke test (step 3,
# nm_3_combat.sh), on microstructure matrices built by nm_2_matrices.sh.
#
# Run by hand: it needs a demographics TSV this pipeline cannot generate,
# and a matrix build to run against.
#
# nm_3_combat.sh writes everything to .combat/ (<build>_combat/ for a build
# not named .matrices), beside the matrix build, so
# run it on a matrix build whose parent folder you can write into.
#
# Prerequisites this script does NOT do for you:
#   1. The ComBat priors: NM_COMBAT_PRIORS_DIR (default
#      data/priors/synthseg_mincprep/combat_priors; not vendored -- see
#      docs/installation.md, "External assets").
#   2. A demographics TSV with columns id, timepoint, age, sex, batch, hc_adaptation, qc.
#   3. <matrices_dir>/matrices/ from nm_2_matrices.sh.
#
# Usage: smoke_test_combat.sh <demographics.tsv> <matrices_dir>

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

usage="Usage: smoke_test_combat.sh <demographics.tsv> <matrices_dir>"
DEMOGRAPHICS="${1:?${usage}}"
matrices_dir="${2:?${usage}}/matrices"
# The default ComBat output folder (nm_combat_default_dir, lib_common.sh).
build="${2%/}"
if [[ "$(basename "${build}")" == ".matrices" ]]; then
  combat_dir="$(dirname "${build}")/.combat"
else
  combat_dir="${build}_combat"
fi
for m in FA MD ICVF ISOVF OD; do
  [[ -f "${matrices_dir}/${m}.parquet" && -f "${matrices_dir}/ids_${m}.txt" ]] \
    || { echo "Error: ${matrices_dir}/${m}.parquet or ids_${m}.txt not found -- run nm_2_matrices.sh first" >&2; exit 1; }
done

./bin/nm_3_combat.sh \
  --demographics "${DEMOGRAPHICS}" \
  --matrices "${2}" \
  --marker FA --marker MD --marker ICVF --marker ISOVF --marker OD

echo "=== Output ==="
ls -la "${combat_dir}"/matrices/*_combat.parquet "${combat_dir}"/qc/ \
  "${combat_dir}"/demographics_combat.tsv "${combat_dir}"/models/

# Apply the saved models back to the same scans: the output must not change.
cp "${combat_dir}/matrices/FA_combat.parquet" "${combat_dir}/matrices/FA_combat.fit.parquet"
./bin/nm_3_combat.sh --mode apply \
  --demographics "${DEMOGRAPHICS}" \
  --matrices "${2}" \
  --models "${combat_dir}/models" \
  --marker FA --force
if cmp -s "${combat_dir}/matrices/FA_combat.parquet" "${combat_dir}/matrices/FA_combat.fit.parquet"; then
  echo "OK: --mode apply reproduces the fit's FA_combat.parquet byte for byte"
else
  echo "FAIL: --mode apply changed FA_combat.parquet" >&2
  rm -f "${combat_dir}/matrices/FA_combat.fit.parquet"
  exit 1
fi
rm -f "${combat_dir}/matrices/FA_combat.fit.parquet"

echo "=== Verify ==="
echo "1. Each *_combat.parquet has the same row/column count as its *.parquet input."
echo "2. .combat/qc/stats.tsv: one row per marker; n_voxels_harmonized should be close to"
echo "   n_voxels_total (>~75%), between_batch_hc_var_reduction_pct should be large (>~80%),"
echo "   age_micro_r_pre_mean/age_micro_r_post_mean close to each other,"
echo "   ukb_resid_worst_abs_mean_post near 0 and ukb_resid_worst_sd_post near 1."
echo "3. .combat/demographics_combat.tsv: 'batch' column is a single collapsed value for every row."
echo "4. jacobians_abs/jacobians_rel are NOT in this test set -- run separately if needed."
echo "   .combat/models/ has FA.npz MD.npz ICVF.npz ISOVF.npz OD.npz."
echo "5. .combat/qc/{prepost_by_batch,age_prepost,batch_var_reduction,skipped_voxels}.png"
echo "   exist, with one row per marker -- open them: in prepost_by_batch the control"
echo "   boxes should line up in the 'post' panels. .combat/qc/ holds no NIfTI files."
