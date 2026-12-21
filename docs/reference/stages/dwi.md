# DWI stages (d01–d05)

The stages `bin/nm_0_dwi.sh` runs, in order. Each lives in
`src/dwi/`, takes positional arguments, sets up its own
environment and preflight, and can be run standalone against a subject
directory that earlier stages have already populated. `<tp_root>` is the
subject/timepoint directory, `<OUT>/<ID>/<TP>/`.

Normally you do not call these directly; the orchestrator passes the right
arguments, records the `logs/.state/done_dNN` resume marker and runs the QC
checks. Each stage's tool output goes to `logs/dwi/<stage>.log`, for example
`logs/dwi/d03_run_eddy.log`.

```{describe} d01_prepare_dwi.sh <outdir> <dwi> <bval> <bvec> <pe_dir> <readout_time> <route> [<dwi_rev> <bval_rev> <bvec_rev> <pe_dir_rev> <readout_time_rev>]

:Requires: nothing prior. `<route>` is `topup` or `synb0`; the five reverse-series arguments are required when and only when the route is `topup`. An empty `<bval_rev>` and `<bvec_rev>` mark a b0-only reverse scan (a fieldmap): its first volume is the reverse b0.
:Tools: `fslroi`, `fslmerge`, `fslval`, `fslmaths`, `mnc2nii`, `antsApplyTransforms`, Python (`nm_imgstat.py griddiff`)
:Writes: `dwi/dwi.bval`, `dwi.bvec` (links to the inputs), `dwi_pad.nii.gz` (even slice count), `dwi_rev.bval`, `dwi_rev.bvec` (topup route, unless b0-only), `shells.txt` (`<nominal_b> <n_directions>` per shell), `topup/b0_main.nii.gz`, `topup/b0_pair.nii.gz` (topup route), `topup/reverse_grid.tsv` (topup route: `resampled`, `offset_mm`, `rotated`), `topup/acqparams.txt` (two FSL-format rows), `topup/index.txt`
:QC checks: `b0_present`, `reverse_grid`

Reads the inputs where they are, detects shells from the b-values, extracts
the first b0 of each series and builds everything `topup` and `eddy` need.
`dwi_pad.nii.gz` is a padded image when the slice count is odd. When it is
even, it is a link to a `.nii.gz` input, or the gzipped copy of a `.nii`
input. If neither
series has a b0, writes a `WARN` row and exits 0 without writing anything
past `dwi_pad.nii.gz`; the orchestrator then stops the run without marking
d01 done.

On the topup route, the reverse b0 must have the main series' dimensions and
voxel size. When its affine differs from the main series' (by more than
0.01 mm, or 1e-4 in an axis direction: MRtrix's tolerances), it is resampled
onto the main series' grid through the two affines (cubic B-spline, negative
values set to 0) before padding, as MRtrix's `dwifslpreproc`, sdcflows and
QSIPrep do. Such a difference is an operator's move of the field of view
between the scans. Stacked voxel for voxel, `topup` reads it as head motion,
and turns the part along the phase encoding, where it estimates no motion,
into a constant field offset.
Reverse axes that turn against the main series' are resampled too, with a
warning and a `WARN` row.
```

```{describe} d02_estimate_fieldmap.sh <tp_root> <route> <nthreads> [<t1>]

:Requires: d01. `<t1>` (`.nii` or `.nii.gz`) is required when and only when the route is `synb0`.
:Tools: `topup`, `bet`, `fslmaths`, the FSL `b02b0.cnf` config; on the `synb0` route also `node` and Neurodesk's Synb0-DisCo port ({envvar}`NM_SYNB0_DIR`, run by `d02_estimate_fieldmap.mjs`), and the T1 preparation's tools (`anat_prepare_t1.sh`: `fslreorient2std`, `ImageMath`, `synthstrip`, `N4BiasFieldCorrection`, `DenoiseImage`)
:Writes: both routes: `dwi/topup/b0_all_topup.nii.gz` (the corrected b0s), `b0_all_topup_avg.nii.gz`, `b0_all_topup_avg_brain.nii.gz`, `b0_all_topup_avg_brain_mask.nii.gz`. `topup` route: `topup_fieldcoef.nii.gz`, `topup_movpar.txt`. `synb0` route: `field_hz.nii.gz`, `synb0_b0.nii.gz`, `t1_mask_mindgrab.nii.gz`, `synb0.json`, `qc/dwi/field.png`, and `anat/t1/t1_reorient`, `t1_mask_nocsf`, `t1_n4`, `t1_n4_denoise` with `t1_prepare.stamp`
:QC checks: `synb0_registration_dice`, `field_qc_image` (`synb0` route only)

Estimates the susceptibility field by whichever route the data supports.
The `topup` route leaves `topup`'s coefficients; the `synb0` route leaves the
field in Hz on the b0's grid, removing any field the other route left. Both
fields use `topup`'s model, so d03 to d05 are route-agnostic. The brain mask
here is the tight one ({envvar}`NM_DWI_BET_F_TOPUP`,
`bet -f 0.6`) that constrains `eddy`'s optimization.
```

```{describe} d03_run_eddy.sh <tp_root> <nthreads>

:Requires: d01, d02
:Tools: `eddy_cpu`, `bet`, `fslroi`, `mnc2nii`; `eddy_quad` (optional; its failure is tolerated)
:Writes: `dwi/eddy/dwi.nii.gz` (corrected 4-D series), `dwi.eddy_rotated_bvecs` (d04 and d05 use these, not the input bvecs), `dwi.eddy_*` reports, `b0_brain.nii.gz`, `b0_brain_mask.nii.gz` (the looser {envvar}`NM_DWI_BET_F_EDDY` mask the fits use), `qc/dwi/eddy.pdf`, `qc/dwi/eddy.json`
:QC checks: `eddy_mot_abs`, `eddy_mot_rel`, `eddy_outliers` (read from `eddy.json`; `SKIP` if absent)

Eddy-current, motion and susceptibility correction with the UK Biobank flag
set. The field is `--topup` when d02 left `topup_fieldcoef.nii.gz`, else
`--field field_hz` with an identity `--field_mat`. The flag set is the UK
Biobank one, plus `--niter=5` and `--data_is_shelled` so sparse extra shells pass
`eddy`'s shelledness test. Uses the first b0 as reference.
```

```{describe} d04_fit_dti.sh <tp_root> <dti_shell>

:Requires: d01–d03. `<dti_shell>` is a nominal b-value; the detected shell nearest it is used.
:Tools: `dtifit`, `fslselectvols`, `mnc2nii`; the DWI Python environment ({envvar}`NM_DWI_VENV`) with matplotlib for the QC image (its failure is tolerated)
:Writes: `dwi/dti/dti_FA.nii.gz`, `dti_MD.nii.gz` (the markers), and `dtifit`'s `dti_L1/L2/L3/MO/S0/V1/V2/V3`; `qc/dwi/dti.png` (FA and MD, one row each)
:QC checks: `dwi_shell_present`

Tensor fit on the b0s plus one shell. Warns and skips (no output) when the
acquisition has no diffusion-weighted shell.
```

```{describe} d05_fit_noddi.sh <tp_root> <min_shell_dirs> <nthreads> [<noddi_shells_csv>]

:Requires: d01–d03. Uses the b0s plus the detected shell nearest each value of {envvar}`NM_DWI_NODDI_SHELLS` (default `1000,2000`); a shell with fewer than `<min_shell_dirs>` directions is never chosen; `<noddi_shells_csv>` overrides the selection.
:Tools: `fslselectvols`, `mnc2nii`, the DWI Python environment ({envvar}`NM_DWI_VENV`) with AMICO and matplotlib
:Writes: `dwi/noddi/noddi_ICVF.nii.gz` (AMICO's NDI), `noddi_ISOVF.nii.gz` (FWF), `noddi_OD.nii.gz` (ODI), plus AMICO's raw output; `qc/dwi/noddi.png` (ICVF, ISOVF and OD, one row each)
:QC checks: `noddi_shell_coverage`

Multi-shell NODDI via AMICO on the shell-subsetted, eddy-corrected data.
`<nthreads>` sets the threads of AMICO's voxel fit. Warns and skips when no
shell near the targets has enough directions.
It sets `DIPY_HOME` to a folder in its temporary directory and ignores any
`DIPY_HOME` already set. The worker computes the rotation-matrix file that
AMICO needs there.
```

```{describe} dwi_render_qc.py --out <png> --mask <mask> [--title <text>] <MARKER>=<map> [...]
The Python worker behind `dti.png` and `noddi.png`, run inside the DWI
environment. One row per marker (`FA`, `MD`, `ICVF`, `ISOVF`, `OD`): five
axial, two coronal and two sagittal slices through the mask, reoriented to
RAS and drawn in neurological convention, on a fixed display range per marker
(0–1; MD 0–3 × 10⁻³ mm²/s). d04 and d05 call it last, through
`nm_dwi_qc_montage` in `lib_dwi.sh`; a failure is a warning, never fatal.
The layout and the ranges live in `src/lib/qc_montage.py`, which step 1's
QC images share.
```

```{describe} d05_fit_noddi.py <study_path> <subject> <output_path> <bval> <bvec> <shells_csv> [<nthreads>]

:Requires: `<study_path>/<subject>/` with the shell-subsetted `dwi.nii.gz`, `mask.nii.gz` and the gradient files; optionally `DIPY_HOME`
:Tools: the DWI Python environment ({envvar}`NM_DWI_VENV`), `dmri-amico`
:Writes: `noddi_ICVF.nii.gz`, `noddi_ISOVF.nii.gz`, `noddi_OD.nii.gz` and AMICO's raw output under `<output_path>`; AMICO's rotation-matrix file under `DIPY_HOME` (`<study_path>/dipy_home` when `DIPY_HOME` is unset or empty)
:QC checks: none

The Python worker d05 runs inside the DWI environment. Accepts both older
and newer AMICO output names (`fit_ICVF`/`fit_NDI`, `fit_OD`/`fit_ODI`,
`fit_ISOVF`/`fit_FWF`) and renames them to VoxNorm's marker stubs.
`<nthreads>` (default 1) sets AMICO's `nthreads`, the threads of the voxel
fit. AMICO's `BLAS_nthreads` stays at 1, so the two never oversubscribe the
cores. The maps are identical at any thread count. Exits with the usage line
on a wrong argument count.
```
