# nmzarr store format, version 0.3

An nmzarr store holds the fitted voxel-wise normative models of one model
family in a single Zarr v3 group. A store contains one subgroup per marker.
This page describes every attribute and array in format version 0.3.
The changes from earlier versions are listed at the end.

The schema in code is `nmzarr/layout.py`. If this page and that file differ,
the file is correct and this page has a bug.

## Scope

- Source models: PCNtoolkit 1.4.0 BLR, saved as `Models_n<MARKER>_c<CHUNK>.zip`,
  or fitted by step 4's `--mode extend` or `--mode fit` (see Root attributes).
- Mean basis: one B-spline, or a `CompositeBasis` with one B-spline per
  covariate. Every part of every voxel must have the same settings.
- Content: the fitted state that prediction and extension need. The store
  does not hold training data, fit metrics or cross-validation results.
  Optimiser settings are kept only in `template_regression_model`.
- One store holds one family. Families with different batch effects go in
  different stores. Voxels of one family can use different subsets of the
  family's covariates.

## Tree

```
<family>.zarr/
├── zarr.json          root group: attributes and consolidated metadata
├── mask               uint8   [n_i, n_j, n_k]
├── affine             float64 [4, 4]
├── ijk                int32   [n_vox, 3]
└── <MARKER>/          one group per marker, e.g. FA, ICVF, ISOVF, MD, OD
    ├── has_model      bool    [n_vox]
    ├── cov_used       bool    [n_vox, n_cov]
    ├── n_weights      int16   [n_vox]
    ├── n_var_weights  int16   [n_vox]
    ├── m              float64 [n_vox, D]
    ├── A_triu         float64 [n_vox, D(D+1)/2]
    ├── hyp            float64 [n_vox, n_hyp]
    ├── gamma          float64 [n_vox, n_gamma]
    ├── mean_knots     float64 [n_vox, n_cov, n_knots]
    ├── mean_minmax    float64 [n_vox, n_cov, 2]
    ├── var_minmax     float64 [n_vox, 2]
    ├── inscaler       float64 [n_vox, n_cov, 4]
    ├── outscaler      float64 [n_vox, 4]
    ├── cov_ranges     float64 [n_vox, n_cov, 2]
    ├── be_cov_ranges  float64 [n_vox, n_be_levels, n_cov, 2]
    ├── be_map         int16   [n_vox, n_be_levels]
    ├── be_counts      int32   [n_vox, n_be_levels]
    ├── N              int32   [n_vox]
    └── nlZ            float64 [n_vox]
```

## Voxel addressing

Every per-voxel array has `voxel` as its first axis, with length `n_vox`.

- Flat voxel `j` is column `j` of the nm_pipeline marker matrices, so column
  `j` of a matrix and row `j` of an nmzarr array refer to the same voxel.
- `ijk[j]` is the grid index of flat voxel `j` in `mask`. It is row `j` of the
  voxel-index table (`templates/UKB/mask_2mm_voxel_index.parquet`).
- The flat order is not a walk of `mask` in any axis order. Always read it from
  `ijk`. (It is the order of the voxels with `mask > 0.5` in the trained
  models' storage order.)
- `affine @ [i, j, k, 1]` is the world coordinate of grid index `(i, j, k)`.
- In the source archives, `model_<id>` is already the flat voxel index. The
  archive's chunk number does not change it.

Arrays are dense: they have a row for every masked voxel. A voxel with no
fitted model has `has_model = False` and holds the fill value in every other
array.

## Root attributes

| Attribute | Type | Value |
|---|---|---|
| `nmzarr_format_version` | string | `"0.3"` |
| `family` | string | Family name given to the converter, e.g. `ukb_blr_agesex` |
| `markers` | list of string | Marker groups in the store |
| `n_vox` | int | Number of masked voxels |
| `voxel_order` | string | The rule that maps flat index to grid index (see above) |
| `mask_source` | string | File name of the mask used |
| `mask_sha256` | string | SHA-256 of that mask file |
| `voxel_index_source` | string | File name of the voxel-index table used |
| `voxel_index_sha256` | string | SHA-256 of that table |
| `source_ptk_version` | string | PCNtoolkit version recorded in the source models |
| `source_models_dir` | string | Name of the source archive directory |
| `source_zips` | object | Archive file name → SHA-256 |
| `converter_git_commit` | string or null | nm_pipeline commit of the converter |
| `created` | string | UTC creation time, ISO 8601 |
| `training_chunk` | int | Voxels per source archive at training time (provenance only) |
| `chunk_voxels` | int | Inner chunk length along the voxel axis |
| `shard_voxels` | int | Shard length along the voxel axis |

Step 4's `--mode extend` writes the fitted models as a store of the same
format, `Models_n<MARKER>.zarr`, with one marker group. Its root attributes
differ: `family` is `"extended"`, and an `extended_from` object takes the
place of `source_models_dir`, `source_zips` and `training_chunk`. It holds
`prior_store` (absolute path), `prior_family`, `n_scans`, `n_controls`,
`n_synthesized`, `min_hc` and `seed`. The marker group has the prior's level
columns plus the cohort's levels, so `dims.D` is larger by the number of new
levels.

Step 4's `--mode fit` writes the same kind of store with no prior. `family`
is `"fitted"`, and a `fitted_on` object holds `design`, `n_scans`,
`n_controls`, `min_hc` and `seed`. The grid comes from the mask and the
voxel-index table, as in the converter. The covariates are `Age`, `probCSF`
and `probWM`, the level columns are the cohort's levels, and `dims` are those
of a model with every covariate and every level.

## Root arrays

| Array | dtype | Shape | Content |
|---|---|---|---|
| `mask` | uint8 | grid shape | 1 inside the mask, 0 outside, in NIfTI (nibabel) array order |
| `affine` | float64 | `[4, 4]` | Voxel-to-world (RAS) transform from the NIfTI header |
| `ijk` | int32 | `[n_vox, 3]` | Grid index of each flat voxel |

## Marker group attributes

The converter copies the shared settings from the first voxel it reads.

| Attribute | Content |
|---|---|
| `covariates` | Ordered names of every covariate that any voxel uses. This order is the `n_cov` axis. A voxel's own covariate list is this list with the unused entries left out. |
| `batch_effects` | Batch effect name → list of levels, in `be_level_columns` order |
| `batch_effect_dims` | Batch effect names in the voxels' own order, e.g. `["Sex", "Scanner", "Sequence"]`. This order sets the design-matrix columns. The converter stops if a voxel lists its names in another order. |
| `be_level_columns` | Ordered `"name=level"` strings. This order is the `n_be_levels` axis. Sorted by name, then by level (numerically when the level is a number). |
| `dims` | `D`, `n_hyp`, `n_gamma`, `n_knots`, `n_cov`, `n_be_levels` |
| `n_models` | Number of voxels with `has_model = True` |
| `inscaler`, `outscaler` | Scaler type, e.g. `standardize` |
| `inscaler_settings`, `outscaler_settings` | The saved scaler fields other than `m`, `s`, `min`, `max`, e.g. `scaler_type`, `adjust_outliers` |
| `normative` | `normative_model.json` fields that are the same at every voxel: `name`, `savemodel`, `saveresults`, `saveplots`, `evaluate_model`, `predict_train`, `ptk_version` |
| `response_var` | Name of the response variable, e.g. `micro` |
| `regression_state` | `is_from_dict` and `transfered` of the saved regression model |
| `y_transform` | PCNtoolkit `y_transform` (null for these models) |
| `regression` | BLR settings: `type`, `warp_name`, `warp_params`, `n_gamma`, `warp_reparam`, `heteroskedastic`, `fixed_effect*`, `models_variance`, `ard`, `var_D`, `n_hyp`, `ptk_version` |
| `basis_mean` | Mean basis settings without fitted values: `basis_name`, `degree`, `nknots`, `left_expand`, `right_expand`, `knot_method`, `include_linear`. For a `CompositeBasis`: `{"basis_function": "CompositeBasis", "part": <those settings>}`. A family with more than one covariate always records the `CompositeBasis` form, whatever basis its first voxel has. |
| `basis_var` | Variance basis settings without fitted values, and its `basis_column` (an index into the voxel's own covariate list) |
| `template_regression_model` | PCNtoolkit template regression config of the first voxel, as saved. A voxel's own template has one mean basis part per covariate it uses (see Rebuilding a voxel's model). |
| `A_triu_order` | `"numpy.triu_indices(D), row-major"` |
| `scaler_fields` | `["m", "s", "min", "max"]`, the order of the last axis of `inscaler` and `outscaler` |
| `source_ptk_version` | PCNtoolkit version of the first voxel |
| `source_zips` | Archive names read for this marker |

## Marker arrays

| Array | dtype | Fill | Source field | Content |
|---|---|---|---|---|
| `has_model` | bool | `False` | presence of `model_<id>/` | True when the voxel has a fitted model |
| `cov_used` | bool | `False` | `covariates` | Per covariate: True when the voxel's model uses it |
| `n_weights` | int16 | −1 | `model.D` | Number of weights of the voxel, before padding |
| `n_var_weights` | int16 | −1 | `model.var_D` | Number of columns of the variance basis |
| `m` | float64 | NaN | `model.m` | Posterior mean of the weights. Padded with 0 to length `D`. |
| `A_triu` | float64 | NaN | `model.A` | Upper triangle of the posterior precision, in `A_triu_order`. Padded first (see Padding). |
| `hyp` | float64 | NaN | `model.hyp` | Optimised hyperparameters |
| `gamma` | float64 | NaN | `model.gamma` | Warp parameters |
| `mean_knots` | float64 | NaN | `basis_function_mean.knots`, or `.parts[p].knots` | Per covariate: knots of the B-spline part on that covariate. NaN for an unused covariate. |
| `mean_minmax` | float64 | NaN | `basis_function_mean.min`, `.max`, or per part | Per covariate: fitted range of that part. NaN for an unused covariate. |
| `var_minmax` | float64 | NaN | `basis_function_var.min`, `.max` | Fitted range of the variance basis |
| `inscaler` | float64 | NaN | `inscalers[<cov>]` | Per covariate: `m`, `s`, `min`, `max`. NaN for an unused covariate. |
| `outscaler` | float64 | NaN | `outscaler` (regression file) | `m`, `s`, `min`, `max` of the response |
| `cov_ranges` | float64 | NaN | `covariate_ranges[<cov>]` | Per covariate: training `min`, `max`. NaN for an unused covariate. |
| `be_cov_ranges` | float64 | NaN | `batch_effect_covariate_ranges` | Per level, per covariate: training `min`, `max`. NaN when the level has no range for that covariate. |
| `be_map` | int16 | −1 | `model.be_maps[<name>][<level>]` | PCNtoolkit's index for the level. −1 when the voxel has no such level. Sorting a name's levels by this index gives the voxel's level order. |
| `be_counts` | int32 | 0 | `inverse_batch_effect_counts` | Number of training observations at the level |
| `N` | int32 | −1 | `model.N` | Number of training observations |
| `nlZ` | float64 | NaN | `model.nlZ` | Negative log marginal likelihood at the optimum |

## Rebuilding A

```python
D = group.attrs["dims"]["D"]
iu = numpy.triu_indices(D)
A = numpy.empty((D, D))
A[iu] = group["A_triu"][j]
A.T[iu] = group["A_triu"][j]      # mirror into the lower triangle
```

The source matrix is symmetric to within floating-point error. Its lower
triangle can differ from the upper triangle by a few ULP (relative difference
up to about 2e-14). The store keeps the upper triangle only, so the rebuilt `A`
is exactly symmetric.

## Rebuilding a voxel's model

The two JSON files of a voxel can be rebuilt from its row. These rules are
not visible from the arrays alone:

- The voxel's covariates are `covariates` where `cov_used` is True, in that
  order. Mean basis part `p` has `basis_column = p`.
- The mean basis is a `CompositeBasis` only when the voxel uses more than one
  covariate. A voxel that uses one covariate has a plain basis.
- A batch effect's levels, in the voxel's order, are its levels with
  `be_map >= 0`, sorted by `be_map`. `unique_batch_effects`, the counts and
  both level maps use this order.
- `m` is `m[:n_weights]` and `A` is the rebuilt matrix's top-left
  `n_weights × n_weights` block. `hyp` and `gamma` are the values before the
  first NaN.

## Padding

`D` is the largest weight count among the marker's voxels. A voxel with fewer
weights, `d < D`, is padded as follows:

- `m[d:]` is 0.
- `A` is padded to `D × D` with an identity block: the diagonal entries after
  `d` are 1 and the other new entries are 0. Then `A_triu` is taken.
- `hyp`, `gamma` and `mean_knots` are padded with NaN.

The age+sex family has `D = 9` at every voxel, so it has no padding. In the
SynthSeg family, `D` depends on the covariates a voxel uses (FA: 25 with all
three, 19 with two).

## Encoding

- Zarr format 3, default chunk key encoding (`c/<i>/<j>`).
- Chunk grid: one shard of `shard_voxels` voxels along the voxel axis. Every
  trailing axis is whole.
- Sharding codec `sharding_indexed`: inner chunks of `chunk_voxels` voxels,
  index at the end, index checksum `crc32c`.
- Inner codec: `bytes` (little endian) then `blosc` (`zstd`, level 5,
  `bitshuffle`).
- `mask` and `affine` are single unsharded chunks.
- Consolidated metadata is in the root `zarr.json`.

Version 0.3 uses `chunk_voxels = 4096` and `shard_voxels = 65536`, so each
per-voxel array has 5 objects.

## Remote access

A store opens from any static host that supports HTTP range requests,
including suffix ranges (`Range: bytes=-N`). Readers fetch the shard index
from the end of each object. A server that ignores `Range` causes a
`crc32c` checksum error on read.
