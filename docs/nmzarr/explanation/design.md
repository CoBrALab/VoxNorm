# The nmzarr format

This page describes how format version 0.3 lays out the normative models. The
field-by-field format is in the [reference](../reference/format.md).

## Models as arrays

Training saves each voxel as its own PCNtoolkit model directory with two JSON
files, zipped in groups of 10,000 voxels. An nmzarr store keeps the same
numbers in arrays with the voxel as the first axis. A reader can load a whole
marker, or any voxel range, in a few reads, without PCNtoolkit. Step 4 reads
the pretrained models from a store and writes the models it fits or extends as
a store.

## What a store holds

The store holds the fitted state needed to compute a z-score: the weights, the
precision matrix, the hyperparameters, the basis knots and ranges, the scalers,
and the training ranges of the covariates. It does not hold training data, fit
metrics, or optimiser bookkeeping. Settings that are the same at every voxel
are group attributes.

It also holds what step 4's extension needs. The extension draws synthetic
UK Biobank rows, each batch-effect level in proportion to the number of
training observations at that level. Those counts differ between voxels, so
they are stored per voxel (`be_counts`), with the number of weights in the
mean and the variance basis (`n_weights`, `n_var_weights`). The group
attributes hold every setting needed to rebuild a voxel's two JSON files.

The converter takes the shared settings from the first voxel. It stops if
the mean basis settings differ between voxels, or if the batch-effect names
and levels do not come in one order at every voxel: the order sets the
columns of the design matrix, and the store keeps only one.

## One store per family, one group per marker

A family is a set of models from one training design, for example age+sex or
SynthSeg (age plus tissue probabilities). Two families have different array
shapes, so each gets its own store. Markers in one family share shapes and the
voxel grid, so they share a store and its `mask`, `affine` and `ijk` arrays.

## One array per parameter

Each parameter is its own array, for example `m`, `A_triu` and `hyp`. Each
array describes itself, maps to one field of the source JSON, and can be read
alone.

## Dense arrays over the mask

Every masked voxel has a row, fitted or not; `has_model = False` marks a voxel
with no model. Row `j` is matrix column `j`.

## The flat order comes from a table

Column `j` follows the voxel order of the trained models, which stores the
axes in a different order from the NIfTI array. The voxel-index table
(`templates/UKB/mask_2mm_voxel_index.parquet`) gives the NIfTI grid index of
each column. The store copies it into `ijk` and records its checksum. A reader
that walks `mask` itself gets the wrong voxels without any error, so readers
use `ijk`.

## Covariates can differ between voxels

In the SynthSeg family, each voxel uses age and, where the UK Biobank model
kept them, the CSF and WM probabilities. The store keeps one covariate axis per
marker: the union of the covariates of all voxels. `cov_used` marks the
covariates each voxel uses; values for an unused covariate are NaN. The mean
basis is a B-spline per covariate, so the knots and fitted ranges also have a
covariate axis. A plain B-spline is the one-covariate case, so the age+sex
family fits the same layout.

## The upper triangle of A

`A` is the posterior precision matrix, D × D, symmetric in exact arithmetic.
The store keeps its upper triangle only (`A_triu`) and rebuilds the full
matrix by mirroring it.

## float64

Every parameter is stored at full precision (float64), as in the JSON. A
predictor can still write float32 z-scores.

## Padding to one D

`D` is the number of weights at a voxel. It depends on the batch-effect levels
present at that voxel, so it can vary within a marker. The converter pads each
voxel to the largest `D`. Padded weights are 0, and padded rows and columns of
`A` are an identity block, so the extra weights do not change `Φm` or `ΦA⁻¹Φᵀ`
as long as the matching basis columns are 0.

## Zarr v3 with sharding

Each stored object (a shard) holds 65,536 voxels as 16 inner chunks of 4,096
voxels, with an index at the end. A reader that needs 4,096 voxels reads one
inner chunk. These sizes are constants in `nmzarr/layout.py`.

## Consolidated metadata

The root `zarr.json` holds the metadata of every array and group, so a remote
reader can open the store with one request. Consolidated metadata is a
zarr-python extension and not yet part of the Zarr v3 specification, so zarr
3.4 prints a warning when it writes it. A reader that does not know the
extension still finds the normal per-array metadata.

## Serial conversion

The converter reads one archive at a time and holds one marker in memory
(about 1.5 GB at peak).
