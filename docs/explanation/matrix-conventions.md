# Matrix conventions

This page describes two conventions of step 2; the commands are in the [matrices guide](../howto/build-matrices.md).

## One fixed voxel mask for the whole cohort

Every subject's row is indexed against one shared mask,
`templates/tissue/Mask_2mm_dil2.nii.gz` (a dilated UK Biobank template mask),
never the subject's own `maps_UKB_mask.nii.gz`. That is what makes column *i*
the same physical voxel for every subject and every marker — the property
that steps 3 and 4 depend on, since ComBat models a location effect and the
normative models predict per voxel.

The subject's own masks still matter: they decide *what value* lands in a
column. Each diffusion marker is multiplied by a mask in step 1, so its
column is 0 outside that subject's brain or field of view. **Zero means
missing** throughout nm_pipeline, and steps 3 and 4 map exact zeros to "no
data" before modelling. That convention is only safe because the row index
is the fixed shared mask, not each subject's own extent. The Jacobians and
the tissue probabilities are not masked, because a zero there is a real
value.

## The column order comes from a table

Column *j* is not the *j*-th voxel of a walk through the NIfTI mask. The
columns follow the voxel order of the UK Biobank normative models and ComBat
priors, which store the axes in a different order.

The order is kept in a table:
`templates/UKB/mask_2mm_voxel_index.parquet` lists, for each column, its
voxel in the NIfTI mask. Every reader and writer of the matrices goes through
it: the matrix builders, step 4's volume writer and the nmzarr converter.
Code that walks the mask itself gets the wrong voxels, with no error to warn
it.
