# nmzarr

`nmzarr` converts the voxel-wise normative models that PCNtoolkit 1.4 saves
as zip archives into one Zarr v3 store per model family. The store can be read
locally or from a static web host. Step 4 reads the pretrained models from a
store and writes the models it fits as stores.

- [How to convert trained models](howto/convert.md)
- [Store format reference](reference/format.md)
- [The nmzarr format](explanation/design.md)

Run from `src/`:

```bash
../env/.venv/bin/python -m nmzarr convert \
    --models-dir ../data/priors/models_zip \
    --mask ../templates/tissue/Mask_2mm_dil2.nii.gz \
    --voxel-index ../templates/UKB/mask_2mm_voxel_index.parquet \
    --family ukb_blr_synthseg --out ../data/priors/ukb_blr_synthseg.zarr
```
