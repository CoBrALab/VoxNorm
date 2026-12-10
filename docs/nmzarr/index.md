# nmzarr

`nmzarr` converts the voxel-wise normative models that PCNtoolkit 1.4 saves
as zip archives into one Zarr v3 store per model family. The store can be read
locally or from a static web host. Step 4 reads the pretrained models from a
store and writes the models it fits as stores.

- [How to convert trained models](howto/convert.md)
- [Store format reference](reference/format.md)
- [The nmzarr format](explanation/design.md)

In the container, from the repository root:

```bash
apptainer exec --cleanenv -B "$PWD" --pwd /opt/VoxNorm/src container/VoxNorm.sif \
    /opt/venvs/pipeline/bin/python -m nmzarr convert \
    --models-dir "$PWD/data/priors/models_zip" \
    --mask /opt/VoxNorm/templates/tissue/Mask_2mm_dil2.nii.gz \
    --voxel-index /opt/VoxNorm/templates/UKB/mask_2mm_voxel_index.parquet \
    --family ukb_blr_synthseg --out "$PWD/data/priors/ukb_blr_synthseg.zarr"
```
