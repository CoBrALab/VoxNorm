# How to convert trained models to an nmzarr store

This guide converts a directory of PCNtoolkit 1.4 model archives
(`Models_n<MARKER>_c<CHUNK>.zip`) into one nmzarr store. For the layout of the
result, see the [format reference](../reference/format.md).

## Before you start

You need:

- The container image, `VoxNorm.sif`. Its pipeline environment
  (`/opt/venvs/pipeline`) has the packages in `env/requirements_nmzarr.txt`.
- The archive directory, for example `data/priors/models_zip/`.
- The NIfTI mask that the marker matrices were built with, and its voxel-index
  table. For VoxNorm these are `templates/tissue/Mask_2mm_dil2.nii.gz` and
  `templates/UKB/mask_2mm_voxel_index.parquet`, under `/opt/VoxNorm/` in the
  image.

The converter checks that the table lists exactly the voxels of the mask. It
does not check the archives, and it does not check that the mask matches the
models.

## Convert from the command line

From the repository root:

```bash
apptainer exec --cleanenv -B "$PWD" --pwd /opt/VoxNorm/src container/VoxNorm.sif \
    /opt/venvs/pipeline/bin/python -m nmzarr convert \
    --models-dir "$PWD/data/priors/models_zip" \
    --mask /opt/VoxNorm/templates/tissue/Mask_2mm_dil2.nii.gz \
    --voxel-index /opt/VoxNorm/templates/UKB/mask_2mm_voxel_index.parquet \
    --family ukb_blr_synthseg --out "$PWD/data/priors/ukb_blr_synthseg.zarr"
```

`--pwd /opt/VoxNorm/src` starts Python in the folder that holds the
`nmzarr` package, so give every path outside the image as an absolute path.

A SynthSeg-family marker takes about 90 seconds and 1.5 GB of RAM.

- To convert only some markers, add `--markers FA,MD`.
- The output path must not exist. To rebuild a store, delete the old one first.

The converter prints one line per archive and one line per marker:

```
  FA c30: 1172 models (16s elapsed)
  FA: wrote 241373 models over 304327 voxels (19s)
```

With zarr 3.4 it also prints a `ZarrUserWarning` about consolidated metadata.
You can ignore this warning.

## Check the result

Open the store in the image's Python (`apptainer exec --cleanenv -B "$PWD"
container/VoxNorm.sif /opt/venvs/pipeline/bin/python`) and compare the model
count with the archives:

```python
import zarr
g = zarr.open_group("data/priors/ukb_blr_synthseg.zarr", mode="r")
print(g.attrs["markers"])
print(int(g["FA"]["has_model"][:].sum()), g["FA"].attrs["n_models"])
```

```bash
for f in data/priors/models_zip/Models_nFA_c*.zip; do
    unzip -l "$f" | grep -c normative_model.json
done | paste -sd+ | bc
```

The two numbers must be equal.

## Publish the store on the web

Copy the whole `.zarr` directory to a static host that supports HTTP range
requests: an S3 bucket, nginx, or any object store. To read it remotely, a
client also needs `fsspec`, `aiohttp` and `requests`. These are listed as
optional in `env/requirements_nmzarr.txt`.

```python
g = zarr.open_group("https://example.org/ukb_blr_synthseg.zarr", mode="r")
```

Do not test with `python -m http.server`. It ignores `Range` headers, and the
read fails with `Stored and computed checksum do not match`.
