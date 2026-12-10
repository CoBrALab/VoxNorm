"""Convert one family's training archives into an nmzarr store.

Serial: one marker at a time, one archive at a time. A marker's voxels are
held in memory as unpadded records, then padded into dense arrays and written
once, so the family-wide sizes (max D, the batch-effect levels) are known
before anything hits disk.
"""

import datetime
import hashlib
import os
import subprocess
import time

import numpy as np
import zarr
from zarr.codecs import BloscCodec

from . import layout, read_pcn14, spatial


def _git_commit():
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        return subprocess.run(["git", "-C", here, "rev-parse", "HEAD"], check=True,
                              capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def _sha256(path):
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def discover(models_dir):
    """{marker: [(chunk, path), ...] sorted by chunk}."""
    found = {}
    for name in os.listdir(models_dir):
        hit = read_pcn14.ZIP_RE.match(name)
        if hit:
            found.setdefault(hit["marker"], []).append(
                (int(hit["chunk"]), os.path.join(models_dir, name)))
    return {m: sorted(v) for m, v in sorted(found.items())}


def _create(group, name, n_vox, trailing, dtype, fill):
    shape = (n_vox, *trailing)
    return group.create_array(
        name,
        shape=shape,
        dtype=dtype,
        chunks=(layout.CHUNK_VOXELS, *trailing),
        shards=(layout.SHARD_VOXELS, *trailing),
        compressors=BloscCodec(cname="zstd", clevel=layout.ZSTD_LEVEL, shuffle="bitshuffle"),
        fill_value=fill,
        dimension_names=("voxel", *[f"dim_{i}" for i in range(len(trailing))]),
    )


def _level_key(lv):
    """Sort "name=level" by name, then numerically when the level is a number."""
    be, level = lv.split("=", 1)
    try:
        return (be, 0, float(level), "")
    except ValueError:
        return (be, 1, 0.0, level)


def _pad(vec, length, fill):
    out = np.full(length, fill, dtype=np.float64)
    out[: vec.shape[0]] = vec
    return out


def fill_voxel(buf, vox, r, cov_ix, levels):
    """Write one voxel record (read_pcn14.voxel_record) into the dense buffers.

    buf holds one array per layout.marker_arrays entry, already at its fill
    value; cov_ix and levels map covariate names and "name=level" strings to
    their family-wide positions. Also used for models that never went
    through a zip.
    """
    D = buf["m"].shape[1]
    d = r["m"].shape[0]
    if d > D:
        raise ValueError(f"voxel {vox}: {d} weights, the store has room for {D}")
    unknown = [lv for lv in r["be_map"] if lv not in levels]
    if unknown:
        raise ValueError(f"voxel {vox}: batch-effect levels {unknown} are not in the store")
    buf["has_model"][vox] = True
    buf["n_weights"][vox] = r["n_weights"]
    buf["n_var_weights"][vox] = r["n_var_weights"]
    buf["m"][vox] = _pad(r["m"], D, 0.0)
    A = np.eye(D)
    A[:d, :d] = r["A"]
    buf["A_triu"][vox] = A[np.triu_indices(D)]
    for name in ("hyp", "gamma"):
        buf[name][vox] = _pad(r[name], buf[name].shape[1], np.nan)
    for name in ("var_minmax", "outscaler"):
        buf[name][vox] = r[name]
    for c in r["covariates"]:
        ci = cov_ix[c]
        buf["cov_used"][vox, ci] = True
        buf["inscaler"][vox, ci] = r["inscaler"][c]
        buf["cov_ranges"][vox, ci] = r["cov_ranges"][c]
    for c, knots in r["mean_knots"].items():
        buf["mean_knots"][vox, cov_ix[c]] = _pad(knots, buf["mean_knots"].shape[2], np.nan)
        buf["mean_minmax"][vox, cov_ix[c]] = r["mean_minmax"][c]
    for lv, col in r["be_map"].items():
        buf["be_map"][vox, levels[lv]] = col
    for lv, count in r["be_counts"].items():
        buf["be_counts"][vox, levels[lv]] = count
    for lv, per_cov in r["be_cov_ranges"].items():
        for c, rng in per_cov.items():
            buf["be_cov_ranges"][vox, levels[lv], cov_ix[c]] = rng
    buf["N"][vox] = r["N"]
    buf["nlZ"][vox] = r["nlZ"]


def empty_buffers(n_vox, dims):
    """One fill-valued numpy array per marker array, for n_vox voxels."""
    return {name: np.full((n_vox, *trail), fill, dtype=dtype)
            for name, (trail, dtype, fill) in layout.marker_arrays(dims).items()}


def create_marker_arrays(group, n_vox, dims):
    """Create every marker array in group, empty; returns {name: array}."""
    return {name: _create(group, name, n_vox, trail, dtype, fill)
            for name, (trail, dtype, fill) in layout.marker_arrays(dims).items()}


def level_columns(levels):
    """"name=level" strings in the family's column order (the n_be_levels axis)."""
    return sorted(levels, key=_level_key)


def marker_attrs(config, dims, level_list, n_models, source_zips):
    """A marker group's attributes (format reference, "Marker group attributes")."""
    batch_effects = {}
    for lv in level_list:
        be, level = lv.split("=", 1)
        batch_effects.setdefault(be, []).append(level)
    return {
        **config,
        "dims": dims,
        "batch_effects": batch_effects,
        "be_level_columns": level_list,
        "A_triu_order": layout.A_TRIU_ORDER,
        "scaler_fields": layout.SCALER_FIELDS,
        "n_models": n_models,
        "source_zips": source_zips,
    }


def convert_marker(root, marker, archives, n_vox, log=print):
    """Read every archive for one marker and write its group. Returns n models."""
    voxels, records = [], []
    seen_levels = set()    # "name=level" across every voxel of the marker
    cov_pos = {}           # covariate -> earliest position in any voxel's list
    config = None
    t0 = time.time()
    for chunk, path in archives:
        n_before = len(records)
        for vox, norm, reg_doc in read_pcn14.iter_zip(path):
            if config is None:
                config = read_pcn14.family_config(norm, reg_doc)
                config["source_ptk_version"] = reg_doc["model"].get("ptk_version")
                part0 = read_pcn14.strip_basis(
                    read_pcn14.mean_parts(reg_doc["model"]["basis_function_mean"])[0])
            for part in read_pcn14.mean_parts(reg_doc["model"]["basis_function_mean"]):
                if read_pcn14.strip_basis(part) != part0:
                    raise SystemExit(f"Error: {marker} voxel {vox}: mean basis settings "
                                     f"differ from the first voxel's; the store holds one set")
            if read_pcn14.batch_effect_dims(norm, reg_doc) != config["batch_effect_dims"]:
                raise SystemExit(f"Error: {marker} voxel {vox}: batch effects "
                                 f"{list(norm['unique_batch_effects'])}, not in the first "
                                 f"voxel's order {config['batch_effect_dims']}")
            for pos, c in enumerate(norm["covariates"]):
                cov_pos[c] = min(cov_pos.get(c, pos), pos)
            seen_levels.update(read_pcn14.be_levels(norm))
            voxels.append(vox)
            records.append(read_pcn14.voxel_record(norm, reg_doc))
        log(f"  {marker} c{chunk}: {len(records) - n_before} models "
            f"({time.time() - t0:.0f}s elapsed)")

    if not records:
        raise SystemExit(f"Error: no models found for marker {marker}")

    # Sorted by batch-effect name, then level, so the column order belongs to
    # the family and not to whichever voxel was read first.
    level_list = level_columns(seen_levels)
    levels = {lv: i for i, lv in enumerate(level_list)}
    # The union of the voxels' covariates, in the order they are listed (Age
    # first), so a voxel's own list is this one with some entries left out.
    covariates = sorted(cov_pos, key=lambda c: (cov_pos[c], c))
    cov_ix = {c: i for i, c in enumerate(covariates)}
    config["covariates"] = covariates
    config["basis_mean"] = read_pcn14.family_basis_mean(config["basis_mean"], len(covariates))

    dims = {
        "D": max(r["m"].shape[0] for r in records),
        "n_hyp": max(r["hyp"].shape[0] for r in records),
        "n_gamma": max(r["gamma"].shape[0] for r in records),
        "n_knots": max(k.shape[0] for r in records for k in r["mean_knots"].values()),
        "n_cov": len(covariates),
        "n_be_levels": len(levels),
    }
    buf = empty_buffers(n_vox, dims)
    for vox, r in zip(voxels, records):
        fill_voxel(buf, vox, r, cov_ix, levels)
    del records

    group = root.create_group(marker)
    group.attrs.update(marker_attrs(config, dims, level_list, len(voxels),
                                    [os.path.basename(p) for _, p in archives]))
    for name, arr in create_marker_arrays(group, n_vox, dims).items():
        arr[...] = buf[name]
    log(f"  {marker}: wrote {len(voxels)} models over {n_vox} voxels "
        f"({time.time() - t0:.0f}s)")
    return len(voxels)


def convert(models_dir, mask_path, index_path, family, out_path, markers=None, log=print):
    found = discover(models_dir)
    if markers:
        missing = [m for m in markers if m not in found]
        if missing:
            raise SystemExit(f"Error: no Models_n<MARKER>_c*.zip for {missing} in {models_dir}")
        found = {m: found[m] for m in markers}
    if not found:
        raise SystemExit(f"Error: no Models_n<MARKER>_c<CHUNK>.zip files in {models_dir}")

    mask, affine, ijk, mask_sha, index_sha = spatial.load_mask(mask_path, index_path)
    n_vox = ijk.shape[0]
    log(f"mask {os.path.basename(mask_path)}: {n_vox} voxels, grid {mask.shape}")

    root = zarr.open_group(out_path, mode="w-", zarr_format=3)
    root.create_array("mask", data=mask, chunks=mask.shape,
                      dimension_names=("dim_0", "dim_1", "dim_2"))
    root.create_array("affine", data=affine, chunks=affine.shape)
    _create(root, "ijk", n_vox, (3,), np.int32, -1)[...] = ijk

    source_zips = {}
    ptk_versions = set()
    for marker, archives in found.items():
        log(f"marker {marker}: {len(archives)} archives")
        convert_marker(root, marker, archives, n_vox, log=log)
        ptk_versions.add(root[marker].attrs["source_ptk_version"])
        for _, path in archives:
            source_zips[os.path.basename(path)] = _sha256(path)

    root.attrs.update({
        "nmzarr_format_version": layout.FORMAT_VERSION,
        "family": family,
        "markers": list(found),
        "source_ptk_version": ", ".join(sorted(v for v in ptk_versions if v)),
        "source_models_dir": os.path.basename(os.path.abspath(models_dir)),
        "source_zips": source_zips,
        "converter_git_commit": _git_commit(),
        "created": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "n_vox": n_vox,
        "voxel_order": spatial.VOXEL_ORDER,
        "mask_source": os.path.basename(mask_path),
        "mask_sha256": mask_sha,
        "voxel_index_source": os.path.basename(index_path),
        "voxel_index_sha256": index_sha,
        "training_chunk": layout.TRAINING_CHUNK,
        "chunk_voxels": layout.CHUNK_VOXELS,
        "shard_voxels": layout.SHARD_VOXELS,
    })
    zarr.consolidate_metadata(out_path)
    log(f"done: {out_path}")
