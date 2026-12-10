"""Schema of an nmzarr store: chunk sizes, array names, shapes, dtypes.

This module is the single source of truth for the on-disk layout. The format
reference (docs/reference/format.md) describes the same thing for people.
"""

import numpy as np

FORMAT_VERSION = "0.3"

# Voxel-axis chunking. Every array is chunked along its first (voxel) axis
# only; trailing axes are always whole. A shard is one stored object and holds
# SHARD_VOXELS / CHUNK_VOXELS inner chunks. Tune here, nowhere else.
CHUNK_VOXELS = 4096
SHARD_VOXELS = 65536

# Voxels per Models_n<MARKER>_c<CHUNK>.zip at training time. Provenance only:
# model_<id> inside an archive is already the global voxel index.
TRAINING_CHUNK = 10000

ZSTD_LEVEL = 5

A_TRIU_ORDER = "numpy.triu_indices(D), row-major"

# Ordered names of the 4-vectors stored for each scaler.
SCALER_FIELDS = ["m", "s", "min", "max"]


def marker_arrays(dims):
    """Per-marker arrays as {name: (trailing_shape, dtype, fill_value)}.

    dims holds the family-level sizes: D, n_hyp, n_gamma, n_knots, n_cov,
    n_be_levels. Every array has a leading n_vox axis in front of
    trailing_shape.
    """
    D = dims["D"]
    n_cov = dims["n_cov"]
    n_lev = dims["n_be_levels"]
    return {
        "has_model": ((), np.bool_, False),
        "cov_used": ((n_cov,), np.bool_, False),
        "n_weights": ((), np.int16, -1),
        "n_var_weights": ((), np.int16, -1),
        "m": ((D,), np.float64, np.nan),
        "A_triu": ((D * (D + 1) // 2,), np.float64, np.nan),
        "hyp": ((dims["n_hyp"],), np.float64, np.nan),
        "gamma": ((dims["n_gamma"],), np.float64, np.nan),
        "mean_knots": ((n_cov, dims["n_knots"]), np.float64, np.nan),
        "mean_minmax": ((n_cov, 2), np.float64, np.nan),
        "var_minmax": ((2,), np.float64, np.nan),
        "inscaler": ((n_cov, 4), np.float64, np.nan),
        "outscaler": ((4,), np.float64, np.nan),
        "cov_ranges": ((n_cov, 2), np.float64, np.nan),
        "be_cov_ranges": ((n_lev, n_cov, 2), np.float64, np.nan),
        "be_map": ((n_lev,), np.int16, -1),
        "be_counts": ((n_lev,), np.int32, 0),
        "N": ((), np.int32, -1),
        "nlZ": ((), np.float64, np.nan),
    }
