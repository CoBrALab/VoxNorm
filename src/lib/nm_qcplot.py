"""Shared pieces for nm_pipeline's QC figures: matrix columns as brain
volumes, brain slices, ridge densities and percentage bars, in one style.

Used by src/normative/n03_qc_figures.py and src/combat/c01_apply_combat.py.
Import matplotlib through this module, or call matplotlib.use("Agg") first:
these figures are written on compute nodes with no display.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# Dominant-tissue colours.
TISSUE_COLORS = {"CSF": "#00a4bb", "GM": "#ffb000", "WM": "#e50000"}
TISSUES = ("CSF", "GM", "WM")
# Controls vs other scans. Validated with the dataviz palette checks
# (CVD dE 26.6); every use also carries a text label.
GROUP_COLORS = {"controls": "#257de0", "non-controls": "#f47230"}

# Slices, in world mm: axial z, sagittal x, coronal y.
SLICES_MM = (("z", 0), ("z", 20), ("x", -5), ("x", -30), ("y", -20))

TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"

STYLE = {
    "font.size": 11,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "axes.edgecolor": "#bdbdbd",
    "axes.labelcolor": TEXT,
    "axes.titlecolor": TEXT,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": TEXT_2,
    "ytick.color": TEXT_2,
    "xtick.labelcolor": TEXT_2,
    "ytick.labelcolor": TEXT,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "legend.frameon": False,
}


def apply_style(base=None):
    """Set the shared style. base: a larger base font size (points) for a
    figure with large panels; the other sizes scale with it."""
    plt.rcParams.update(STYLE)
    if base:
        k = base / STYLE["font.size"]
        for key in ("font.size", "axes.titlesize", "axes.labelsize",
                    "xtick.labelsize", "ytick.labelsize", "legend.fontsize"):
            v = STYLE.get(key, STYLE["font.size"])
            plt.rcParams[key] = v * k if isinstance(v, (int, float)) else base


# ---------------------------------------------------------------------------
# Matrix columns <-> volumes
# ---------------------------------------------------------------------------

def voxel_grid(index_path, template_path):
    """Flat (Fortran-order) voxel indices, grid shape and template image,
    for drawing matrix columns as volumes."""
    import nibabel as nib
    import pyarrow.parquet as pq

    t = pq.read_table(index_path)
    shape = tuple(int(x) for x in t.schema.metadata[b"nifti_shape"].decode().split(","))
    ijk = tuple(t.column(c).to_numpy() for c in ("i", "j", "k"))
    img = nib.load(template_path)
    if img.shape[:3] != shape:
        raise ValueError(f"{template_path}: shape {img.shape} is not the voxel-index grid {shape}")
    flat = np.ravel_multi_index(ijk, shape, order="F")
    return flat, shape, np.asanyarray(img.dataobj, dtype=np.float32)


def template_affine(template_path):
    import nibabel as nib

    return nib.load(template_path).affine


def to_volume(values, flat, shape):
    vol = np.full(int(np.prod(shape)), np.nan, dtype=np.float32)
    vol[flat] = values
    return vol.reshape(shape, order="F")


# ---------------------------------------------------------------------------
# Brain slices
# ---------------------------------------------------------------------------

def slice_index(affine, axis, mm):
    """Voxel index along axis ('x', 'y' or 'z') nearest world coordinate mm."""
    a = "xyz".index(axis)
    inv = np.linalg.inv(affine)
    world = np.zeros(4)
    world[a], world[3] = mm, 1.0
    vox = inv @ world
    # The voxel axis that carries this world axis (the grid may be permuted).
    v = int(np.argmax(np.abs(affine[a, :3])))
    return v, int(round(vox[v]))


def take_slice(vol, affine, axis, mm):
    """2-D slice, rotated so anterior/superior point up and left is on the left."""
    v, idx = slice_index(affine, axis, mm)
    idx = int(np.clip(idx, 0, vol.shape[v] - 1))
    s = np.take(vol, idx, axis=v)
    return np.rot90(s)


def slice_strip(vol, affine, slices=SLICES_MM, crop_from=None):
    """The slices side by side as one 2-D image, NaN between them. Each slice
    is cropped to the bounding box of crop_from's finite voxels (default
    vol's own), so the brains sit close together."""
    ref = vol if crop_from is None else crop_from
    parts = []
    for axis, mm in slices:
        s = take_slice(vol, affine, axis, mm)
        r = take_slice(ref, affine, axis, mm)
        keep = np.isfinite(r) & (r != 0) if crop_from is not None else np.isfinite(r)
        if keep.any():
            rows = np.where(keep.any(axis=1))[0]
            cols = np.where(keep.any(axis=0))[0]
            s = s[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]
        parts.append(s)
    h = max(p.shape[0] for p in parts)
    gap = np.full((h, 3), np.nan, dtype=np.float32)
    out = []
    for i, p in enumerate(parts):
        pad = h - p.shape[0]
        top = pad // 2
        p = np.pad(p.astype(np.float32), ((top, pad - top), (0, 0)), constant_values=np.nan)
        out.append(p)
        if i < len(parts) - 1:
            out.append(gap)
    return np.hstack(out)


def brain_panel(ax, strip, cmap, vmin, vmax, midpoint=None, label="", categories=None, cax=None):
    """Draw a slice strip, NaN transparent, with a colourbar attached to its
    right edge. With a midpoint, a diverging map is centred on it
    (TwoSlopeNorm). With categories ({value: (colour, text)}), the strip is
    drawn in those colours with a legend in place of the colourbar. cax:
    the colourbar's axes; default, one attached to the right of ax."""
    import matplotlib.colors as mcolors
    from matplotlib.patches import Patch
    from mpl_toolkits.axes_grid1 import make_axes_locatable

    ax.set_axis_off()
    if categories:
        keys = sorted(categories)
        cm = mcolors.ListedColormap([categories[k][0] for k in keys])
        cm.set_bad(alpha=0.0)
        lut = {k: i for i, k in enumerate(keys)}
        idx = np.full(strip.shape, np.nan)
        for k, i in lut.items():
            idx[strip == k] = i
        ax.imshow(np.ma.masked_invalid(idx), cmap=cm, vmin=-0.5, vmax=len(keys) - 0.5,
                  interpolation="nearest", aspect="equal")
        ax.legend(handles=[Patch(facecolor=categories[k][0], label=categories[k][1]) for k in keys],
                  loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=_fs(0.77), frameon=False)
        return None
    cm = plt.get_cmap(cmap).copy() if isinstance(cmap, str) else cmap.copy()
    cm.set_bad(alpha=0.0)
    if midpoint is None:
        norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
    else:
        norm = mcolors.TwoSlopeNorm(vcenter=midpoint, vmin=vmin, vmax=vmax)
    im = ax.imshow(np.ma.masked_invalid(strip), cmap=cm, norm=norm,
                   interpolation="nearest", aspect="equal")
    if cax is None:
        cax = make_axes_locatable(ax).append_axes("right", size="1.6%", pad=0.08)
    cb = plt.colorbar(im, cax=cax)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=_fs(0.73), length=0)
    if label:
        cb.set_label(label, fontsize=_fs(0.77), color=TEXT_2)
    return im


# ---------------------------------------------------------------------------
# Ridges and bars
# ---------------------------------------------------------------------------

def _kde(values, grid, max_n=20000, seed=0, bw=None):
    from scipy.stats import gaussian_kde

    v = values[np.isfinite(values)]
    if v.size < 3 or np.ptp(v) == 0:
        return None
    if v.size > max_n:
        v = np.random.default_rng(seed).choice(v, max_n, replace=False)
    try:
        return gaussian_kde(v, bw_method=bw)(grid)
    except np.linalg.LinAlgError:
        return None


def ridge(ax, values_by_group, colors, xlim, lines=(), order=None, scale=1.2, bw=None,
          empty_text="no values"):
    """Ridge densities, one per group, bottom to top in `order`.

    Values outside xlim are clipped to its edges first, so the tails show
    as a bump at the edge rather than vanishing. bw is gaussian_kde's
    bw_method; widen it for values that take few distinct levels (a % of a
    few hundred scans), or the density shows a comb.
    """
    order = list(order or values_by_group)
    grid = np.linspace(xlim[0], xlim[1], 512)
    dens = {}
    for g in order:
        v = np.asarray(values_by_group.get(g, []), dtype=np.float64)
        dens[g] = _kde(np.clip(v, xlim[0], xlim[1]), grid, bw=bw)
    peak = max([d.max() for d in dens.values() if d is not None] or [1.0])
    for i, g in enumerate(order):
        d = dens[g]
        if d is None:
            continue
        y = i + scale * d / peak
        ax.fill_between(grid, i, y, color=colors[g], alpha=0.5, linewidth=0, zorder=2 + 2 * (len(order) - i))
        ax.plot(grid, y, color=colors[g], linewidth=1.2, zorder=3 + 2 * (len(order) - i))
    if all(d is None for d in dens.values()):
        ax.text(0.5, 0.5, empty_text, transform=ax.transAxes, ha="center", va="center",
                color=TEXT_2, fontsize=_fs(0.9))
    for x in lines:
        ax.axvline(x, color=TEXT, linewidth=1.0, zorder=50)
    ax.set_xlim(xlim)
    ax.set_ylim(-0.05, len(order) - 1 + scale + 0.1)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order)
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)


def pct_bars(ax, pcts, colors, title, order=None, xmax=None):
    """Horizontal % bars, one per row label, with value labels."""
    order = list(order or pcts)
    vals = [pcts.get(r, np.nan) for r in order]
    ax.barh(range(len(order)), vals, height=0.72, color=[colors[r] for r in order], zorder=3)
    finite = [v for v in vals if np.isfinite(v)]
    top = xmax if xmax is not None else max(finite + [0.0])
    top = top if top > 0 else 1.0
    for y, v in enumerate(vals):
        txt = "NA" if not np.isfinite(v) else fmt_pct(v)
        ax.text((v if np.isfinite(v) else 0) + 0.02 * top, y, txt,
                va="center", ha="left", fontsize=_fs(0.82), color=TEXT)
    ax.set_xlim(0, top * 1.35)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order)
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)
    ax.set_title(title, fontsize=_fs(0.95))


def _fs(k):
    """A font size relative to the style's base size, so a figure drawn
    with a larger base (apply_style(base=...)) scales every label."""
    return k * plt.rcParams["font.size"]


def fmt_pct(v):
    if v == 0:
        return "0 %"
    if v < 0.1:
        return f"{v:.2f} %"
    if v < 10:
        return f"{v:.1f} %"
    return f"{v:.0f} %"
