"""Command line: python -m nmzarr convert ..."""

import argparse

from .convert import convert


def main(argv=None):
    ap = argparse.ArgumentParser(prog="nmzarr", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("convert", help="PCNtoolkit 1.4 model zips -> Zarr v3 store")
    c.add_argument("--models-dir", required=True,
                   help="directory of Models_n<MARKER>_c<CHUNK>.zip")
    c.add_argument("--mask", required=True,
                   help="NIfTI mask the matrices were built with "
                        "(templates/tissue/Mask_2mm_dil2.nii.gz)")
    c.add_argument("--voxel-index", required=True,
                   help="voxel-index table of that mask, matrix column -> (i, j, k) "
                        "(templates/UKB/mask_2mm_voxel_index.parquet)")
    c.add_argument("--family", required=True, help="family name, e.g. ukb_blr_agesex")
    c.add_argument("--out", required=True, help="output store path (must not exist)")
    c.add_argument("--markers", help="comma-separated subset, e.g. FA,MD (default: all)")
    args = ap.parse_args(argv)
    if args.cmd == "convert":
        markers = args.markers.split(",") if args.markers else None
        convert(args.models_dir, args.mask, args.voxel_index, args.family, args.out, markers=markers)


if __name__ == "__main__":
    main()
