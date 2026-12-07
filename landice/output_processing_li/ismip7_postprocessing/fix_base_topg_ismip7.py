#!/usr/bin/env python
"""Make 'base' consistent with 'topg' and the grounded/floating masks.

Fixes the checker's base-vs-bed consistency errors in one postprocessed run
directory, in place (originals are backed up first):
  - wholly grounded cells (sftgrf == 1): base is set to topg;
  - wholly floating cells (sftflf == 1) with base not above topg: base is set
    to topg + 0.02 m.
lithk is adjusted by the opposite amount so orog = base + lithk is unchanged.
"""
import argparse
import glob
import os
import shutil

import netCDF4 as nc
import numpy as np

TOL = 1e-2
FLOAT_OFFSET = 0.02


def _file(run_dir, var):
    return glob.glob(os.path.join(run_dir, f"{var}_*.nc"))[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", help="postprocessed directory, e.g. .../C007")
    parser.add_argument("--backup_dir", required=True)
    args = parser.parse_args()

    os.makedirs(args.backup_dir, exist_ok=True)
    for var in ("base", "lithk"):
        dest = os.path.join(args.backup_dir, os.path.basename(_file(args.run_dir, var)))
        if not os.path.exists(dest):
            shutil.copy2(_file(args.run_dir, var), dest)

    base_ds = nc.Dataset(_file(args.run_dir, "base"), "r+")
    lithk_ds = nc.Dataset(_file(args.run_dir, "lithk"), "r+")
    topg_ds = nc.Dataset(_file(args.run_dir, "topg"))
    grd_ds = nc.Dataset(_file(args.run_dir, "sftgrf"))
    flt_ds = nc.Dataset(_file(args.run_dir, "sftflf"))
    nfix_g = nfix_f = 0
    for i in range(base_ds.dimensions["time"].size):
        base = base_ds["base"][i]
        topg = topg_ds["topg"][i]
        diff = base - topg
        grounded = (grd_ds["sftgrf"][i] == 1) & (np.abs(diff) > TOL)
        floating = (flt_ds["sftflf"][i] == 1) & (diff <= TOL)
        bad = np.ma.filled(grounded | floating, False)
        if not bad.any():
            continue
        new_base = np.ma.array(base, copy=True)
        new_base[np.ma.filled(grounded, False)] = topg[np.ma.filled(grounded, False)]
        fl = np.ma.filled(floating, False)
        new_base[fl] = topg[fl] + FLOAT_OFFSET
        lithk = lithk_ds["lithk"][i]
        shift = np.ma.filled(new_base - base, 0.0)
        shift[~bad] = 0.0
        lithk_ds["lithk"][i] = lithk - shift
        base_ds["base"][i] = new_base
        nfix_g += int(np.ma.filled(grounded, False).sum())
        nfix_f += int(fl.sum())
    for ds in (base_ds, lithk_ds, topg_ds, grd_ds, flt_ds):
        ds.close()
    print(f"fixed {nfix_g} grounded and {nfix_f} floating cell-times in {args.run_dir}")


if __name__ == "__main__":
    main()
