#!/usr/bin/env python
"""Make 'base' consistent with 'topg' and the grounded/floating masks.

Regridding can leave the mean ice base slightly off the bed in cells that the
masks say are wholly grounded (or slightly under it in wholly floating cells),
which the ISMIP7 compliance checker reports as errors. This cosmetic fix, done
in place on a postprocessed run directory:
  - wholly grounded cells (sftgrf == 1): base is set to topg;
  - wholly floating cells (sftflf == 1) with base not above topg: base is set
    to topg + 0.02 m.
lithk is shifted by the opposite amount so orog = base + lithk is unchanged.
Cells that would need an adjustment larger than max_adjust (m) are left alone
and reported.
"""
import argparse
import glob
import os
import shutil

import netCDF4 as nc
import numpy as np

TOL = 1e-2
FLOAT_OFFSET = 0.02
DEFAULT_MAX_ADJUST = 10.0
REQUIRED = ("base", "lithk", "topg", "sftgrf", "sftflf")


def _file(run_dir, var):
    matches = glob.glob(os.path.join(run_dir, f"{var}_*.nc"))
    return matches[0] if matches else None


def fix_base_topg(run_dir, max_adjust=DEFAULT_MAX_ADJUST, backup_dir=None):
    """Fix base/lithk in run_dir in place. Returns (n_fixed, n_skipped)."""
    files = {var: _file(run_dir, var) for var in REQUIRED}
    missing = [var for var, path in files.items() if path is None]
    if missing:
        print(f"base/topg fix skipped: missing {missing} in {run_dir}")
        return 0, 0

    if backup_dir is not None:
        os.makedirs(backup_dir, exist_ok=True)
        for var in ("base", "lithk"):
            dest = os.path.join(backup_dir, os.path.basename(files[var]))
            if not os.path.exists(dest):
                shutil.copy2(files[var], dest)

    base_ds = nc.Dataset(files["base"], "r+")
    lithk_ds = nc.Dataset(files["lithk"], "r+")
    topg_ds = nc.Dataset(files["topg"])
    grd_ds = nc.Dataset(files["sftgrf"])
    flt_ds = nc.Dataset(files["sftflf"])
    n_fixed = n_skipped = 0
    max_seen = 0.0
    for i in range(base_ds.dimensions["time"].size):
        base = base_ds["base"][i]
        topg = topg_ds["topg"][i]
        diff = base - topg
        grounded = np.ma.filled(
            (grd_ds["sftgrf"][i] == 1) & (np.abs(diff) > TOL), False)
        floating = np.ma.filled(
            (flt_ds["sftflf"][i] == 1) & (diff <= TOL), False)
        if not (grounded.any() or floating.any()):
            continue
        new_base = np.ma.array(base, copy=True)
        new_base[grounded] = topg[grounded]
        new_base[floating] = topg[floating] + FLOAT_OFFSET
        shift = np.ma.filled(new_base - base, 0.0)
        bad = grounded | floating
        too_big = bad & (np.abs(shift) > max_adjust)
        n_skipped += int(too_big.sum())
        apply = bad & ~too_big
        if not apply.any():
            continue
        shift[~apply] = 0.0
        max_seen = max(max_seen, float(np.abs(shift).max()))
        base_ds["base"][i] = np.ma.where(apply, new_base, base)
        lithk_ds["lithk"][i] = lithk_ds["lithk"][i] - shift
        n_fixed += int(apply.sum())
    for ds in (base_ds, lithk_ds, topg_ds, grd_ds, flt_ds):
        ds.close()
    print(f"base/topg fix in {run_dir}: adjusted {n_fixed} cell-times "
          f"(max {max_seen:.3f} m); left {n_skipped} cell-times larger than "
          f"{max_adjust} m unchanged")
    return n_fixed, n_skipped


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", help="postprocessed directory, e.g. .../C007")
    parser.add_argument("--backup_dir", default=None,
                        help="copy the original base and lithk files here first")
    parser.add_argument("--max_adjust", type=float, default=DEFAULT_MAX_ADJUST,
                        help="largest adjustment in m (default %(default)s)")
    args = parser.parse_args()
    fix_base_topg(args.run_dir, args.max_adjust, args.backup_dir)


if __name__ == "__main__":
    main()
