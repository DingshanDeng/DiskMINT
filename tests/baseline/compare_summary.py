#!/usr/bin/env python
"""Compare two DiskMINT model folders through physical summary quantities.

``compare_baseline.py`` checks every number to rtol=1e-10, which is right for
pure refactoring. But the RADMC-3D Monte Carlo turns *any* change, even a
last-bit one, into photon-noise-level differences in individual cells. To judge
an intended physics change (e.g. a constant's value) or a rerun with another
thread count (e.g. a GARDEN grid point), compare integrated quantities instead,
and put them next to a measured noise level.

Usage:
    python compare_summary.py REF NEW [--noise NOISE] [--name MODEL_NAME]

REF, NEW, NOISE are folders holding one model's files (``dust_density.inp``,
``dust_temperature.dat``, ``ratio_g2d_grid.dat``, ``amr_grid.inp``, optional
``gas_temperature.inp``, ``spectrum*.out``, ``COinitgrid-*.dat`` and
``COendgrid-*.chem``), e.g. ``<run>/output/<model_name>``. If a folder holds
a single sub-folder with those files, that sub-folder is used.
NOISE is a run that differs from REF by noise only (no physics change); its
differences give the scale to judge NEW against.
"""

import argparse
import glob
import os
import sys

import numpy as np

AU = 1.49598e13


# --------------------------------------------------------------------------
# readers
# --------------------------------------------------------------------------

def _find_model_dir(path):
    if os.path.isfile(os.path.join(path, "amr_grid.inp")):
        return path
    subs = [d for d in glob.glob(os.path.join(path, "**", "amr_grid.inp"), recursive=True)]
    if len(subs) == 1:
        return os.path.dirname(subs[0])
    raise FileNotFoundError(f"no unique model folder (amr_grid.inp) under {path}: {subs}")


def read_amr_grid(d):
    """Cell centres and volumes of a regular spherical RADMC-3D grid."""
    tok = open(os.path.join(d, "amr_grid.inp")).read().split()
    nr, nth, nph = int(tok[7]), int(tok[8]), int(tok[9])
    vals = np.array(tok[10:10 + nr + 1 + nth + 1 + nph + 1], dtype=float)
    ri, thi, phi = vals[:nr + 1], vals[nr + 1:nr + nth + 2], vals[nr + nth + 2:]
    rc = 0.5 * (ri[1:] + ri[:-1])
    thc = 0.5 * (thi[1:] + thi[:-1])
    dvol_r = (ri[1:] ** 3 - ri[:-1] ** 3) / 3.0
    dvol_t = np.cos(thi[:-1]) - np.cos(thi[1:])
    dphi = (phi[1:] - phi[:-1]) if nph > 1 or phi[-1] > phi[0] else np.array([2 * np.pi])
    vol = dvol_r[:, None, None] * dvol_t[None, :, None] * dphi[None, None, :]
    return rc, thc, vol


def read_radmc_field(path, shape):
    """dust_density.inp / dust_temperature.dat / gas_temperature.inp -> (nr,nth,nph,nspec)."""
    tok = open(path).read().split()
    ncell = int(tok[1])
    if "gas_temperature" in os.path.basename(path):
        nspec, start = 1, 2
    else:
        nspec, start = int(tok[2]), 3
    data = np.array(tok[start:start + ncell * nspec], dtype=float)
    return data.reshape((nspec,) + tuple(shape[::-1])).transpose(3, 2, 1, 0)


def read_g2d(d, shape):
    path = os.path.join(d, "ratio_g2d_grid.dat")
    if not os.path.isfile(path):
        return None
    arr = np.loadtxt(path, skiprows=1)
    return arr.reshape(shape)


def read_spectrum(d):
    for name in ("spectrum_VHSE_final.out", "spectrum_GS_settled.out", "spectrum.out", "spectrum_init_GS.out"):
        path = os.path.join(d, name)
        if os.path.isfile(path):
            tok = open(path).read().split()
            n = int(tok[1])
            arr = np.array(tok[2:2 + 2 * n], dtype=float).reshape(n, 2)
            return name, arr[:, 0], arr[:, 1]
    return None, None, None


def read_chemistry(d):
    """C18O and H2 column densities vs radius from COinitgrid + COendgrid."""
    ends = sorted(glob.glob(os.path.join(d, "COendgrid-*.chem")))
    inits = [f for f in sorted(glob.glob(os.path.join(d, "COinitgrid-*.dat"))) if "GSinit" not in f]
    if not ends or not inits:
        return None
    nh = np.loadtxt(inits[0], skiprows=4, delimiter=",")[:, 3]
    end = np.loadtxt(ends[0])
    r, z, logx_h2, logx_c18o = end[:, 0], end[:, 1], end[:, 2], end[:, 3]
    out = {}
    for label, logx in (("C18O", logx_c18o), ("H2", logx_h2)):
        n = nh * 10 ** logx
        radii = np.unique(r)
        col = np.array([2 * np.trapezoid(n[r == ri][np.argsort(z[r == ri])], np.sort(z[r == ri]))
                        for ri in radii])
        out[label] = (radii, col)
    return out


# --------------------------------------------------------------------------
# summary
# --------------------------------------------------------------------------

RADIAL_BINS_AU = [(0.0, 1.0), (1.0, 10.0), (10.0, 100.0), (100.0, 1e5)]


def summarize(d):
    d = _find_model_dir(d)
    rc, thc, vol = read_amr_grid(d)
    shape = (len(rc), len(thc), vol.shape[2])
    rhod = read_radmc_field(os.path.join(d, "dust_density.inp"), shape)
    tdust = read_radmc_field(os.path.join(d, "dust_temperature.dat"), shape)
    mdust_cell = rhod * vol[..., None]
    s = {}
    s["dust mass [g]"] = mdust_cell.sum()
    s["<Tdust>_mass [K]"] = (mdust_cell * tdust).sum() / mdust_cell.sum()

    g2d = read_g2d(d, shape)
    rhog = rhod.sum(axis=3) * (g2d if g2d is not None else 100.0)
    mgas_cell = rhog * vol
    s["gas mass [g]"] = mgas_cell.sum()
    zr = np.abs(np.pi / 2 - thc)[None, :, None] * np.ones(shape)
    s["<z/r>_gas mass"] = (mgas_cell * zr).sum() / mgas_cell.sum()
    s["<z/r>_dust mass"] = (mdust_cell.sum(axis=3) * zr).sum() / mdust_cell.sum()

    gpath = os.path.join(d, "gas_temperature.inp")
    tgas = read_radmc_field(gpath, shape)[..., 0] if os.path.isfile(gpath) else None
    if tgas is not None:
        s["<Tgas>_mass [K]"] = (mgas_cell * tgas).sum() / mgas_cell.sum()

    r_au = rc[:, None, None] / AU * np.ones(shape)
    for lo, hi in RADIAL_BINS_AU:
        m = (r_au >= lo) & (r_au < hi)
        md = mdust_cell.sum(axis=3)
        if md[m].sum() > 0:
            td = (mdust_cell * tdust).sum(axis=3)
            s[f"<Tdust>_mass r={lo:g}-{hi:g}au"] = td[m].sum() / md[m].sum()
            if tgas is not None:
                s[f"<Tgas>_mass r={lo:g}-{hi:g}au"] = (mgas_cell * tgas)[m].sum() / mgas_cell[m].sum()
            s[f"<z/r>_gas r={lo:g}-{hi:g}au"] = (mgas_cell * zr)[m].sum() / mgas_cell[m].sum()

    name, lam, fnu = read_spectrum(d)
    if lam is not None:
        nu = 2.99792458e14 / lam
        for lam0 in (10.0, 100.0, 870.0, 1300.0, 3000.0):
            if lam.min() <= lam0 <= lam.max():
                s[f"SED Fnu({lam0:g}um)"] = np.exp(np.interp(np.log(lam0), np.log(lam), np.log(fnu)))
        s["SED int Fnu dnu"] = np.trapezoid(fnu[::-1], nu[::-1])

    chem = read_chemistry(d)
    if chem is not None:
        r, col = chem["C18O"]
        s["C18O number"] = np.trapezoid(2 * np.pi * r * col, r)
        for rr in (10.0, 30.0, 100.0, 300.0):
            if r.min() <= rr * AU <= r.max():
                s[f"N(C18O) r={rr:g}au"] = np.exp(np.interp(np.log(rr * AU), np.log(r), np.log(np.maximum(col, 1e-300))))
        r2, col2 = chem["H2"]
        s["H2 number"] = np.trapezoid(2 * np.pi * r2 * col2, r2)
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ref")
    ap.add_argument("new")
    ap.add_argument("--noise", help="a run that differs from REF by noise only")
    ap.add_argument("--rtol", type=float, default=None,
                    help="exit 1 if any |rel diff| exceeds max(rtol, 3 x noise rel diff)")
    args = ap.parse_args(argv)

    a, b = summarize(args.ref), summarize(args.new)
    c = summarize(args.noise) if args.noise else None
    keys = [k for k in a if k in b]
    w = max(len(k) for k in keys)
    hdr = f"{'quantity':<{w}}  {'REF':>12} {'NEW':>12} {'rel diff':>10}"
    if c is not None:
        hdr += f" {'noise':>10} {'ratio':>6}"
    print(hdr)
    print("-" * len(hdr))
    bad = 0
    for k in keys:
        rel = (b[k] - a[k]) / a[k] if a[k] != 0 else np.nan
        line = f"{k:<{w}}  {a[k]:12.5e} {b[k]:12.5e} {rel:+10.2e}"
        lim = args.rtol
        if c is not None and k in c:
            nrel = (c[k] - a[k]) / a[k] if a[k] != 0 else np.nan
            ratio = abs(rel) / abs(nrel) if nrel else np.inf
            line += f" {nrel:+10.2e} {ratio:6.1f}"
            if lim is not None:
                lim = max(lim, 3 * abs(nrel))
        if lim is not None and abs(rel) > lim:
            line += "  <-- exceeds"
            bad += 1
        print(line)
    if args.rtol is not None:
        print(f"\n{len(keys) - bad} / {len(keys)} quantities within tolerance")
        return 1 if bad else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
