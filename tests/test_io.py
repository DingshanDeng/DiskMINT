"""Tests for diskmint.io (step 3.3): small hand-written files, plus the regression baseline if it exists."""

import os
import warnings
from pathlib import Path

import numpy as np
import pytest

from diskmint import io as dio
from diskmint import modelgrid, disk_density as dd

NR, NT, NP = 5, 4, 1
RI = np.logspace(12, 14, NR + 1)
THETAI = np.linspace(0.1, np.pi / 2, NT + 1)
PHII = np.array([0.0, 2 * np.pi])


def write_amr_grid(folder):
    with open(os.path.join(folder, 'amr_grid.inp'), 'w') as f:
        f.write('1\n0\n100\n0\n1 1 0\n%d %d %d\n' % (NR, NT, NP))
        for a in (RI, THETAI, PHII):
            for v in a:
                f.write('%.13e\n' % v)


def write_field(path, arr, nspec_line=True):
    """RADMC-3D ASCII scalar field; arr is (nr, nt, np[, nspec]), r varies fastest in the file."""
    with open(path, 'w') as f:
        f.write('1\n%d\n' % (NR * NT * NP))
        if nspec_line:
            f.write('%d\n' % arr.shape[3])
            for s in range(arr.shape[3]):
                np.savetxt(f, arr[..., s].ravel(order='F'))
        else:
            np.savetxt(f, arr.ravel(order='F'))


def write_grid3d(path, arr):
    with open(path, 'w') as f:
        f.write(' '.join(str(n) for n in arr.shape) + '\n')
        np.savetxt(f, arr.ravel())


@pytest.fixture
def model(tmp_path):
    rng = np.random.default_rng(1)
    write_amr_grid(tmp_path)
    rho = rng.random((NR, NT, NP, 3))
    write_field(tmp_path / 'dust_density.inp', rho)
    tgas = rng.random((NR, NT, NP))
    write_field(tmp_path / 'gas_temperature.inp', tgas, nspec_line=False)
    g2d = rng.random((NR, NT, NP))
    write_grid3d(tmp_path / 'ratio_g2d_grid.dat', g2d)
    return tmp_path, rho, tgas, g2d


def test_amr_grid(model):
    folder = model[0]
    g = dio.read_amr_grid(folder)
    assert g.shape == (NR, NT, NP) and g.ncells == NR * NT * NP
    np.testing.assert_allclose(g.ri, RI, rtol=1e-12)
    np.testing.assert_allclose(g.rc, np.sqrt(RI[1:] * RI[:-1]), rtol=1e-12)
    np.testing.assert_array_equal(g.rc_geometric, g.rc)
    np.testing.assert_allclose(g.rc_arithmetic, 0.5 * (RI[1:] + RI[:-1]), rtol=1e-12)
    R, z = g.cylindrical()
    np.testing.assert_allclose(np.hypot(R, z), np.repeat(g.rc[:, None], NT, axis=1))
    # same walls and centres as the vendored radmc3dPy reader
    gd = modelgrid.radmc3dGrid()
    gd.readSpatialGrid(fname=str(folder / 'amr_grid.inp'))
    np.testing.assert_array_equal(g.ri, gd.xi)
    np.testing.assert_array_equal(g.thetac, gd.y)
    np.testing.assert_array_equal(g.rc_geometric, gd.x)


def test_scalar_fields(model):
    folder, rho, tgas, g2d = model
    a = dio.read_scalar_field(str(folder / 'dust_density.inp'))
    assert a.shape == (NR, NT, NP, 3)
    np.testing.assert_allclose(a, rho, rtol=1e-15)
    b = dio.read_scalar_field(str(folder / 'gas_temperature.inp'), dio.read_amr_grid(folder))
    assert b.shape == (NR, NT, NP)
    np.testing.assert_allclose(b, tgas, rtol=1e-15)
    np.testing.assert_allclose(dio.read_grid3d(str(folder / 'ratio_g2d_grid.dat')), g2d, rtol=1e-15)
    np.testing.assert_array_equal(dio.read_grid3d(str(folder / 'ratio_g2d_grid.dat')),
                                  dd.load_3dgrid_from_dat(str(folder / 'ratio_g2d_grid.dat')))


def test_scalar_field_errors(model):
    folder = model[0]
    with pytest.raises(ValueError, match='cells'):
        dio.read_scalar_field(str(folder / 'dust_density.inp'), (NR + 1, NT, NP))
    with open(folder / 'bad.inp', 'w') as f:
        f.write('1\n%d\n2\n1.0\n2.0\n' % (NR * NT * NP))
    with pytest.raises(ValueError, match='expected'):
        dio.read_scalar_field(str(folder / 'bad.inp'))
    with pytest.raises(ValueError, match='binary'):
        dio.read_scalar_field(str(folder / 'dust_density.binp'))


@pytest.mark.parametrize('sub', ['', 'vhse'])
def test_vhse_iterations(model, sub):
    folder, rho, tgas, g2d = model
    (folder / 'vhse').mkdir()
    for i in (0, 1, 2, 10):
        write_field(folder / sub / ('dust_density_mdust_VHSE_%d.dat' % i), rho * (i + 1))
        write_field(folder / sub / ('gas_temperature_mdust_VHSE_%d.inp' % i), tgas + i, nspec_line=False)
        write_field(folder / sub / ('dust_temperature_originalmidplane_mdust_VHSE_%d.dat' % i), rho - i)
        if i:
            write_grid3d(folder / sub / ('ratio_g2d_grid_VHSE_%d.dat' % i), g2d * i)
    d = dio.read_vhse_iterations(str(folder), 'dust_density')
    assert list(d) == [0, 1, 2, 10]
    np.testing.assert_allclose(d[10], rho * 11, rtol=1e-15)
    t = dio.read_vhse_iterations(str(folder), 'gas_temperature')
    np.testing.assert_allclose(t[2], tgas + 2, rtol=1e-15)
    # the 'originalmidplane' files are not mistaken for dust_temperature snapshots
    assert dio.read_vhse_iterations(str(folder), 'dust_temperature') == {}
    assert list(dio.read_vhse_iterations(str(folder), 'dust_temperature_originalmidplane')) == [0, 1, 2, 10]
    r = dio.read_vhse_iterations(str(folder), 'ratio_g2d')
    assert list(r) == [1, 2, 10]
    np.testing.assert_allclose(r[2], g2d * 2, rtol=1e-15)
    with pytest.raises(ValueError):
        dio.read_vhse_iterations(str(folder), 'nope')


def test_sed_and_stars(tmp_path):
    lam = np.array([0.1, 1.0, 10.0, 1000.0])
    fnu = np.array([1e-25, 2e-22, 3e-23, 4e-26])
    with open(tmp_path / 'spectrum.out', 'w') as f:
        f.write('1\n%d\n\n' % lam.size)
        for x, y in zip(lam, fnu):
            f.write('%.13e %.13e\n' % (x, y))
    l, y = dio.read_sed(str(tmp_path))
    np.testing.assert_array_equal(l, lam)
    np.testing.assert_allclose(y, fnu, rtol=1e-13)
    np.testing.assert_allclose(dio.read_sed(str(tmp_path), kind='jy', dpc=140)[1], fnu / 140 ** 2 / 1e-23,
                               rtol=1e-13)
    np.testing.assert_allclose(dio.read_sed(str(tmp_path), kind='nufnu')[1], 2.99792458e10 / (lam * 1e-4) * fnu,
                               rtol=1e-6)
    with pytest.raises(ValueError):
        dio.read_sed(str(tmp_path), kind='mag')

    # stars.inp: one star with a tabulated spectrum, one blackbody star
    with open(tmp_path / 'stars.inp', 'w') as f:
        f.write('2\n2 %d\n' % lam.size)
        f.write('7e10 2e33 0 0 0\n7e10 1e33 0 0 0\n')
        np.savetxt(f, lam)
        np.savetxt(f, fnu)
        f.write('-4000\n')
    st = dio.read_stars(str(tmp_path))
    assert st['flux'].shape == (2, lam.size)
    np.testing.assert_allclose(st['flux'][0], fnu, rtol=1e-13)
    np.testing.assert_allclose(st['mstar'], [2e33, 1e33])
    # blackbody: the Rayleigh-Jeans tail at 1 mm, pi B_nu (R/d)^2 ~ pi 2 nu^2 k T / c^2 (R/1pc)^2
    nu = 2.99792458e10 / 0.1
    rj = np.pi * 2 * nu ** 2 * 1.3807e-16 * 4000 / 2.99792458e10 ** 2 * (7e10 / 3.08572e18) ** 2
    assert st['flux'][1, -1] == pytest.approx(rj, rel=1e-3)


def write_chem(folder, name, nr=3, nz=4, ncol_end=4, prefix=''):
    r = np.repeat(np.logspace(12, 14, nr), nz)
    zr = np.tile(np.linspace(0, 0.5, nz), nr)
    nH = 1e8 * (np.arange(nr * nz) + 1)
    with open(os.path.join(folder, 'COinitgrid-%s%s-cyl.dat' % (prefix, name)), 'w') as f:
        f.write('ROW NUMBER=%d (cgs units)\nNr=%d\nNz=%d\n' % (nr * nz, nr, nz))
        f.write('r[cm],z/r,z[cm],n_H[cm**-3],Tgas[K],Tdust[K]\n')
        for k in range(nr * nz):
            f.write(' %.3E, %.3E, %.3E, %.3E, %.3E, %.3E\n' % (r[k], zr[k], r[k] * zr[k], nH[k], 20 + k, 10 + k))
    end = np.column_stack([r, r * zr] + [np.full(nr * nz, -4.0 - j) for j in range(ncol_end - 2)])
    np.savetxt(os.path.join(folder, 'COendgrid-net1-%s%s-cyl.chem' % (prefix, name)), end, fmt='%13.5e')
    return nr, nz, nH


def test_chemistry(tmp_path):
    nr, nz, nH = write_chem(tmp_path, 'm1')
    write_chem(tmp_path, 'm1', prefix='GSinit_')
    init, end = dio.find_chem_files(str(tmp_path))
    assert os.path.basename(init) == 'COinitgrid-m1-cyl.dat'
    assert os.path.basename(end) == 'COendgrid-net1-m1-cyl.chem'
    g = dio.read_chemistry(str(tmp_path))
    assert (g.nr, g.nz) == (nr, nz)
    assert g['Tgas'].shape == (nr, nz) and g['Tgas'][1, 0] == 20 + nz
    np.testing.assert_allclose(g['nH'].ravel(), nH, rtol=1e-3)
    assert g.zr.shape == (nz,) and g.r.shape == (nr,)
    np.testing.assert_allclose(g.number_density('C18O'), g['nH'] * 1e-5)
    assert 'lgX(H2)' in g and 'nope' not in g
    with pytest.raises(KeyError):
        g['nope']
    gs = dio.read_chemistry(str(tmp_path), stage='GSinit')
    assert gs.paths[0].endswith('COinitgrid-GSinit_m1-cyl.dat') and gs.paths[1].endswith('GSinit_m1-cyl.chem')
    # end grid shape inferred without the init grid
    e = dio.read_chem_endgrid(end)
    assert (e.nr, e.nz) == (nr, nz)


def test_chemistry_ice_columns_and_ambiguity(tmp_path):
    write_chem(tmp_path, 'a', ncol_end=9)
    g = dio.read_chemistry(str(tmp_path), name='a', network='net1')
    assert 'lgX(JH2O)' in g
    with pytest.raises(ValueError, match='pass names'):
        np.savetxt(tmp_path / 'odd.chem', np.zeros((4, 5)))
        dio.read_chem_endgrid(str(tmp_path / 'odd.chem'))
    write_chem(tmp_path, 'b')
    with pytest.raises(ValueError, match='several'):
        dio.find_chem_files(str(tmp_path))
    # no network result yet: only the input grid
    os.remove(tmp_path / 'COendgrid-net1-b-cyl.chem')
    assert 'lgX(H2)' not in dio.read_chemistry(str(tmp_path), name='b')
    with pytest.raises(FileNotFoundError):
        dio.find_chem_files(str(tmp_path), name='c')


def test_chemistry_grid_mismatch_warns(tmp_path):
    write_chem(tmp_path, 'm')
    p = tmp_path / 'COendgrid-net1-m-cyl.chem'
    d = np.loadtxt(p)
    d[:, 0] *= 2
    np.savetxt(p, d, fmt='%13.5e')
    with pytest.warns(UserWarning, match='differs'):
        dio.read_chemistry(str(tmp_path))


BASELINE = Path(os.environ.get('DISKMINT_BASELINE_DIR',
                               Path.home() / 'diskmint_baselines' / 'v1.8.0-phase2_1ms')) / 'output' / 'baseline_1ms'


@pytest.mark.skipif(not BASELINE.is_dir(), reason='regression baseline not found (set DISKMINT_BASELINE_DIR)')
def test_baseline_matches_existing_readers(monkeypatch):
    """The readers reproduce the arrays the vendored radmc3dPy reader and DiskMINT's own loaders give."""
    g = dio.read_amr_grid(str(BASELINE))
    monkeypatch.chdir(BASELINE)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        d = modelgrid.readData(ddens=True, dtemp=True)
    np.testing.assert_array_equal(dio.read_scalar_field(str(BASELINE / 'dust_density.inp'), g), d.rhodust)
    np.testing.assert_array_equal(dio.read_scalar_field(str(BASELINE / 'dust_temperature.dat'), g), d.dusttemp)
    it = dio.read_vhse_iterations(str(BASELINE), 'dust_density', g)
    assert len(it) >= 1
    last = max(it)
    np.testing.assert_array_equal(
        it[last], modelgrid.radmc3dData(d.grid)._scalarfieldReader(
            fname=str(BASELINE / ('dust_density_mdust_VHSE_%d.dat' % last)), ndim=4))
    np.testing.assert_array_equal(dio.read_grid3d(str(BASELINE / 'ratio_g2d_grid.dat')),
                                  dd.load_3dgrid_from_dat(str(BASELINE / 'ratio_g2d_grid.dat')))
    lam, fnu = dio.read_sed(str(BASELINE))
    ref = np.loadtxt(BASELINE / 'spectrum.out', skiprows=3)
    np.testing.assert_array_equal(np.column_stack([lam, fnu]), ref)
    cg = dio.read_chemistry(str(BASELINE))
    init, end = dio.find_chem_files(str(BASELINE))
    raw = np.loadtxt(init, skiprows=4, delimiter=',')
    np.testing.assert_array_equal(np.column_stack(list(cg.columns.values())[:raw.shape[1]]), raw)
    np.testing.assert_array_equal(cg['lgX(C18O)'].ravel(), np.loadtxt(end)[:, 3])
