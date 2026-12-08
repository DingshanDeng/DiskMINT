"""SED, continuum-image and line-image post-processing (radmc3d_wrapper.sed / image / line, CLI sed|cont|line).

RADMC-3D itself is replaced by a small fake executable that writes ``spectrum.out`` / ``image.out``.
"""

import os
import stat
import sys

import numpy as np
import pytest

from diskmint import cli
from diskmint.errors import RADMC3DError
from diskmint.io.radmc import read_sed
from diskmint.radmc3d_wrapper import batch, control, image, line, sed

FAKE = r'''#!{python}
import sys, os
args = sys.argv[1:]
open('radmc3d_calls.log', 'a').write(' '.join(args) + '\n')
if os.environ.get('FAKE_RADMC_FAIL_SILENT'):
    sys.exit(0)
if args[0] in ('sed', 'spectrum'):
    with open('spectrum.out', 'w') as f:
        f.write('1\n3\n\n')
        for lam, fnu in ((1.0, 1e-20), (10.0, 2e-20), (1000.0, 3e-23)):
            f.write('%g %g\n' % (lam, fnu))
elif args[0] == 'image':
    kw = dict(zip(args[1::2], args[2::2]))
    npix = int(kw.get('npix', 8))
    nlam = int(kw.get('linenlam', 1)) if 'iline' in kw else 1
    lam0 = float(kw.get('lambda', 1300.0))
    au = 1.496e13
    pix = float(kw.get('sizeau', 100.0)) * au / npix
    with open('image.out', 'w') as f:
        f.write('1\n%d %d\n%d\n%.10e %.10e\n' % (npix, npix, nlam, pix, pix))
        for i in range(nlam):
            f.write('%.10e\n' % (lam0 * (1 + 1e-5 * (i - nlam // 2))))
        f.write('\n')
        for i in range(nlam):
            for iy in range(npix):
                for ix in range(npix):
                    f.write('%.6e\n' % (1e-15 * (1 + ix + 10 * iy + 100 * i)))
            f.write('\n')
'''


@pytest.fixture
def fake_radmc(tmp_path):
    exe = tmp_path / 'fake_radmc3d'
    exe.write_text(FAKE.replace('{python}', sys.executable))
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    return str(exe)


def _model(tmp_path, name='diskmintmodelA'):
    d = tmp_path / name
    d.mkdir()
    (d / 'radmc3d.inp').write_text('nphot = 1000000\nscattering_mode_max = 0\niranfreqmode = 1\nsetthreads = 1\n'
                                   'modified_random_walk = 1\nistar_sphere = 1\nitempdecoup  = 1\n')
    for f in ('stars.inp', 'amr_grid.inp', 'dust_temperature.dat', 'dust_density.inp', 'wavelength_micron.inp'):
        (d / f).write_text('x\n')
    (d / 'dustopac.inp').write_text('2\n1\n====\n1\n0\nfoo\n----\n')
    (d / 'vhse_big_VHSE_3.dat').write_text('not copied to scratch\n')
    return d


# ---------------------------------------------------------------- control / batch

def test_update_radmc3d_inp_keeps_other_lines(tmp_path):
    d = _model(tmp_path)
    params = control.update_radmc3d_inp(str(d), backup=True, nphot_spec=1e7, setthreads=4, nphot=None)
    assert params['nphot_spec'] == '10000000' and params['setthreads'] == '4'
    assert params['nphot'] == '1000000' and params['itempdecoup'] == '1'
    lines = (d / 'radmc3d.inp').read_text().splitlines()
    assert lines[0] == 'nphot = 1000000' and lines[1] == 'nphot_spec = 10000000'
    assert (d / 'radmc3d.inp.bak').exists()


def test_scattering_mode_5_needs_scattering_matrix(tmp_path):
    d = _model(tmp_path)
    with pytest.raises(ValueError, match='input style 10'):
        control.update_radmc3d_inp(str(d), scattering_mode_max=5)
    control.update_radmc3d_inp(str(d), scattering_mode_max=1)
    assert control.read_radmc3d_inp(str(d))['scattering_mode_max'] == '1'


def test_find_and_select_models(tmp_path):
    a, b = _model(tmp_path, 'diskmintmodelA'), _model(tmp_path, 'diskmintmodelB')
    (tmp_path / 'diskmintmodelC').mkdir()                       # incomplete: skipped
    found = batch.find_model_dirs(str(tmp_path))
    assert [os.path.basename(p) for p in found] == ['diskmintmodelA', 'diskmintmodelB']
    assert batch.select_task(found, 1) == [found[1]]
    with pytest.raises(IndexError):
        batch.select_task(found, 2)
    lst = tmp_path / 'models.txt'
    lst.write_text('# models\n%s\n\n%s\n' % (a, b))
    assert batch.read_listfile(str(lst)) == [str(a), str(b)]


def test_staged_copy_copies_inputs_only(tmp_path):
    d = _model(tmp_path)
    with batch.staged_copy(str(d), scratch_root=str(tmp_path / 'scratch')) as work:
        names = set(os.listdir(work))
        assert 'radmc3d.inp' in names and 'vhse_big_VHSE_3.dat' not in names
    assert not os.path.exists(os.path.dirname(work))


# ---------------------------------------------------------------- SED

def test_run_sed(tmp_path, fake_radmc):
    d = _model(tmp_path)
    out = sed.run_sed(str(d), incl=30, nphot_spec=1e6, radmc3d_bin=fake_radmc, outfile=str(tmp_path / 'o' / 's.out'))
    lam, fnu = read_sed(out)
    np.testing.assert_allclose(lam, [1, 10, 1000])
    assert (d / 'radmc3d_calls.log').read_text().strip() == 'sed incl 30'
    assert control.read_radmc3d_inp(str(d))['nphot_spec'] == '1000000'


def test_run_sed_lambda_file(tmp_path, fake_radmc):
    d = _model(tmp_path)
    lf = tmp_path / 'lams.inp'
    lf.write_text('2\n1.0\n1000.0\n')
    sed.run_sed(str(d), lambda_file=str(lf), radmc3d_bin=fake_radmc)
    assert (d / 'camera_wavelength_micron.inp').read_text() == lf.read_text()
    assert (d / 'radmc3d_calls.log').read_text().strip() == 'spectrum loadlambda'


def test_run_sed_stale_output_is_an_error(tmp_path, fake_radmc, monkeypatch):
    d = _model(tmp_path)
    old = d / 'spectrum.out'
    old.write_text('1\n0\n')
    os.utime(old, (1e9, 1e9))
    monkeypatch.setenv('FAKE_RADMC_FAIL_SILENT', '1')            # exit 0 without writing (RADMC-3D ERROR)
    with pytest.raises(RADMC3DError, match='stale'):
        sed.run_sed(str(d), radmc3d_bin=fake_radmc)


# ---------------------------------------------------------------- images

def test_read_image_and_fits_units(tmp_path, fake_radmc):
    from astropy.io import fits
    d = _model(tmp_path)
    out = image.run_image(str(d), ['lambda', 1254, 'npix', 8, 'sizeau', 100], radmc3d_bin=fake_radmc)
    im = image.read_image_out(out)
    assert im.image.shape == (1, 8, 8) and im.image[0, 0, 1] == pytest.approx(2e-15)   # x runs fastest
    f = image.write_image_fits(im, str(tmp_path / 'a.fits'), dpc=100.0)
    data, hdr = fits.getdata(f), fits.getheader(f)
    expected = 1e-15 * im.sizepix_x * im.sizepix_y / image.PC_CM ** 2 * 1e23 / 100.0 ** 2
    assert data[0, 0, 0] == pytest.approx(expected, rel=1e-6)
    assert hdr['CDELT1'] < 0 < hdr['CDELT2'] and hdr['BUNIT'] == 'JY/PIXEL'
    assert hdr['CDELT2'] == pytest.approx(np.degrees(100 * 1.496e13 / 8 / (100 * image.PC_CM)), rel=1e-6)


def test_stokes_image_layout(tmp_path):
    p = tmp_path / 'image.out'
    vals = np.arange(2 * 3 * 4, dtype=float).reshape(2, 3, 4)          # (ny, nx, stokes) of one frequency
    p.write_text('3\n3 2\n1\n1.0 1.0\n1000.0\n\n' + '\n'.join(' '.join('%g' % v for v in px)
                                                             for px in vals.reshape(-1, 4)) + '\n')
    im = image.read_image_out(str(p))
    assert im.image.shape == (1, 4, 2, 3)
    np.testing.assert_array_equal(im.image[0, 1], vals[:, :, 1])        # Stokes Q plane


def test_convolution_keeps_flux(tmp_path):
    from astropy.io import fits
    hdr = fits.Header()
    hdr['CDELT1'], hdr['CDELT2'] = -0.02 / 3600, 0.02 / 3600
    data = np.zeros((1, 101, 101))
    data[0, 50, 50] = 1.0                                             # 1 Jy point source
    fits.PrimaryHDU(data, header=hdr).writeto(tmp_path / 'p.fits')
    out = image.convolve_to_beam(str(tmp_path / 'p.fits'), str(tmp_path / 'c.fits'), (0.2, 0.1))
    conv, h2 = fits.getdata(out), fits.getheader(out)
    beam_pix = np.pi * 0.2 * 0.1 / (4 * np.log(2)) / 0.02 ** 2
    assert conv.sum() / beam_pix == pytest.approx(1.0, rel=1e-4)       # Jy/beam -> Jy
    assert conv.max() == pytest.approx(1.0, rel=2e-2)                 # peak of a point source = its flux
    assert h2['BUNIT'] == 'JY/BEAM' and h2['BMAJ'] == pytest.approx(0.2 / 3600)


def test_continuum_image_files(tmp_path, fake_radmc):
    d = _model(tmp_path)
    files = image.continuum_image(str(d), [1254.0, 870.0], outdir=str(tmp_path / 'img'), npix=16, sizeau=200,
                                  fwhm_arcsec=0.15, radmc3d_bin=fake_radmc)
    names = sorted(os.path.basename(f) for f in files)
    assert names == sorted(['cont_image_1254p00_diskmintmodelA.fits', 'cont_image_1254p00_diskmintmodelA_conv.fits',
                            'cont_image_870p00_diskmintmodelA.fits', 'cont_image_870p00_diskmintmodelA_conv.fits'])
    calls = (d / 'radmc3d_calls.log').read_text().splitlines()
    assert calls[0].startswith('image lambda 1254 incl 0 phi 0 posang 0 npix 16 sizeau 200')


# ---------------------------------------------------------------- line

def _chem_model(tmp_path, nr=6, nz=5, extra_end_cols=False):
    d = _model(tmp_path, 'diskmintmodelL')
    name = 'diskmintmodelL'
    r = np.geomspace(1, 100, nr) * 1.496e13
    zr = np.linspace(0.0, 0.5, nz) + 1e-3
    R, ZR = np.meshgrid(r, zr, indexing='ij')
    nH = 1e10 * (R / R[0, 0]) ** -2 * np.exp(-ZR ** 2 / 0.02)
    T = 30 + 100 * ZR
    cols = {'r[cm]': R, 'z/r': ZR, 'z[cm]': R * ZR, 'n_H[cm**-3]': nH, 'Tgas[K]': T, 'Tdust[K]': T * 0.9,
            'g2d_mass_ratio': np.full_like(R, 100.0)}
    with open(d / ('COinitgrid-%s-cyl.dat' % name), 'w') as f:
        f.write('ROW NUMBER=%d (cgs units)\nNr=%d\nNz=%d\n%s\n' % (nr * nz, nr, nz, ','.join(cols)))
        for i in range(nr * nz):
            f.write(','.join('%.6E' % c.ravel()[i] for c in cols.values()) + '\n')
    lgx = np.full(nr * nz, -7.0)
    end = [R.ravel(), (R * ZR).ravel(), np.full(nr * nz, -0.3), lgx]
    if extra_end_cols:                         # the 9-column ice-network layout: C18O, CO, H2O, ices
        end += [np.full(nr * nz, -4.0)] + [np.full(nr * nz, -9.0)] * 4
    np.savetxt(d / ('COendgrid-reducedRGH22-%s-cyl.chem' % name), np.column_stack(end), fmt='%.6e')
    (d / 'dustkappa_opac_combined.inp').write_text('kappa\n')
    (d / ('%s_parameters.csv' % name)).write_text('# name(str),value(str/float),units(str),valuetype(str),description(str)\n'
                                                  'mstar,0.5,solar masses,float64,Stellar mass\n')
    mol = tmp_path / 'lamda'
    mol.mkdir()
    for m in ('co', 'c18o', '13co'):
        (mol / ('molecule_%s.inp' % m)).write_text('lamda %s\n' % m)
    return d, name, mol, nH


def _read_field(path, ncell):
    lines = open(path).read().split()
    return np.array(lines[-ncell:], dtype=float)


def test_line_number_density_uses_the_right_column(tmp_path):
    from diskmint.io.chem import read_chemistry
    d, name, mol, nH = _chem_model(tmp_path, extra_end_cols=True)
    chem = read_chemistry(str(d))
    np.testing.assert_allclose(line.molecule_number_density(chem, 'c18o'), nH * 1e-7, rtol=1e-5)
    np.testing.assert_allclose(line.molecule_number_density(chem, 'co'), nH * 1e-4, rtol=1e-5)   # lgX(CO), not C18O
    with pytest.raises(KeyError, match='abundance_from'):
        line.molecule_number_density(chem, '13co')
    np.testing.assert_allclose(line.molecule_number_density(chem, '13co', 'CO', 1 / 69.0), nH * 1e-4 / 69, rtol=1e-5)


def test_line_co_without_co_column_is_an_error(tmp_path):
    """The RnD runner gave C18O abundances for --molecule co; here it is an error unless scaled explicitly."""
    from diskmint.io.chem import read_chemistry
    d, name, mol, nH = _chem_model(tmp_path)
    chem = read_chemistry(str(d))
    with pytest.raises(KeyError, match=r'lgX\(CO\)'):
        line.molecule_number_density(chem, 'co')


def test_write_line_inputs(tmp_path):
    from diskmint.io.chem import read_chemistry
    d, name, mol, nH = _chem_model(tmp_path)
    chem = read_chemistry(str(d))
    wd = tmp_path / 'wd'
    line.write_line_inputs(chem, str(wd), 'c18o', 0.5 * 1.98892e33, molecule_file=str(mol / 'molecule_c18o.inp'),
                           model_dir=str(d), alpha=1e-2)
    n = 6 * 5
    nmol = _read_field(wd / 'numberdens_c18o.inp', n)
    np.testing.assert_allclose(nmol, (nH * 1e-7)[:, ::-1].ravel(order='F'), rtol=1e-5)
    vt = _read_field(wd / 'microturbulence.inp', n)
    T = 30 + 100 * (np.linspace(0, 0.5, 5) + 1e-3)
    cs = np.sqrt(1.3807e-16 * T / (2.3 * 1.6726e-24))
    np.testing.assert_allclose(vt.reshape(5, 6)[:, 0], (0.1 * cs)[::-1], rtol=1e-5)       # cm/s
    assert 'opac_combined    Extension' in (wd / 'dustopac.inp').read_text()
    assert (wd / 'lines.inp').read_text().splitlines()[2].startswith('c18o  leiden')
    v = np.loadtxt(wd / 'gas_velocity.inp', skiprows=2)
    r0 = np.geomspace(1, 100, 6)[0] * 1.496e13
    assert v[0, 2] == pytest.approx(np.sqrt(6.67408e-8 * 0.5 * 1.98892e33 / r0), rel=1e-5)


def test_line_image_end_to_end(tmp_path, fake_radmc):
    from astropy.io import fits
    d, name, mol, nH = _chem_model(tmp_path)
    out = line.line_image(str(d), 'c18o', molecule_dir=str(mol), outdir=str(tmp_path / 'cubes'), iline=3,
                          npix=8, linenlam=5, radmc3d_bin=fake_radmc, keep_unconvolved=True)
    assert os.path.basename(out) == 'RADMC3D_c18o_J3-2_%s_fwhm0p15x0p15_conv.fits' % name
    hdr = fits.getheader(out)
    assert hdr['RESTFRQ'] == pytest.approx(329.330e9) and hdr['MSTAR'] == 0.5 and hdr['BUNIT'] == 'JY/BEAM'
    assert fits.getdata(out).shape == (5, 8, 8) and hdr['CDELT3'] != 1.0
    assert os.path.isfile(os.path.join(tmp_path / 'cubes', 'RADMC3D_c18o_J3-2_%s.fits' % name))
    call = open(d / 'output_lineRT_c18o_J3-2' / 'radmc3d_calls.log').read().split()
    assert call[:5] == ['image', 'imolspec', '1', 'iline', '3']
    assert not (d / 'output_lineRT_c18o_J3-2' / 'image.out').exists()


# ---------------------------------------------------------------- CLI

def test_cli_sed_with_listfile_and_task_id(tmp_path, fake_radmc):
    a, b = _model(tmp_path, 'diskmintmodelA'), _model(tmp_path, 'diskmintmodelB')
    lst = tmp_path / 'list.txt'
    lst.write_text('%s\n%s\n' % (a, b))
    rc = cli.main(['sed', '--listfile', str(lst), '--task-id', '1', '--outdir', str(tmp_path / 'seds'),
                   '--use-scratch', '--scratch-root', str(tmp_path / 'scr'), '--radmc3d-bin', fake_radmc])
    assert rc == 0
    assert os.listdir(tmp_path / 'seds') == ['spectrum_diskmintmodelB.out']
    assert not (b / 'spectrum.out').exists()                          # ran in scratch


def test_cli_line_reports_failure(tmp_path, fake_radmc):
    d, name, mol, nH = _chem_model(tmp_path)
    rc = cli.main(['line', str(d), '--molecule', 'co', '--molecule-dir', str(mol), '--outdir', str(tmp_path / 'o'),
                   '--radmc3d-bin', fake_radmc])
    assert rc == 1                                                    # no lgX(CO) in the chemistry result
    rc = cli.main(['line', str(d), '--molecule', 'c18o', '--molecule-dir', str(mol), '--outdir', str(tmp_path / 'o'),
                   '--radmc3d-bin', fake_radmc, '--npix', '8', '--linenlam', '3', '--iline', '2', '3'])
    assert rc == 0 and len(os.listdir(tmp_path / 'o')) == 2
