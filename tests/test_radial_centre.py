"""v1.8.0b1: radial cell centre ``radial_centre`` ('geometric' default, 'arithmetic' = v1.7)."""

import os

import numpy as np
import pytest

import pinning_cases
from diskmint import Parameters
from diskmint.grid.spherical import radial_centres

RI = np.logspace(0, 3, 31)


def test_radial_centres():
    np.testing.assert_array_equal(radial_centres(RI), np.sqrt(RI[1:] * RI[:-1]))
    np.testing.assert_array_equal(radial_centres(RI, 'arithmetic'), 0.5 * (RI[1:] + RI[:-1]))
    q = RI[1] / RI[0]
    np.testing.assert_allclose(radial_centres(RI, 'arithmetic') / radial_centres(RI), (1 + q) / (2 * np.sqrt(q)))
    with pytest.raises(ValueError):
        radial_centres(RI, 'middle')


def test_parameter_default_env_and_csv(tmp_path, monkeypatch):
    assert Parameters().radial_centre == 'geometric'
    monkeypatch.setenv('DISKMINT_RADIAL_CENTRE', 'arithmetic')
    assert Parameters().radial_centre == 'arithmetic'
    monkeypatch.delenv('DISKMINT_RADIAL_CENTRE')
    para = Parameters()
    para.radial_centre = 'Arithmetic'
    assert para.radial_centre == 'arithmetic'
    with pytest.raises(ValueError):
        para.radial_centre = 'middle'
    para.write_parameters_to_csv('p', directory=str(tmp_path), extension='.csv')
    back = Parameters()
    back.read_parameters_from_csv('p', directory=str(tmp_path), extension='.csv')
    assert back.radial_centre == 'arithmetic'
    # a v1.7 CSV has no radial_centre row -> the default
    text = (tmp_path / 'p.csv').read_text().splitlines()
    (tmp_path / 'old.csv').write_text('\n'.join(l for l in text if not l.startswith('radial_centre')) + '\n')
    old = Parameters()
    old.read_parameters_from_csv('old', directory=str(tmp_path), extension='.csv')
    assert old.radial_centre == 'geometric'


@pytest.mark.parametrize('kind', ['geometric', 'arithmetic'])
def test_mint_uses_radial_centre_and_keeps_the_mass(tmp_path, monkeypatch, kind):
    import diskmint.model as model
    para = pinning_cases.load_parameters()
    para.radial_centre = kind
    import shutil
    shutil.copy(os.path.join(pinning_cases.EXAMPLE_DIR, 'input', para.fmodel_filename), tmp_path)
    monkeypatch.chdir(tmp_path)
    mint = model.Mint(para, file_dir=str(tmp_path))
    assert mint.radial_centre == kind
    np.testing.assert_array_equal(mint.rc, radial_centres(mint.ri, kind))
    np.testing.assert_allclose(mint.mdiskd_setup, para.mdiskd, rtol=1e-12)   # renormalised to mdiskd


def test_cell_volume_parameter(monkeypatch):
    assert Parameters().cell_volume == 'exact'
    monkeypatch.setenv('DISKMINT_CELL_VOLUME', 'legacy_approximate')
    assert Parameters().cell_volume == 'legacy_approximate'
    with pytest.raises(ValueError):
        Parameters().cell_volume = 'approx'


@pytest.mark.parametrize('centre', ['geometric', 'arithmetic'])
def test_exact_volumes_hold_mdiskd(tmp_path, centre):
    """exact volumes: the model holds mdiskd; legacy volumes: more (by the (dr)^2 error), as in v1.7."""
    import shutil
    import diskmint.model as model
    from diskmint.grid.spherical import cell_volumes
    masses = {}
    for kind in ('exact', 'legacy_approximate'):
        para = pinning_cases.load_parameters()
        para.radial_centre, para.cell_volume = centre, kind
        shutil.copy(os.path.join(pinning_cases.EXAMPLE_DIR, 'input', para.fmodel_filename), tmp_path)
        mint = model.Mint(para, file_dir=str(tmp_path))
        assert mint.cell_volume == kind
        rhod = mint.rhod.copy()
        cell_volumes(mint, 'exact')
        masses[kind] = 2 * (rhod * mint.vol).sum() / para.mdiskd     # the upper half grid holds mdiskd / 2
        # exact volumes sum to the volume of the grid's half sphere shell
        ri, ti = mint.ri, mint.thetai
        np.testing.assert_allclose(mint.vol.sum(), 2 * np.pi / 3 * (ri[-1] ** 3 - ri[0] ** 3) * (np.cos(ti[0]) - np.cos(ti[-1])),
                                   rtol=1e-12)
    np.testing.assert_allclose(masses['exact'], 1.0, rtol=1e-12)
    assert masses['legacy_approximate'] > 1.001
