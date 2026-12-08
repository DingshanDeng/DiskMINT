"""Plan steps 4.3/4.4: diskmint.cli (run / grid-gen / rerun-chem) and diskmint.chemistry.rerun.

Fast tests only (no RADMC-3D): CSV reading, grid generation, validation and the rerun guards. The end-to-end
check of ``diskmint run`` against the stable runner is done with tests/baseline/run_old_scripts.py.
"""

import csv
import os

import numpy as np
import pytest

from diskmint import cli
from diskmint.chemistry import rerun
from diskmint.parameters import Parameters

RUN_ROWS = """
#
# run settings
#
run_input_dir     , input   , None , str  , inputs
run_data_dir      , data    , None , str  , scratch
run_output_dir    , output  , None , str  , outputs
run_vhse          , False   , None , bool , no VHSE
run_n_vhse_loop   , 3       , None , int  , loops
run_cleanup_mode  , preserve, None , str  , keep data
run_chem_code_dir ,         , None , str  , blank = shipped network
run_opacity_lmin  , 1e-5    , cm   , float64 , min wavelength
"""


@pytest.fixture
def model_csv(tmp_path):
    para = Parameters()
    para.chemical_save_name = 'cli_test'
    para.write_parameters_to_csv('model', directory=str(tmp_path), extension='.csv')
    path = tmp_path / 'model.csv'
    with path.open('a') as fh:
        fh.write(RUN_ROWS)
    return path


def test_read_model_csv_splits_run_settings(model_csv):
    settings, para = cli.read_model_csv(model_csv)
    assert settings['run_vhse'] is False and settings['run_n_vhse_loop'] == 3
    assert settings['run_cleanup_mode'] == 'preserve' and settings['run_chem_code_dir'] == ''
    assert settings['run_opacity_lmin'] == 1e-5
    assert settings['run_sed'] is cli.RUN_DEFAULTS['run_sed']           # default for a missing row
    assert para.chemical_save_name == 'cli_test'
    assert 'run_vhse' not in para.parameters


def test_single_dust_population(model_csv):
    _, para = cli.read_model_csv(model_csv)
    cli.apply_single_dust_population(para)
    assert float(para.nr_dust_2) == 0 and float(para.dust_spec_nr) == float(para.nr_dust_1)
    assert para.dustopacname_2 == para.dustopacname_1


def test_validate_only_reports_missing_inputs(model_csv):
    (model_csv.parent / 'input').mkdir()
    with pytest.raises(FileNotFoundError, match='Missing input'):
        cli.main(['run', str(model_csv), '--validate-only'])


def test_grid_gen(model_csv, tmp_path):
    out = tmp_path / 'grid'
    assert cli.main(['grid-gen', '--template', str(model_csv), '--output-dir', str(out), '--mstar', '0.5',
                     '--ratio-mdisk', '1e-3', '--gtd', '10,100', '--rtap', '30,100', '--no-run-chemistry']) == 0
    rows = list(csv.DictReader((out / 'model_manifest.csv').open()))
    assert len(rows) == 4 and len({r['chemical_save_name'] for r in rows}) == 4
    for row in rows:
        settings, para = cli.read_model_csv(out / row['parameter_csv'])
        assert np.isclose(float(para.get_parameter_value('mdiskd')), 0.5 * 1e-3 / float(row['ratio_g2d']))
        assert float(para.get_parameter_value('G0Hab_set')) == cli.G0HAB_BY_MSTAR[0.5]
        assert settings['run_chemistry'] is False and settings['run_input_dir'] == '../../input'
    assert (out / 'input').is_dir()


def test_grid_model_name():
    name = cli.grid_model_name('20260101', 3, 'mark', 0.5, 5e-6, 100, 30.0, 1e-3)
    assert name == 'diskmintmodel20260101_t3_mark_mstar0p5ms_mgas5p00e-04ms_mdust5p00e-06ms_gtd100_rc30p0_alphav1p0e-03'


def test_rerun_needs_the_init_grid(tmp_path):
    para = Parameters()
    para.chemical_save_name = 'm'
    with pytest.raises(FileNotFoundError, match='COinitgrid-m-cyl.dat'):
        rerun.rerun_chemistry(str(tmp_path), parameters=para)


def test_rerun_refuses_to_overwrite(tmp_path):
    para = Parameters()
    para.chemical_save_name = 'm'
    (tmp_path / 'COinitgrid-m-cyl.dat').write_text('x')
    (tmp_path / 'COendgrid-reducedRGH22-m-cyl.chem').write_text('x')
    with pytest.raises(FileExistsError, match='overwrite'):
        rerun.rerun_chemistry(str(tmp_path), parameters=para)


def test_read_model_parameters(tmp_path):
    para = Parameters()
    para.chemical_save_name = 'm'
    para.write_parameters_to_csv('m_parameters', directory=str(tmp_path), extension='.csv')
    assert rerun.read_model_parameters(str(tmp_path)).chemical_save_name == 'm'
    assert rerun.read_model_parameters(str(tmp_path), 'm').chemical_save_name == 'm'
    with pytest.raises(FileNotFoundError):
        rerun.read_model_parameters(str(tmp_path), 'other')


def test_cwd_restored(tmp_path):
    cwd = os.getcwd()
    with pytest.raises(FileNotFoundError):
        rerun.rerun_chemistry(str(tmp_path), parameters=Parameters())
    assert os.getcwd() == cwd


def test_saved_g0_is_exact(tmp_path):
    struc = tmp_path / 'chemistry' / 'data' / 'struc'
    struc.mkdir(parents=True)
    g0 = np.float64(34382047505.79914)
    (struc / 'diskparameters').write_text('%s \n%s \n1e-12 \n' % (np.float64(1.4e11), g0))
    assert rerun.saved_g0(str(tmp_path)) == g0
    assert rerun.saved_g0(str(tmp_path / 'nothing')) is None


def test_inputs_only_saves_the_chemistry_grid(tmp_path, monkeypatch):
    """inputs-only mode must also keep COinitgrid in the saved model (needed by rerun-chem / io.read_chemistry)."""
    import types
    from diskmint import chemistry
    data, out = tmp_path / 'data', tmp_path / 'out'
    data.mkdir()
    out.mkdir()

    def fake_write(mint):
        (data / 'chemistry' / 'data' / 'struc').mkdir(parents=True)
        (data / 'COinitgrid-m-cyl.dat').write_text('grid')
        return str(data / 'chemistry')
    monkeypatch.setattr(chemistry, 'write_chemistry_inputs', fake_write)
    mint = types.SimpleNamespace(parameters=types.SimpleNamespace(chemical_save_name='m'))
    cli.save_chemistry_inputs(mint, data, out)
    assert (out / 'COinitgrid-m-cyl.dat').read_text() == 'grid'
    assert (out / 'chemistry' / 'data' / 'struc').is_dir()
