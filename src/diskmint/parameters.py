#!/usr/bin/env python
# -*- coding: utf-8 -*-
# author: Dingshan Deng @ University of Arizona
# contact: dingshandeng@arizona.edu
# created: 05/18/2023
# Part of DiskMINT; the package version is set in pyproject.toml
# (available as diskmint.__version__).
"""Model parameters: the :class:`Parameters` class and its CSV reader/writer.

(v1.8: ``Parameters`` moved here from ``model.py``, which still re-exports it, and the CSV helpers of the
unreleased ``params.py`` merged in.)

File format (unchanged since v1.x): one parameter per line,
``name, value, units, valuetype, description``; lines starting with ``#`` and blank lines are skipped.
Spaces around the commas are allowed. The parameters in :data:`STAND_ALONE_PARAMETERS` (arrays) are
stored in their own ``<csvname>_<name>.dat`` file next to the CSV; the CSV row then holds that file name.

Compared with the v1.7 reader (``line.split(',')``):

- B9: fields are split with the :mod:`csv` module. A description containing commas is kept whole, both
  when the writer quoted it and in older files that were written without quotes (the extra fields are
  joined back).
- B10: ``units`` / ``description`` written as the text ``None`` (or left blank) are read back as ``None``.
- B11: an empty stand-alone ``.dat`` (written for an unset ``sigmad_ref``) is read as an empty array
  without numpy's "input contained no data" warning. The writer still writes the empty file so that
  older DiskMINT versions can read the CSV.
- ``bool`` valuetype is parsed (``True/False``, ``1/0``, ``yes/no``); previously such values stayed strings.
"""

import csv
import logging
import os
import warnings

import numpy as np

from .constants import au, ms, rs

logger = logging.getLogger(__name__)


#: Parameters whose value is an array saved in a separate ``.dat`` file.
STAND_ALONE_PARAMETERS = ('ratio_g2d', 'sigmad_ref')

#: Parameters stored in user units whose plain property returns CGS.
#: name -> (suffix of the user-unit alias, factor so that cgs = value * factor).
#: Each gets ``<name>_cgs`` and ``<name>_<suffix>`` properties (see ``model.Parameters``).
UNIT_PARAMETERS = {
    'rin': ('au', au),
    'rout': ('au', au),
    'r_step_max': ('au', au),
    'mstar': ('msun', ms),
    'rstar': ('rsun', 0.999999 * rs),  # the 0.999999 factor is historical and kept for identical results
    'mdotacc': ('msun_per_yr', ms / 31557600),
    'mdiskd': ('msun', ms),
    'mdiskd_2': ('msun', ms),
    'rdisk_in': ('au', au),
    'Rtap': ('au', au),
    'rdisk_out_2': ('au', au),
    'hp100': ('au', au),
    'hp100_2': ('au', au),
    'radius_drift': ('au', au),
    'r_wall_surf': ('au', au),
    'R_temp_trans': ('au', au),
}

_TRUE = {'1', 'true', 't', 'yes', 'y', 'on'}
_FALSE = {'0', 'false', 'f', 'no', 'n', 'off'}


def _none_if_blank(text):
    text = text.strip()
    return None if text in ('', 'None') else text


def parse_value(text, valuetype):
    """Convert the CSV value text according to ``valuetype``.

    ``str`` and ``list`` stay text; ``int`` -> int; ``bool`` -> bool; anything else -> ``np.float64``,
    falling back to the text (with a warning) if it is not a number, as in v1.7.
    """
    text = text.strip()
    kind = (valuetype or '').strip()
    if kind in ('str', 'list'):
        return text
    if kind == 'int':
        return int(text)
    if kind == 'bool':
        low = text.lower()
        if low in _TRUE:
            return True
        if low in _FALSE:
            return False
        raise ValueError(f"cannot read {text!r} as a bool (use True or False)")
    try:
        return np.float64(text)
    except ValueError:
        logger.warning('the input value %r is not str and cannot be converted to float64; '
                       'if it is a str or list, set that in the valuetype column', text)
        return text


def _read_stand_alone(path):
    """Array from a stand-alone ``.dat``; an empty file gives an empty array (B11)."""
    if os.path.getsize(path) == 0:
        return np.array([])
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='loadtxt: input contained no data')
        return np.loadtxt(path)


def stand_alone_file_name(filename, name):
    """``<filename with dots replaced by _>_<name>.dat`` (the v1.x naming)."""
    return filename.replace('.', '_') + '_' + name + '.dat'


def read_parameter_rows(filename, directory='./', extension=''):
    """Read a parameter CSV.

    Args:
        filename (str): file name without ``extension``; also used to name stand-alone ``.dat`` files.
        directory (str): folder of the CSV (and of the stand-alone files).
        extension (str): appended to ``filename``, e.g. ``'.csv'``.

    Returns:
        list of (name, value, units, valuetype, description), in file order.
    """
    path = os.path.join(directory, filename + extension)
    rows = []
    with open(path, 'r', newline='') as fh:
        for lineno, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith('#'):
                continue
            fields = next(csv.reader([line], skipinitialspace=True))
            if len(fields) < 4:
                raise ValueError(f"{path}:{lineno}: expected 'name, value, units, valuetype, description', got {line!r}")
            name = fields[0].strip()
            value_text = fields[1].strip()
            units = _none_if_blank(fields[2])
            valuetype = fields[3].strip()
            # B9: a description written without quotes (v1.7 writer) is split at its commas; take it from
            # the raw line instead, so the text is kept exactly (spaces after its commas included)
            if len(fields) > 5:
                description = _none_if_blank(line.split(',', 4)[4])
            else:
                description = _none_if_blank(fields[4]) if len(fields) == 5 else None
            if name in STAND_ALONE_PARAMETERS:
                # the v1.x reader always derives the file name; use it, else the name stored in the row
                dat = os.path.join(directory, stand_alone_file_name(filename, name))
                if not os.path.isfile(dat) and value_text.endswith('.dat'):
                    dat = os.path.join(directory, value_text)
                if not os.path.isfile(dat):
                    raise FileNotFoundError(f"{path}:{lineno}: stand-alone file for {name!r} not found: {dat}")
                value = _read_stand_alone(dat)
            else:
                value = parse_value(value_text, valuetype)
            rows.append((name, value, units, valuetype, description))
    return rows


def _text(value):
    return 'None' if value is None else str(value)


def write_parameter_rows(parameters, filename, directory='./', extension='', title=''):
    """Write a parameter CSV (and the stand-alone ``.dat`` files).

    Args:
        parameters (dict): name -> {'value', 'units', 'valuetype', 'description'}.
        filename, directory, extension: as in :func:`read_parameter_rows`.
        title (str): written into the header comment (the model name).

    Fields are quoted only when needed (a comma, quote or line break inside), so files without such
    characters are byte-identical to v1.7 output; ``None`` is written as ``None``.
    """
    path = os.path.join(directory, filename + extension)
    with open(path, 'w', newline='') as fh:
        fh.write('# the model parameters of\n# %s \n' % (title))
        fh.write('# name(str),value(str/float),units(str),valuetype(str),description(str)\n')
        writer = csv.writer(fh, lineterminator='\n')
        for name, info in parameters.items():
            if name in STAND_ALONE_PARAMETERS:
                dat_name = stand_alone_file_name(filename, name)
                np.savetxt(os.path.join(directory, dat_name), info['value'])
                value_text = dat_name
            else:
                value_text = _text(info['value'])
            writer.writerow([name, value_text, _text(info['units']), _text(info['valuetype']),
                             _text(info['description'])])
    return 1


class Parameters:
    """
    diskmint.parameters is the object for DiskMINT model
    to keep all the parameters that are needed.
    
    Here we have two modes to set up the parameters
    
    1. directly set up the parameters in Python code as changing the attributes
    2. read in a csv file to set up the parameters.
    """

    def __init__(self):
        """Initialize an instance."""
        self.parameters = {}
        self.set_default_parameters()

    def set_parameter(self, name, value, units=None, description=None, valuetype='float64'):
        """
        Set the value of a parameter.

        Args:
            name (str): The name of the parameter.
            value (float): The value of the parameter.
            units (str): The units of the parameter.
            valuetype (str): The value type of the parameter, unless specified as 
                It can be set as 'str', 'list', 'int', 'float'
                default (and any other specified name) to be 'float64'. 
                Currently 'int' is also stroed as 'float64'.
            description (str): The description of the parameter.
        """
        if isinstance(units, str) and units.strip() in ('', 'None'):
            units = None  # B10: one spelling for "no units"
        self.parameters[name] = {
            'value': value,
            'units': units,
            'valuetype': valuetype,
            'description': description
        }

    def edit_parameter(self, name, new_value=None, new_units=None, new_description=None, new_valuetype=None):
        """
        Edit the value, units, or description of a parameter.

        Args:
            name (str): The name of the parameter to edit.
            new_value (float, optional): The new value for the parameter.
            new_units (str, optional): The new units for the parameter.
            new_description (str, optional): The new description for the parameter.
        """
        if name in self.parameters:
            if new_value is not None:
                self.parameters[name]['value'] = new_value
            if new_units is not None:
                self.parameters[name]['units'] = None if str(new_units).strip() in ('', 'None') else new_units
            if new_description is not None:
                self.parameters[name]['description'] = new_description
            if new_valuetype is not None:
                self.parameters[name]['valuetype'] = new_valuetype
        else:
            if new_value is not None and new_valuetype is None:
                self.set_parameter(name, new_value, new_units, new_description)
            elif new_value is not None and new_valuetype is not None:
                self.set_parameter(name, new_value, new_units, new_description, new_valuetype)
            else:
                logger.warning('Warnning! But keep going.')
                logger.info('new parameters are set but without any values!')
                logger.info('the new parameters is %s'%(name))
            
    def get_parameter_info(self, name):
        """
        Get the information of a parameter.

        Args:
            name (str): The name of the parameter.

        Returns:
            dict: A dictionary containing the value, units, and description of the parameter.
        """
        if name in self.parameters:
            return self.parameters[name]

    def get_parameter_value(self, name):
        """
        Get the value of a parameter.

        Args:
            name (str): The name of the parameter.

        Returns:
            float: the value of the parameter
        """
        if name in self.parameters:
            return self.parameters[name]['value']
         

    def read_parameters_from_csv(self, filename, directory='./', extension='', verbose=False):
        """
        Read parameter information from a CSV file (see the module docstring for the format).

        Args:
            filename (str): The name of the CSV file, without ``extension``. Stand-alone array files are
                named after it (``<filename>_sigmad_ref.dat``), so pass the stem plus ``extension='.csv'``
                for files written by :meth:`write_parameters_to_csv`.
            directory (str): The directory holding the CSV file.
            extension (str): The file extension, recommend using '.csv'.
            verbose (bool): Log every parameter read.

        Returns:
            int: 1
        """
        for name, value, units, valuetype, description in read_parameter_rows(filename, directory, extension):
            if verbose:
                logger.info('%s = %r [%s] (%s)', name, value, units, valuetype)
            self.set_parameter(name, value, units, description, valuetype=valuetype)
        return 1

    def write_parameters_to_csv(self, filename, directory='./', extension=''):
        """
        Write parameter information to a CSV file (see the module docstring for the format).

        Args:
            filename (str): The name of the CSV file, without ``extension``.
            directory (str): The directory where to save this CSV file.
            extension (str): The file extension, recommend using '.csv'.

        Returns:
            int: 1
        """
        return write_parameter_rows(self.parameters, filename, directory, extension,
                                           title=self.chemical_save_name)

    @property
    def nphot(self):
        return int(self.get_parameter_value("nphot"))

    @nphot.setter
    def nphot(self, value):
        self.edit_parameter("nphot", new_value=value, new_units=None, new_description='Number of Photon Packages')

    @property
    def nthreads(self):
        return int(self.get_parameter_value("nthreads"))

    @nthreads.setter
    def nthreads(self, value):
        self.edit_parameter("nthreads", new_value=value, new_units=None, new_description='Number of Threads using in RADMC3D')

    @property
    def scattering_mode(self):
        return int(self.get_parameter_value("scattering_mode"))

    @scattering_mode.setter
    def scattering_mode(self, value):
        self.edit_parameter("scattering_mode", new_value=value, new_units=None, new_description='Scatter Mode in RADMC3D')

    @property
    def nr(self):
        return int(self.get_parameter_value("nr"))

    @nr.setter
    def nr(self, value):
        self.edit_parameter("nr", new_value=value, new_units=None, new_description='Number of Grid in r-direction')

    @property
    def ntheta(self):
        return int(self.get_parameter_value("ntheta"))

    @ntheta.setter
    def ntheta(self, value):
        self.edit_parameter("ntheta", new_value=value, new_units=None, new_description='Number of Grid in theta-direction')

    @property
    def nphi(self):
        return int(self.get_parameter_value("nphi"))

    @nphi.setter
    def nphi(self, value):
        self.edit_parameter("nphi", new_value=value, new_units=None, new_description='Number of Grid in phi-direction')

    @property
    def rin(self):
        return self.get_parameter_value("rin") * au

    @rin.setter
    def rin(self, value):
        self.edit_parameter("rin", new_value=value, new_units='au', new_description='Inner edge of the r grid -- needs to push to dust sublimation radius to solve VHSE correctly')

    @property
    def rout(self):
        return self.get_parameter_value("rout") * au

    @rout.setter
    def rout(self, value):
        self.edit_parameter("rout", new_value=value, new_units='au', new_description='Outer edge of the r grid -- needs to be large enough to include all the dust and CO gas')

    @property
    def thetaup(self):
        return self.get_parameter_value("thetaup")

    @thetaup.setter
    def thetaup(self, value):
        self.edit_parameter("thetaup", new_value=value, new_units=None, new_description='Upper edge of theta grid -- needs to be large enough to include all possible emission')

    @property
    def r_step_max(self):
        return self.get_parameter_value("r_step_max") * au

    @r_step_max.setter
    def r_step_max(self, value):
        self.edit_parameter("r_step_max", new_value=value, new_units='au', new_description='Maximum allowable step in the grid')
    
    @property
    def radial_centre(self):
        return self.get_parameter_value("radial_centre")

    @radial_centre.setter
    def radial_centre(self, value):
        value = str(value).strip().lower()
        if value not in ('geometric', 'arithmetic'):
            raise ValueError("radial_centre must be 'geometric' or 'arithmetic', not %r" % value)
        self.edit_parameter("radial_centre", new_value=value, new_units=None,
                            new_description='Radial cell centre: geometric sqrt(r_i r_i+1) (v1.8 default; as radmc3dPy) '
                                            'or arithmetic (r_i + r_i+1)/2 (v1.7 and earlier)',
                            new_valuetype='str')

    @property
    def cell_volume(self):
        return self.get_parameter_value("cell_volume")

    @cell_volume.setter
    def cell_volume(self, value):
        value = str(value).strip().lower()
        if value not in ('exact', 'legacy_approximate'):
            raise ValueError("cell_volume must be 'exact' or 'legacy_approximate', not %r" % value)
        self.edit_parameter("cell_volume", new_value=value, new_units=None,
                            new_description='Cell volumes used to normalise the disk mass: exact (v1.8 default; as '
                                            'RADMC-3D) or legacy_approximate (dr r_c^2 sin(theta) dtheta 2pi; v1.7)',
                            new_valuetype='str')

    @property
    def fmodel_filename(self):
        return self.get_parameter_value("fmodel_filename")

    @fmodel_filename.setter
    def fmodel_filename(self, value):
        self.edit_parameter("fmodel_filename", new_value=value, new_units=None, new_description='File name for the stellar spectrum in RADMC3D format', new_valuetype='str')

    @property
    def tstar(self):
        return self.get_parameter_value("tstar")

    @tstar.setter
    def tstar(self, value):
        self.edit_parameter("tstar", new_value=value, new_units='K', new_description='Stellar temperature -- not used now since the stellar spectrum is required')

    @property
    def mstar(self):
        return self.get_parameter_value("mstar") * ms

    @mstar.setter
    def mstar(self, value):
        self.edit_parameter("mstar", new_value=value, new_units='solar masses', new_description='Stellar mass')

    @property
    def rstar(self):
        return self.get_parameter_value("rstar") * 0.999999*rs

    @rstar.setter
    def rstar(self, value):
        self.edit_parameter("rstar", new_value=value, new_units='solar radius', new_description='Stellar radius')

    @property
    def incl(self):
        return self.get_parameter_value("incl")

    @incl.setter
    def incl(self, value):
        self.edit_parameter("incl", new_value=value, new_units='degree', new_description='Inclination angle of the disk -- refer to RADMC3D defination')
    
    @property
    def phi(self):
        return self.get_parameter_value("phi")

    @phi.setter
    def phi(self, value):
        self.edit_parameter("phi", new_value=value, new_units=None, new_description='Observation position angle of the disk -- refer to RADMC3D defination')
   
    @property
    def mdotacc(self):
        return self.get_parameter_value("mdotacc") * ms/(31557600)

    @mdotacc.setter
    def mdotacc(self, value):
        self.edit_parameter("mdotacc", new_value=value, new_units='solar masses per year', new_description='Disk mass accretion rate')

    @property
    def mdiskd(self):
        return self.get_parameter_value("mdiskd") * ms

    @mdiskd.setter
    def mdiskd(self, value):
        self.edit_parameter("mdiskd", new_value=value, new_units='solar masses', new_description='Disk dust mass')
        
    @property
    def mdiskd_2(self):
        return self.get_parameter_value("mdiskd_2") * ms

    @mdiskd_2.setter
    def mdiskd_2(self, value):
        self.edit_parameter("mdiskd_2", new_value=value, new_units='solar masses', new_description='Secondary Disk dust mass')

    @property
    def ratio_g2d_global(self):
        return self.get_parameter_value("ratio_g2d_global")

    @ratio_g2d_global.setter
    def ratio_g2d_global(self, value):
        self.edit_parameter("ratio_g2d_global", new_value=value, new_units=None, new_description='Disk global gas-to-dust mass ratio -- this is the overall ratio represented as only one number')

    @property
    def ratio_g2d(self):
        return self.get_parameter_value("ratio_g2d")

    @ratio_g2d.setter
    def ratio_g2d(self, value):
        self.edit_parameter("ratio_g2d", new_value=value, new_units=None, new_description='Disk gas-to-dust mass ratio -- can be a number or a 2D or 3D array representing the spatial varying ratio')

    @property
    def sigmad_ref(self):
        return self.get_parameter_value("sigmad_ref")

    @sigmad_ref.setter
    def sigmad_ref(self, value):
        self.edit_parameter("sigmad_ref", new_value=value, new_units='g cm**(-2)', new_description='Disk reference sigmad -- an 2D array; radius_incm = sigmad_ref[:, 0] and sigmad_ref_ingcm-2 = sigmad_ref[:, 1]. If not set up; it uses pls and pltap to setup a disk surface density distribution with a tappering off radius')
    
    @property
    def pl_sufdens(self):
        return self.get_parameter_value("pl_sufdens")

    @pl_sufdens.setter
    def pl_sufdens(self, value):
        self.edit_parameter("pl_sufdens", new_value=value, new_units=None, new_description='Power law index for disk surface density distribution')
        
    @property
    def pl_sufdens_2(self):
        return self.get_parameter_value("pl_sufdens_2")

    @pl_sufdens_2.setter
    def pl_sufdens_2(self, value):
        self.edit_parameter("pl_sufdens_2", new_value=value, new_units=None, new_description='Power law index for Secondary disk surface density distribution')

    @property
    def pl_tapoff(self):
        return self.get_parameter_value("pl_tapoff")

    @pl_tapoff.setter
    def pl_tapoff(self, value):
        self.edit_parameter("pl_tapoff", new_value=value, new_units=None, new_description='Power law index for disk tappring off outer edge')

    @property
    def rdisk_in(self):
        return self.get_parameter_value("rdisk_in") * au

    @rdisk_in.setter
    def rdisk_in(self, value):
        self.edit_parameter("rdisk_in", new_value=value, new_units=None, new_description='the sharp-cut radius of the disk inner radius')

    @property
    def Rtap(self):
        return self.get_parameter_value("Rtap") * au

    @Rtap.setter
    def Rtap(self, value):
        self.edit_parameter("Rtap", new_value=value, new_units=None, new_description='Disk tappering off radius')
        
    @property
    def rdisk_out_2(self):
        return self.get_parameter_value("rdisk_out_2") * au

    @rdisk_out_2.setter
    def rdisk_out_2(self, value):
        self.edit_parameter("rdisk_out_2", new_value=value, new_units=None, new_description='Secondary Disk outer radius')

    @property
    def scaleheight_index(self):
        return self.get_parameter_value("scaleheight_index")

    @scaleheight_index.setter
    def scaleheight_index(self, value):
        self.edit_parameter("scaleheight_index", new_value=value, new_units=None, new_description='Different index tells the model to use different method to set up the scale height')
        
    @property
    def scaleheight_index_2(self):
        return self.get_parameter_value("scaleheight_index_2")

    @scaleheight_index_2.setter
    def scaleheight_index_2(self, value):
        self.edit_parameter("scaleheight_index_2", new_value=value, new_units=None, new_description='For Secondary disk: Different index tells the model to use different method to set up the scale height')

    @property
    def hp100(self):
        return self.get_parameter_value("hp100") * au

    @hp100.setter
    def hp100(self, value):
        self.edit_parameter("hp100", new_value=value, new_units='au', new_description='Pressure scale height at 100 au')
        
    @property
    def hp100_2(self):
        return self.get_parameter_value("hp100_2") * au

    @hp100_2.setter
    def hp100_2(self, value):
        self.edit_parameter("hp100_2", new_value=value, new_units='au', new_description='For Secondary disk: Pressure scale height at 100 au')

    @property
    def hprcr(self):
        return self.get_parameter_value("hprcr")

    @hprcr.setter
    def hprcr(self, value):
        self.edit_parameter("hprcr", new_value=value, new_units=None, new_description='Ratio of pressure scale height over tappering off radius at tappering off radius')

    @property
    def plh(self):
        return self.get_parameter_value("plh")

    @plh.setter
    def plh(self, value):
        self.edit_parameter("plh", new_value=value, new_units=None, new_description='Power law index of the pressure scale height radial dependence')
    
    @property
    def plh_2(self):
        return self.get_parameter_value("plh_2")

    @plh_2.setter
    def plh_2(self, value):
        self.edit_parameter("plh_2", new_value=value, new_units=None, new_description='For Secondary disk: Power law index of the pressure scale height radial dependence')

    @property
    def dustopacname_1(self):
        return str(self.get_parameter_value("dustopacname_1"))

    @dustopacname_1.setter
    def dustopacname_1(self, value):
        self.edit_parameter("dustopacname_1", new_value=value, new_units=None, new_description='Opacity file name for the dust opacity 1', new_valuetype='str')

    @property
    def dustopacname_2(self):
        return str(self.get_parameter_value("dustopacname_2"))

    @dustopacname_2.setter
    def dustopacname_2(self, value):
        self.edit_parameter("dustopacname_2", new_value=value, new_units=None, new_description='Opacity file name for the dust opacity 2', new_valuetype='str')

    @property
    def nr_dust_1(self):
        return int(self.get_parameter_value("nr_dust_1"))

    @nr_dust_1.setter
    def nr_dust_1(self, value):
        self.edit_parameter("nr_dust_1", new_value=value, new_units=None, new_description='Number of the dust species with the dust opacity 1')

    @property
    def nr_dust_2(self):
        return int(self.get_parameter_value("nr_dust_2"))

    @nr_dust_2.setter
    def nr_dust_2(self, value):
        self.edit_parameter("nr_dust_2", new_value=value, new_units=None, new_description='Number of the dust species with the dust opacity 2')

    def dust_populations(self):
        """Return the dust populations that are in use.

        A population is in use when its number of size bins is > 0, so a
        single-population model only needs ``nr_dust_2 = 0`` (the other ``*_2``
        parameters are then ignored).

        Returns:
            list of dicts with keys ``name`` (opacity name), ``nr`` (number of
            size bins), ``amin`` and ``amax`` (cm), in population order.
        """
        pops = []
        for i in (1, 2):
            nr = int(self.get_parameter_value('nr_dust_%d' % i) or 0)
            if nr > 0:
                pops.append({'name': str(self.get_parameter_value('dustopacname_%d' % i)),
                             'nr': nr,
                             'amin': self.get_parameter_value('amin_%d' % i),
                             'amax': self.get_parameter_value('amax_%d' % i)})
        return pops

    def _derived_value(self, name, derived, units=None):
        """Return ``derived``; if the stored parameter disagrees, warn and correct it.

        Used for parameters that only summarise other parameters
        (``dust_spec_nr``, ``amin_all``, ``amax_all``). Before v1.8 they were
        read as given, so a stale value (e.g. after editing ``nr_dust_1``)
        produced inconsistent RADMC-3D inputs.
        """
        stored = self.get_parameter_value(name)
        if stored is None or not np.isclose(float(stored), float(derived), rtol=1e-12, atol=0):
            if stored is not None:
                logger.warning('[DiskMINT Warning] %s = %s in the parameters does not match the dust '
                               'populations in use; using %s instead.' % (name, stored, derived))
            self.edit_parameter(name, new_value=derived, new_units=units)
        return derived

    @property
    def dust_spec_nr(self):
        """Total number of dust species = sum of ``nr_dust_*`` of the populations in use."""
        return int(self._derived_value('dust_spec_nr', sum(p['nr'] for p in self.dust_populations())))

    @dust_spec_nr.setter
    def dust_spec_nr(self, value):
        self.edit_parameter("dust_spec_nr", new_value=value, new_units=None, new_description='Total number of dust species')

    @property
    def amin_1(self):
        return self.get_parameter_value("amin_1")

    @amin_1.setter
    def amin_1(self, value):
        self.edit_parameter("amin_1", new_value=value, new_units='cm', new_description='Minimum grain size for dust with opacity 1')

    @property
    def amin_2(self):
        return self.get_parameter_value("amin_2")

    @amin_2.setter
    def amin_2(self, value):
        self.edit_parameter("amin_2", new_value=value, new_units='cm', new_description='Minimum grain size for dust with opacity 2')

    @property
    def amax_1(self):
        return self.get_parameter_value("amax_1")

    @amax_1.setter
    def amax_1(self, value):
        self.edit_parameter("amax_1", new_value=value, new_units='cm', new_description='Maximum grain size for dust with opacity 1')

    @property
    def amax_2(self):
        return self.get_parameter_value("amax_2")

    @amax_2.setter
    def amax_2(self, value):
        self.edit_parameter("amax_2", new_value=value, new_units='cm', new_description='Maximum grain size for dust with opacity 2')

    @property
    def amin_all(self):
        """Smallest grain size [cm] over the dust populations in use."""
        return self._derived_value('amin_all', min(p['amin'] for p in self.dust_populations()), units='cm')

    @amin_all.setter
    def amin_all(self, value):
        self.edit_parameter("amin_all", new_value=value, new_units='cm', new_description='Overall minimum grain size for dust')

    @property
    def amax_all(self):
        """Largest grain size [cm] over the dust populations in use."""
        return self._derived_value('amax_all', max(p['amax'] for p in self.dust_populations()), units='cm')

    @amax_all.setter
    def amax_all(self, value):
        self.edit_parameter("amax_all", new_value=value, new_units='cm', new_description='Overall maximum grain size for dust')

    @property
    def pla_dustsize(self):
        return self.get_parameter_value("pla_dustsize")

    @pla_dustsize.setter
    def pla_dustsize(self, value):
        self.edit_parameter("pla_dustsize", new_value=value, new_units=None, new_description='Power law index for dust grain size distribution slope')

    @property
    def rhobulk(self):
        return self.get_parameter_value("rhobulk")

    @rhobulk.setter
    def rhobulk(self, value):
        self.edit_parameter("rhobulk", new_value=value, new_units='g cm^-3', new_description='Bulk density of dust grains')
        
    @property
    def visc_alpha(self):
        return self.get_parameter_value("visc_alpha")

    @visc_alpha.setter
    def visc_alpha(self, value):
        self.edit_parameter("visc_alpha", new_value=value, new_units=None, new_description='alpha parameter for dust settling (ref. Estrada+2016) and radial distribution')
        
    @property
    def vel_frag(self):
        return self.get_parameter_value("vel_frag")

    @vel_frag.setter
    def vel_frag(self, value):
        self.edit_parameter("vel_frag", new_value=value, new_units='cm s^-1', new_description='fragmentation threshold for dust grains')

    @property
    def radius_drift(self):
        return self.get_parameter_value("radius_drift") * au

    @radius_drift.setter
    def radius_drift(self, value):
        self.edit_parameter("radius_drift", new_value=value, new_units='au', new_description='The grains that needs to be drifted will be dirfted inside this radius')
    
    @property
    def a_drift(self):
        return self.get_parameter_value("a_drift")

    @a_drift.setter
    def a_drift(self, value):
        self.edit_parameter("a_drift", new_value=value, new_units='cm', new_description='The grains that are larger than this size will be drifted in')
        
    @property
    def r_wall_surf(self):
        return self.get_parameter_value("r_wall_surf") * au

    @r_wall_surf.setter
    def r_wall_surf(self, value):
        self.edit_parameter("r_wall_surf", new_value=value, new_units='au', new_description='the surface of the disk inner wall (rim) as well as the outer radii')
    
    @property
    def factor_wall_height(self):
        return self.get_parameter_value("factor_wall_height")

    @factor_wall_height.setter
    def factor_wall_height(self, value):
        self.edit_parameter("factor_wall_height", new_value=value, new_units='', new_description='the factor of how much the disk inner wall will be elevated compared to hp')
    
    @property
    def chemical_save_dir(self):
        return str(self.get_parameter_value("chemical_save_dir"))

    @chemical_save_dir.setter
    def chemical_save_dir(self, value):
        self.edit_parameter("chemical_save_dir", new_value=value, new_units=None, new_description='Directory to save the chemical model', new_valuetype='str')

    @property
    def chemical_save_name(self):
        return str(self.get_parameter_value("chemical_save_name"))

    @chemical_save_name.setter
    def chemical_save_name(self, value):
        self.edit_parameter("chemical_save_name", new_value=value, new_units=None, new_description='Name of this model (and also the chemical part)', new_valuetype='str')

    @property
    def nr_cyl_LIME(self):
        return int(self.get_parameter_value("nr_cyl_LIME"))

    @nr_cyl_LIME.setter
    def nr_cyl_LIME(self, value):
        self.edit_parameter("nr_cyl_LIME", new_value=value, new_units=None, new_description='Number of r grid that will be used in LIME')

    @property
    def nz_cyl_LIME(self):
        return int(self.get_parameter_value("nz_cyl_LIME"))

    @nz_cyl_LIME.setter
    def nz_cyl_LIME(self, value):
        self.edit_parameter("nz_cyl_LIME", new_value=value, new_units=None, new_description='Number of z grid that will be used in LIME')

    """
    (devloping quantities)
    """
    @property
    def R_temp_trans(self):
        return self.get_parameter_value("R_temp_trans") * au

    @R_temp_trans.setter
    def R_temp_trans(self, value):
        self.edit_parameter("R_temp_trans", new_value=value, new_units='au', new_description='The temperature transition radius where the gas temperature deviates (get hotter) from the dust temperature within it')
        
    @property
    def fact_Tgas_2_Tdust(self):
        return self.get_parameter_value("fact_Tgas_2_Tdust")

    @fact_Tgas_2_Tdust.setter
    def fact_Tgas_2_Tdust(self, value):
        self.edit_parameter("fact_Tgas_2_Tdust", new_value=value, new_units=None, new_description='the factor to which the gas temperature is larger than the dust temperature within the temperature transition radius')
        
    @property
    def G0Hab_set(self):
        return self.get_parameter_value("G0Hab_set")

    @G0Hab_set.setter
    def G0Hab_set(self, value):
        self.edit_parameter("G0Hab_set", new_value=value, new_units=None, new_description='The FUV field G0 in Habbin unit at the stellar radius')
    
    def set_default_parameters(self):
        """
        ##########################################
        # set up the default required parameters #
        ##########################################
        
        This function sets default values for a wide range of parameters used in the DiskMINT model. These parameters cover various aspects of the model, including DiskMINT model settings, RADMC3D setup, stellar parameters, disk parameters, dust kappa setup, and chemistry setup. The settings include numerical values, file paths, booleans, and array data. This function essentially acts as a comprehensive initializer for a DiskMINT model.
        
        The initial parameters we set up is for modeling RU Lup with a constant gas-to-dust mass ratio of 100 everywhere in the disk.
        We note that this is not the best-fit model on RU Lup but just set up here as an example.
        
        Remember that any parameter value set by set_default_parameters can be overridden by reading a parameter value from an external source, such as a CSV file, by the function of read_parameters_from_csv. Or it can be directly changed by changing the model class attributes before running the model.
        """
        
        #################################################
        """
        1. RADMC3D Setup
        the basic setups for using RADMC3D, r.f., RADMC3D-2.0 manual
        including:
        radmc3d input
        radmc3d grid
        """
        #
        # RADMC3D input
        #
        # Number of Photon Packages
        self.nphot             = 10000000 # 10M photons
        #
        # Number of Threads using in radmc3d
        self.nthreads          = 8
        #
        # Scattering?
        self.scattering_mode   = 0 # as not including scattering effect
        # Grid parameters
        #
        # The Grid numbers at each axis (here polar axises in a sphere)
        self.nr                = 170 # prev 80; adopted 170 for normal models
        self.ntheta            = 200 # prev 150; adopted 200 for normal models
        self.nphi              = 1   # since now it is a 2d model, nphi = 1 fixed
        #
        # the edge of the grid
        #
        # 0.035 * au to push to dust sublimation radius for RU Lup
        self.rin               = 0.035 # * au
        #
        # rout needs to be large enough to include all the dust in the outer radius
        # 500*au to include as much disk as possible
        self.rout              = 500 # * au
        #
        # maximum allowable step in the grid
        # if 0, nr will be used and it will be an log space r grid
        # if used, once the diff_r is larger than this,
        # the r-grid changes to linear scale
        self.r_step_max        = 0. # * au
        #
        # radial cell centre used to place the density (Mint.rc): 'geometric', sqrt(r_i * r_i+1), since v1.8,
        # the same centre radmc3dPy gives when DiskMINT reads the model back (VHSE, settling, gas
        # temperature, chemistry grid); 'arithmetic', (r_i + r_i+1)/2, reproduces v1.7 and earlier exactly.
        # The environment variable DISKMINT_RADIAL_CENTRE sets this default (e.g. for unchanged old scripts).
        self.radial_centre     = os.environ.get('DISKMINT_RADIAL_CENTRE') or 'geometric'
        #
        # cell volumes used to normalise the disk mass (Mint.vol): 'exact' since v1.8, the volume RADMC-3D uses,
        # 2pi/3 (r_i+1^3 - r_i^3)(cos theta_i - cos theta_i+1), so the model holds exactly mdiskd;
        # 'legacy_approximate' = dr r_c^2 sin(theta_c) dtheta 2pi (v1.7 and earlier), which is too small by
        # ~(dr)^2/12 (arithmetic r_c) or (dr)^2/3 (geometric r_c) per unit dr, so the disk was slightly too heavy.
        # The environment variable DISKMINT_CELL_VOLUME sets this default.
        self.cell_volume       = os.environ.get('DISKMINT_CELL_VOLUME') or 'exact'
        #
        # thetaup needs to be large enough to include all the dust in the higher layers
        # especially for the very puffed up Gaussian disk
        # 1.2; 0.7 # adopted 0.7 for VHSE disks
        # if it is a more puffed up GS disk, it needs to be smaller to reach higher -- 0.2
        self.thetaup           = 0.7

        #################################################
        """
        2. Stellar Parameters
        """
        #
        # stellar spectrum
        # set fmodel_filename = '', if the stellar spectrum is not provided, and then tstar must be provoided
        # Caution: currently the tstar option is not working as chemistry need to read in UV spectrum.
        self.fmodel_filename   = 'RULupSpecModel_wuv.inp' # the stellar spectrum
        #
        # the Temperature of Star, not used if stellar spectrum is provided
        self.tstar             = 4060
        #
        # the Mass of Star 0.67 as from parameters Google Docs
        self.mstar             = 0.7 # * ms
        #
        # the Radius of Star
        # here 0.999999 is used so that the rin could be set as the rstar
        self.rstar             = 2.5 # * 0.999999 *rs
        #
        # the Position of Star
        #  self.pstar             = np.array([0.,0.,0.])
        #
        # disk accretion rate, only used when turn on the viscous heating
        # ms/year where 1 year = 31557600 seconds
        self.mdotacc           = 1e-7 # *ms/(31557600)

        #################################################
        """
        3. Disk Parameters
        """
        #
        # 3.1 Masses
        #
        # Disk dust mass
        self.mdiskd            = 4.0e-4 # * ms
        #
        # Disk gas mass
        # Gas Mass is set by the Gas-to-dust Mass Ratio
        # method 1: simply setup the ratio of g2d
        self.ratio_g2d_global  = 100.
        #
        # method 2: it could be determined from setting up Mgas
        # self.mdiskg            = 4.0e-2 * ms
        # self.ratio_g2d_global  = self.mdiskg/self.mdiskd
        #
        # method 3: set the ratio of g2d reference values as an array
        # with this method, the g2d can be set as a function of radius
        # **TO DO** set up the global ratio g2d accordingly to the radio_g2d
        # read_absolute_dir = '/home/dingshandeng/github/DiskModeling/6-model_IMLup/'
        # ratio_g2d         = np.loadtxt(read_absolute_dir+'ratio_g2d_reference.dat')
        # ratio_g2d_global  = 100. # the global value still needs to be identified manually
        #
        # 3.2 Powerlaw of the surface density
        #
        # set up the reference surface density distribution directly
        self.sigmad_ref        = []
        # surface density power index; usually as -1.0
        # (NOTE) in some codes it is called the column density,
        # surface density is used here to avoid potential confusion
        self.pl_sufdens        = -1.0
        #
        # tapering off power index:
        # the power index of the exponential decay after critical radius (rc = Rc = Rtap)
        # 1.0 as default value -- people usually used
        # from viscous evolving solution, it should be
        # 2+pl_sufdens
        self.pl_tapoff         = 2+self.pl_sufdens
        #
        # tappering Radius Rtap = rc
        self.Rtap              = 63.0 # * au
        #
        # disk inner edge, if not 0, disk has a sharp cut inner edge
        self.rdisk_in          = 0.0 # * au
        #
        # 3.3 Flaring of the disk
        # (Not Important if VHSE turned on)
        #
        # the index refering to how to setup the scaleheight
        # if scaleheight_index == 1, using hp100 as DIANA project
        # hp = hp100 * (r/rc)**plh
        # if scaleheight_index == 2, using hprcr = hp/Rc as DALI model
        # hp = hprcr * rc * (r/rc)**plh
        self.scaleheight_index = 1
        #
        # scale height at 100 au
        self.hp100             = 30 # * au
        #
        # or the scale height could be setup by the scale height at critical radius
        # hprcr: hp over rc ratio
        # hprcr = hp/Rc at Rc (Rtap)
        self.hprcr             = 0.1
        #
        # flaring index of the disk
        self.plh               = 1.10
        #
        # dust settling parameter (ref. Estrada+2016)
        # default is 1e-2 for minor settling
        # or 1e-3 and even 1e-4 for stronger settling
        self.visc_alpha        = 1.0e-2
        #
        # the fragmentation threshold for dust grains
        self.vel_frag          = 100
        #
        # the grain radial drifting size
        self.a_drift           = 5e-3
        # 
        # the grain radial drifting radius
        self.radius_drift      = 300 # au
        #
        # disk inner rim (inner disk wall)
        self.r_wall_surf        = 0.0
        self.factor_wall_height = 1.0
        #
        #
        # 3.4 geometry
        # 
        # disk inclination angle
        self.incl              = 0.0 # 18.8
        #
        # disk position angle
        self.pos               = 0.0 # -121.
        #
        # which angle to observe the disk
        # used in radmc3d
        self.phi               = 0.
        #
        # 2nd disk
        # [**Dev**]
        self.mdiskd_2          = 0.
        self.pl_sufdens_2      = self.pl_sufdens
        self.rdisk_out_2       = 0.
        self.hp100_2           = self.hp100
        self.plh_2             = self.plh

        #################################################
        """
        4. Dust Kappa Setup
        the dust opacity is now setup using dsharp_opac

        **TODO**
        a. put several pre-setup dust opacity files to read
        in and then to be used.
        b. add the feature to set up the opacity using optool
        c. maybe set up the opacity as a stand along object
        """

        #
        # DustKappa File Names and Number of Dust Species
        #
        # file name of dust species
        # dustopacity 1 is setup for small grains, 2 is for large as default
        # but these two can also be changed to other formats
        self.dustopacname_1    = ''
        self.dustopacname_2    = ''
        #
        # number of dust species
        # to setup our VHSE models
        # [NOTE] here we support two different dust species
        # which can be further divided into different subgroups
        # with different sizes.
        self.nr_dust_1         = 20
        self.nr_dust_2         = 0
        # automatically set the total nr of dust
        self.dust_spec_nr      = self.nr_dust_1 + self.nr_dust_2

        #
        # use following parameters to make dust kappa files
        #
        # here a is the radius of dust grain in the unit of cm.
        #
        # minimum size of the dust
        # use 100 AA as 1.0e-6 so that dust is not as small as molecule
        self.amin_1             = 1.0e-6
        self.amin_2             = 1.0e-6
        #
        # maximum size of the dust
        self.amax_1             = 0.3
        self.amax_2             = 0.3
        #
        # automatically set the overall smallest
        # and largest sizes among the two
        self.amin_all           = np.min([self.amin_1, self.amin_2])
        self.amax_all           = np.max([self.amax_1, self.amax_2])
        #
        # power law index of the dust size distribution
        self.pla_dustsize       = 3.5

        #
        # bulk density
        # the bulk density should be larger instead of this value
        # but it seems like it is going to be cancelled so double check the code
        # the rhobulk is used in chemical network
        # prev used 2.5 (too small)
        #
        self.rhobulk            = 3.224   # assume in the unit of [g cm^-3]
        
        """
        **TODO**
        to add the feature of set up fracs and ndsd and all other neccessary
        dust info from the parameter file. But for now, they are either calculated 
        from the function in dust_density.py or from input files .inp
        """
        # mass fraction of dust species
        # it must match with the number of dust species
        # and sum up as 1 to avoid any potential issue
        # set as empty list when it is set up automatically
        #  self.fracs              = []
        # [NOTE] if fracs is setup manually, then ndsd needs to be calculated manually as well

        """
        **TODO**
        add the function of computing ndsd accordingly with fracs
        
        **NOTE**
        the ndsd is now be setup at the dust setup section
        """
        # ndsd = number density * a**2
        #  self.ndsd               = []

        """
        **TODO**
        add the option to change the dust compositions (to be added)
        
        **NOTE**
        the dust composition is now changed in the main file with the utils
        to call the optool
        """
        #
        # Set additional Composition for Troilite
        #
        # fv_troilite = 0.0258 # actually this is currently muted in the wrapper

        #################################################
        """
        5. Chemistry Setup
        """
        #
        # The Name List
        # Tracking all the models have been done
        #

        self.chemical_save_dir  = ''
        self.chemical_save_name = ''

        #
        # The FUV field
        # if 0.0, it will be calculated from the UV spectra
        # carefull here because normally the UV spectra is tricky
        # and likely to be underestimated due to not-enough resolution
        # 
        
        self.G0Hab_set = 0.0 # None
        
        #
        # Grids in Cylindrical Coordinate and
        # For LIME Running and VHSE computation
        #
        """
        #
        # Now nr and nz are hard coded LIME wrapper, so don't change the part here
        #

        # the nr used here will be the same as used in RADMC3D
        # but nz will be slightly increased to match the
        # grid point in ntheta in RADMC3D
        """

        self.nr_cyl_LIME        = 100
        self.nz_cyl_LIME        = 200

        """
        NOTE: to change some parameters of the chemistry part,
        we need to change it directly inside the chemistry/.../*.py files
        For now
        """

        """
        **TO DO**
        have the function of readin and writeout parameters
        from and into the description dat file so that it would be
        easy to change parameters if people prefer to do so
        and the description will be easy as well be easy as well
        """
        
        """
        (developing parameters)
        """
        self.R_temp_trans = 0.
        self.fact_Tgas_2_Tdust = 1.
        
        return 1


def _add_unit_aliases(cls):
    """Give every parameter in ``UNIT_PARAMETERS`` explicit-unit properties.

    The plain property (e.g. ``para.rin``) returns CGS but its setter takes the user unit (au); that is
    kept for compatibility. The aliases say the unit in the name and are symmetric:

    - ``para.rin_cgs``: get and set in CGS (cm);
    - ``para.rin_au``: get and set in the user unit stored in the CSV (au).

    The same pattern applies with ``_msun``, ``_rsun`` and ``_msun_per_yr``.
    """
    for name, (suffix, factor) in UNIT_PARAMETERS.items():
        def get_cgs(self, _n=name):
            return getattr(self, _n)  # exactly the plain property (same floating-point operations)

        def set_cgs(self, value, _n=name, _f=factor):
            setattr(self, _n, value / _f)

        def get_user(self, _n=name):
            return self.get_parameter_value(_n)

        def set_user(self, value, _n=name):
            setattr(self, _n, value)

        setattr(cls, f'{name}_cgs', property(get_cgs, set_cgs, doc=f'{name} in CGS (get and set).'))
        setattr(cls, f'{name}_{suffix}', property(get_user, set_user, doc=f'{name} in {suffix} (get and set).'))
    return cls


_add_unit_aliases(Parameters)
