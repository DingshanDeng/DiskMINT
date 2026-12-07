"""Parameter CSV reading/writing and the unit table of :class:`diskmint.model.Parameters`.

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
import os
import warnings

import numpy as np

import logging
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
