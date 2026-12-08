"""Support for the v1.7 module names (reorg plan, Phase 4, layout §5).

The old modules (``diskmint.disk_density``, ``diskmint.execute``, ``diskmint.modelgrid``, ``diskmint.dustopac``)
end up as short re-export files in ``diskmint/legacy/``. ``diskmint/__init__.py`` appends that folder to the
package search path, so ``import diskmint.disk_density`` finds ``legacy/disk_density.py`` and loads it under its
old name. ``legacy/`` has no ``__init__.py``: ``diskmint.legacy.*`` is not a public path, and no file is loaded
twice under two names.

Old scripts sometimes replace a function to change what ``runmodel`` does, e.g.
``dd.get_new_dust_density = my_version``. A plain re-export would make that silently do nothing once the
function lives elsewhere, so a legacy module calls :func:`forward_assignments`: assigning one of its forwarded
names also replaces the function in its new home, where the package's own code looks it up.
"""

import importlib
import os
import sys
import types

LEGACY_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'legacy')


class _ForwardingModule(types.ModuleType):
    """Module type whose assignments to forwarded names are copied to the name's new home."""

    def __setattr__(self, name, value):
        target = self.__dict__.get('_legacy_forward', {}).get(name)
        if target is not None:
            setattr(importlib.import_module(target[0]), target[1], value)
        super().__setattr__(name, value)


def forward_assignments(module_name, targets):
    """Make assignments to ``module_name.<old>`` also set ``<new module>.<new name>``.

    Args:
        module_name (str): the legacy module, usually ``__name__``.
        targets (dict): old name -> (new module name, new attribute name).
    """
    module = sys.modules[module_name]
    merged = dict(module.__dict__.get('_legacy_forward', {}))
    merged.update(targets)
    module.__dict__['_legacy_forward'] = merged      # several calls add up (one per Phase 4 step)
    module.__class__ = _ForwardingModule
