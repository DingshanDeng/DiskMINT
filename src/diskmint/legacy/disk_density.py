"""v1.7 name ``diskmint.disk_density`` (``dd``), kept so old scripts run unchanged (removed in v2.0).

Every function that was in ``disk_density.py`` now lives in a topic module (layout plan section 2.1); this file
only maps the old names to them. New code should import from the new homes, e.g.
``from diskmint.density import vertical_structure`` and call ``vertical_structure.solve_vhse(mint)``.

Old name                      -> new home
get_new_dust_density          -> density.vertical_structure.solve_vhse
set_dust_settling             -> density.vertical_structure.apply_dust_settling
place_rhodust_all             -> density.density_2d.place_dust_sizes
problem_setup                 -> radmc3d_wrapper.inputs.write_radmc3d_inputs
get_new_dust_temperature      -> thermal.dust_temperature.compute_dust_temperature
solve_gastemp                 -> thermal.gas_temperature.solve_gas_temperature
calc_tau_new                  -> thermal.optical_depth.optical_depth_cyl
chemistry_setup               -> chemistry.grid.write_chemistry_grid
runchemistry                  -> chemistry.network.run_chemistry
savemodel                     -> io.model_dir.save_model
(the full list is below)"""

from ._legacy import forward_assignments
# module objects old scripts reached through dd (dd.const, dd.dustopac, dd.modelgrid)
from . import constants as const  # noqa: F401
from .dust_properties import opacity as dustopac  # noqa: F401
from .radmc3d_wrapper import _radmc3dpy as modelgrid  # noqa: F401
from .chemistry.grid import (write_chemistry_grid as chemistry_setup)  # noqa: F401
from .chemistry.network import (write_network_inputs as write_chem_input,
                                collect_network_outputs as write_chem_output, _is_binary_dir,
                                get_chemistry_paths, run_chemistry as runchemistry, _CHEM_BINARIES)  # noqa: F401
from .density.density_2d import (place_ratio_g2d, clean_dust_density as clean_rhodust_array,
                                 place_dust_sizes as place_rhodust_all)  # noqa: F401
# dd.runmodel left disk_density before v1.7, but old example scripts still call it
from .pipeline import run_model as runmodel  # noqa: F401
from .density.surface_density import (place_surface_density)  # noqa: F401
from .density.vertical_structure import (solve_vhse as get_new_dust_density,
                                         _settle_cyl as set_dust_settling_cyl,
                                         _read_rhodust_probset as read_in_rhodust,
                                         apply_dust_settling as set_dust_settling)  # noqa: F401
from .experimental.inner_rim import (add_inner_rim as add_dust_rim)  # noqa: F401
from .experimental.temperature_decoupling import (_heat_balance_viscous as func_Tgas_visc)  # noqa: F401
from .grid.spherical import (refine_inner_edge as grid_refine_inner_edge,
                             radial_walls as grid_radial_profile, theta_walls as grid_vertical_layer)  # noqa: F401
from .grid.transforms import (_linear as func_ext, extend_inner_sph as extend_insphr, sph2cyl, cyl2sph,
                              extend_inner_sph_dust as extend_insphr_dust, sph2cyl_dust, cyl2sph_dust,
                              fill_nan_log as fill_nan_in_2d_array_inlog)  # noqa: F401
from .io.model_dir import (_copy_by_extension as copy_files_with_extension, save_model as savemodel)  # noqa: F401
from .io.radmc import (write_grid3d as save_3dgrid_to_dat, read_grid3d as load_3dgrid_from_dat)  # noqa: F401
from .radmc3d_wrapper.inputs import (write_radmc3d_inputs as problem_setup)  # noqa: F401
from .radmc3d_wrapper.runner import (run_radmc3d)  # noqa: F401
from .thermal.dust_temperature import (clean_midplane_temperature as set_dusttemp_at_midplane,
                                       compute_dust_temperature as get_new_dust_temperature)  # noqa: F401
from .thermal.gas_temperature import (_heat_balance as func_Tgas, smooth_gas_temperature as smooth_gas_temp,
                                      solve_gas_temperature as solve_gastemp,
                                      write_parametric_gas_temperature)  # noqa: F401
from .thermal.optical_depth import (optical_depth_cyl as calc_tau_new)  # noqa: F401

# Assigning an old name (dd.sph2cyl = f) also replaces the function in its new home, so the
# package uses the replacement too (layout plan section 5).
forward_assignments(__name__, {
    'runmodel': ('diskmint.pipeline', 'run_model'),
    'save_3dgrid_to_dat': ('diskmint.io.radmc', 'write_grid3d'),
    'load_3dgrid_from_dat': ('diskmint.io.radmc', 'read_grid3d'),
    'grid_refine_inner_edge': ('diskmint.grid.spherical', 'refine_inner_edge'),
    'grid_radial_profile': ('diskmint.grid.spherical', 'radial_walls'),
    'grid_vertical_layer': ('diskmint.grid.spherical', 'theta_walls'),
    'func_ext': ('diskmint.grid.transforms', '_linear'),
    'extend_insphr': ('diskmint.grid.transforms', 'extend_inner_sph'),
    'sph2cyl': ('diskmint.grid.transforms', 'sph2cyl'),
    'cyl2sph': ('diskmint.grid.transforms', 'cyl2sph'),
    'extend_insphr_dust': ('diskmint.grid.transforms', 'extend_inner_sph_dust'),
    'sph2cyl_dust': ('diskmint.grid.transforms', 'sph2cyl_dust'),
    'cyl2sph_dust': ('diskmint.grid.transforms', 'cyl2sph_dust'),
    'fill_nan_in_2d_array_inlog': ('diskmint.grid.transforms', 'fill_nan_log'),
    'copy_files_with_extension': ('diskmint.io.model_dir', '_copy_by_extension'),
    'savemodel': ('diskmint.io.model_dir', 'save_model'),
    'place_surface_density': ('diskmint.density.surface_density', 'place_surface_density'),
    'place_ratio_g2d': ('diskmint.density.density_2d', 'place_ratio_g2d'),
    'clean_rhodust_array': ('diskmint.density.density_2d', 'clean_dust_density'),
    'place_rhodust_all': ('diskmint.density.density_2d', 'place_dust_sizes'),
    'get_new_dust_density': ('diskmint.density.vertical_structure', 'solve_vhse'),
    'set_dust_settling_cyl': ('diskmint.density.vertical_structure', '_settle_cyl'),
    'read_in_rhodust': ('diskmint.density.vertical_structure', '_read_rhodust_probset'),
    'set_dust_settling': ('diskmint.density.vertical_structure', 'apply_dust_settling'),
    'problem_setup': ('diskmint.radmc3d_wrapper.inputs', 'write_radmc3d_inputs'),
    'run_radmc3d': ('diskmint.radmc3d_wrapper.runner', 'run_radmc3d'),
    'set_dusttemp_at_midplane': ('diskmint.thermal.dust_temperature', 'clean_midplane_temperature'),
    'get_new_dust_temperature': ('diskmint.thermal.dust_temperature', 'compute_dust_temperature'),
    'func_Tgas': ('diskmint.thermal.gas_temperature', '_heat_balance'),
    'smooth_gas_temp': ('diskmint.thermal.gas_temperature', 'smooth_gas_temperature'),
    'solve_gastemp': ('diskmint.thermal.gas_temperature', 'solve_gas_temperature'),
    'write_parametric_gas_temperature': ('diskmint.thermal.gas_temperature', 'write_parametric_gas_temperature'),
    'calc_tau_new': ('diskmint.thermal.optical_depth', 'optical_depth_cyl'),
    'add_dust_rim': ('diskmint.experimental.inner_rim', 'add_inner_rim'),
    'func_Tgas_visc': ('diskmint.experimental.temperature_decoupling', '_heat_balance_viscous'),
    'chemistry_setup': ('diskmint.chemistry.grid', 'write_chemistry_grid'),
    'write_chem_input': ('diskmint.chemistry.network', 'write_network_inputs'),
    'write_chem_output': ('diskmint.chemistry.network', 'collect_network_outputs'),
    '_is_binary_dir': ('diskmint.chemistry.network', '_is_binary_dir'),
    'get_chemistry_paths': ('diskmint.chemistry.network', 'get_chemistry_paths'),
    'runchemistry': ('diskmint.chemistry.network', 'run_chemistry'),
    '_CHEM_BINARIES': ('diskmint.chemistry.network', '_CHEM_BINARIES'),
})
