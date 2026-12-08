"""The reduced chemical network: find the network and binaries, write the Fortran inputs, run, collect
the outputs.

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import logging
import os
import shutil
import subprocess
import time

import numpy as np

from .. import constants as const
from ..errors import ChemistryError

_trapz = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz  # np.trapz is gone in NumPy 2
logger = logging.getLogger(__name__)


_CHEM_BINARIES = ('disk_main', 'disk_extract')


def write_network_inputs(mint, chem_code_dir, G0Hab_set=0.0):
    """
    write the input files for the DiskMINT Fortran chemical network module
    
    Args:
        mint (object): The DiskMINT model object containing the data and parameters to be saved.
        chem_code_dir (str): where the chemistry code is put
        G0Hab_set (0.0 or other float > 0.0): the G0 at stellar surface in Hab units
    """

    para = mint.parameters

    #  chemical_save_dir = para.chemical_save_dir
    save_name = para.chemical_save_name
    logger.info('the model named as \n%s' % (save_name))
    read_initgrid_file = 'COinitgrid-' + save_name + '-cyl.dat'

    # read in the grid info
    with open(read_initgrid_file, 'r') as f:
        lines = f.readlines()
        nr = int(lines[1][3:-1])
        nz = int(lines[2][3:-1])

    ###############################################################
    # Compute few quantities needed by the chemical model
    ###############################################################
    #
    # 1. Compute 0th, 1st and 2nd moment of the dust distribution
    #
    def dust_fun(nn):
        exp = nn - para.pla_dustsize
        if abs(exp) < 1e-10:
            return np.log(para.amax_all / para.amin_all)
        return (para.amax_all ** exp - para.amin_all ** exp) / exp

    eta = 1.4 * const.mp / para.rhobulk / para.ratio_g2d_global
    nd = 3.0 * eta * dust_fun(1) / 4.0 / np.pi / dust_fun(4)
    nda = 3.0 * eta * dust_fun(2) / 4.0 / np.pi / dust_fun(4)
    nda2 = 3.0 * eta * dust_fun(3) / 4.0 / np.pi / dust_fun(4)
    
    #
    # 2. Compute G0 (UV radiation field) from spectrum (in Habing units)
    #
    #  f        = np.loadtxt('../../'+fmodel_filename)
    #  f        = np.loadtxt(mint.file_dir+para.fmodel_filename)
    #  wl       = f[:,0]
    #  Fnu      = f[:,1]*(3.08572e18/para.rstar)**2
    # (developing)
    # the one I was using 
    if G0Hab_set == 0.0:
        wl  = mint.lam
        Fnu = mint.Fnu * (3.08572e18 / para.rstar) ** 2
        nu  = const.clum / wl / 1.0e-4
        wll = const.hh * const.clum / 13.6 / const.eV / 1.0e-4
        wlu = const.hh * const.clum / 6.0 / const.eV / 1.0e-4
        Fnu[wl < wll] = 0.0
        Fnu[wl > wlu] = 0.0
        G0Hab = _trapz(Fnu[::-1], nu[::-1]) / 1.6e-3
    else:
        G0Hab = G0Hab_set
        
    # 
    ###############################################################
    # Read structure computed with RADMC-3D and write it in a 
    # format compatible with the chemical model
    ###############################################################
    #
    f = np.loadtxt(read_initgrid_file, skiprows=4, delimiter=',')
    rdisk = np.reshape(f[:, 0], (nr, nz))
    zrdisk = np.reshape(f[:, 1], (nr, nz))
    zdisk = np.reshape(f[:, 2], (nr, nz))
    ndisk = np.reshape(f[:, 3], (nr, nz))  # nH
    Tgdisk = np.reshape(f[:, 4], (nr, nz))
    Avdisk = np.reshape(1.086 * f[:, 5], (nr, nz))
    Avup = np.reshape(1.086 * f[:, 6], (nr, nz))
    Avdn = np.reshape(1.086 * f[:, 7], (nr, nz))
    Tddisk = Tgdisk.copy()  # the area weighted Tdust = Tgas.

    """(developing) 01/08/2025
    in the new version, we need to input the <nd>, <nda>, and <nda2>
    for different locations (as function of r, z)
    they are calculated here and then be read in in the chemical network
    the file to be save/read is called dust.moment
    """ 
    nd_2d   = np.reshape(f[:, 10], (nr, nz))
    nda_2d  = np.reshape(f[:, 11], (nr, nz))
    nda2_2d = np.reshape(f[:, 12], (nr, nz))

    #
    # write out the initial required files for chemistry
    #
    #  directory = 'chemistry/data/struc/'
    directory = os.path.join(mint.file_dir, 'chemistry', 'data', 'struc')
    # Create the directory and any missing parent directories if they don't exist
    os.makedirs(directory, exist_ok=True)

    nrtmp = 0
    nztmp = np.zeros(nr, dtype=int)
    for i in range(0, nr):
        for j in range(nz - 1, -1, -1):
            if (ndisk[i, j] > 1.0):
                nztmp[i] += 1
        if (nztmp[i] > 0): nrtmp += 1
    # Write parameters files
    with open(os.path.join(directory, 'diskparameters'), 'w+') as f:
        f.write('%s \n' % para.rstar)
        f.write('%s \n' % G0Hab)
        f.write('%s \n' % nd)
        f.write('%s \n' % nda)
        f.write('%s \n' % nda2)
    
    # Write out the dust moment 
    with open(os.path.join(directory, 'dustmoment'), 'w+') as f:
        f.write('%s \n' % nrtmp)
        for i in range(0, nr):
            if (nztmp[i] > 0):
                f.write('%s \n' % nztmp[i])
                for j in range(0, nz):
                    if (ndisk[i, j] > 1.0):
                        f.write('%13.6e %13.6e %13.6e\n' % (
                        nd_2d[i, j], nda_2d[i, j], nda2_2d[i, j]))
        
    # Write the disk structure
    with open(os.path.join(directory, 'diskstructure'), 'w+') as f:
        f.write('%s \n' % nrtmp)
        for i in range(0, nr):
            if (nztmp[i] > 0):
                f.write('%s \n' % nztmp[i])
                for j in range(0, nz):
                    if (ndisk[i, j] > 1.0):
                        f.write('%13.6e %13.6e %13.6e %13.6e %13.6e %13.6e %13.6e %13.6e \n' % (
                        np.log10(rdisk[i, j] / const.au),
                        np.log10(zdisk[i, j] / const.au), 
                        np.log10(ndisk[i, j]), np.log10(Tgdisk[i, j]),
                        np.log10(Tddisk[i, j]),
                        Avdisk[i, j], Avup[i, j], Avdn[i, j]))
                        
    # Write the UV field
    with open(os.path.join(directory, 'uvfield'), 'w+') as f:
        for i in range(0, nr):
            for j in range(0, nz):
                if (ndisk[i, j] > 1.0):
                    f.write('%13.6e %13.6e %13.6e \n' % (Avdisk[i, j], Avup[i, j], Avdn[i, j]))

    """
    NOTE 
    This is used in the earlier version of the write_chem_input
    where we execute the chemistry code inside the diskmint package
    now we would execute the chemistry code inside each data file
    so we will need to copy other input files back instead.
    
    #
    # copy the strcuture to the chemical code directory
    #
    source_dir = directory
    destination_dir = os.path.join(chem_code_dir, 'data', 'struc')

    # Get a list of all files in the source directory
    #  files = os.listdir(source_dir)
    files = ['diskparameters', 'dustmoment', 'diskstructure', 'uvfield']

    # Iterate over the files and copy them to the destination directory
    for file in files:
        source_file = os.path.join(source_dir, file)
        destination_file = os.path.join(destination_dir, file)
        if os.path.isfile(source_file):
            shutil.copy2(source_file, destination_file)
    """
    
    #
    # copy the chem input from the chemical code dir
    #
    source_dir = os.path.join(chem_code_dir, 'data', 'chem')
    destination_dir = os.path.join(mint.file_dir, 'chemistry', 'data', 'chem')

    logger.info("Checking paths:")
    logger.info('%s %s', "SOURCE:     ", source_dir)
    logger.info('%s %s', "DESTINATION:", destination_dir)

    # Make sure the source exists
    if not os.path.exists(source_dir):
        raise FileNotFoundError(f"Source folder does not exist: {source_dir}")

    # Create destination's parent directory
    os.makedirs(os.path.dirname(destination_dir), exist_ok=True)

    # If destination exists, delete it (clean copy)
    if os.path.exists(destination_dir):
        logger.info("Removing existing destination folder...")
        shutil.rmtree(destination_dir)

    # Copy folder
    logger.info("Copying folder...")
    shutil.copytree(source_dir, destination_dir)
    logger.info(f"Copied chemistry input folder from:\n  {source_dir}\nto:\n  {destination_dir}")

    # Confirm contents
    logger.info("Contents of copied folder:")
    for root, dirs, files in os.walk(destination_dir):
        for name in files:
            logger.info(os.path.join(root, name))
    
    logger.info(f"Copied chemistry input folder from:\n  {source_dir}\nto:\n  {destination_dir}")
    
    return 1


def collect_network_outputs(mint, chem_code_exe_dir, chem_network_name='reducedRGH22', bool_save_allab=False):
    """
    write the chemical output (Fortran style) in the Python style back to the model directory
    
    Args:
        mint (object): The DiskMINT model object containing the data and parameters to be saved.
        chem_code_exe_dir (str): where the chemistry code is executed
        chem_network_name (str): the name of the chemical network (just for recording)
        bool_save_allab (bool): if true, then save all of the abundance files from the chemistry output to the main data folder
    """

    para = mint.parameters

    write_dir = mint.file_dir
    save_name = para.chemical_save_name

    logger.info('saving the model of %s to\n%s' % (save_name, write_dir))

    # read in the grid info
    file_COinitgrid = os.path.join(write_dir, 'COinitgrid-' + save_name + '-cyl.dat')
    with open(file_COinitgrid, 'r') as f:
        lines = f.readlines()
        nr = int(lines[1][3:-1])
        nz = int(lines[2][3:-1])

    logger.info('load initgrid ' + file_COinitgrid)

    # setup the grid for output
    f = np.loadtxt(file_COinitgrid, skiprows=4, delimiter=',')
    rdisk = f[:, 0]
    zdisk = f[:, 2]
    ndisk = f[:, 3]
    abh2 = np.zeros(nr * nz)
    abh2[:] = -99
    abc18o = np.zeros(nr * nz)
    abc18o[:] = -99

    logger.info(ndisk.shape)
    logger.info(abh2.shape)

    logger.info('Reading/saving the files from %s'%(chem_code_exe_dir))
    
    outab_h2 = os.path.join(chem_code_exe_dir, 'out', 'ab', 'H2.txt')
    #  f = np.loadtxt('out/ab/H2.txt',skiprows=1)
    f = np.loadtxt(outab_h2, skiprows=1)
    abh2tmp = f[:, 2]
    outab_c18o = os.path.join(chem_code_exe_dir, 'out', 'ab', 'CO@.txt')
    #  f = np.loadtxt('out/ab/CO@.txt',skiprows=1)
    f = np.loadtxt(outab_c18o, skiprows=1)
    abc18otmp = f[:, 2]

    logger.info(abh2tmp.shape)
    logger.info(abh2[ndisk > 1.0].shape)

    abh2[ndisk > 1.0] = abh2tmp
    abc18o[ndisk > 1.0] = abc18otmp

    file_COendgrid = os.path.join(write_dir, 'COendgrid-' + chem_network_name + '-' + save_name + '-cyl.chem')
    with open(file_COendgrid, 'w+') as f:
        k = 0
        for i in range(nr):
            for j in range(nz):
                f.write('%13.5e %13.5e %13.5e %13.5e\n' % (rdisk[k], zdisk[k], abh2[k], abc18o[k]))
                k += 1

    logger.info('Done, saving file to %s' % (file_COendgrid))
     
    if bool_save_allab:
        # save all the ab files from the chemistry output to the main data/chemistry/ab
        #
        # copy the strcuture to the chemical code directory
        #
        source_dir = os.path.join(chem_code_exe_dir, 'out', 'ab')
        destination_dir = os.path.join(write_dir, 'chemistry', 'out', 'ab')
        
        # make (sure exist) of the dir requested is there; if not, make them
        os.makedirs(destination_dir, exist_ok=True)
        logger.info(f"Directory ready: {destination_dir}")
        
        # Get a list of all files in the source directory
        files = os.listdir(source_dir)

        # Iterate over the files and copy them to the destination directory
        for file in files:
            source_file = os.path.join(source_dir, file)
            destination_file = os.path.join(destination_dir, file)
            if os.path.isfile(source_file):
                shutil.copy2(source_file, destination_file)

    return 1


def _is_binary_dir(path):
    """True if *path* holds the chemistry binaries but no network data."""
    return (os.path.isdir(path)
            and not os.path.isdir(os.path.join(path, 'data', 'chem'))
            and all(os.path.isfile(os.path.join(path, b)) for b in _CHEM_BINARIES))


def get_chemistry_paths(chem_code_name_or_path='reducedRGH22', bin_dir=None, require_binaries=True):
    """
    Resolve the chemistry network folder and the compiled binaries.

    Args:
        chem_code_name_or_path (str): name of a network shipped with DiskMINT
            (``src/diskmint/data/chem/<name>``) or the path to a network folder
            that contains ``data/chem/``.
        bin_dir (str or None): folder with ``disk_main`` and ``disk_extract``.
            If given, the binaries must be there. If None, search the PATH,
            then ``chemistry/bin`` of the source tree.
        require_binaries (bool): if False, a missing binary is returned as None instead of raising
            (for writing the network inputs only; v1.8).

    Returns:
        (chem_dir, bin_main, bin_extract): absolute paths.

    Raises:
        FileNotFoundError: if the network or (with ``require_binaries``) a binary cannot be found.
    """
    # the diskmint package folder (this file is in diskmint/chemistry/)
    current_pkg_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    # --- 1. network folder ---
    # Before v1.8 the default chem_code_dir was the binary folder chemistry/bin
    # (and DISKMINT_BIN_DIR set it). Accept that, with a warning.
    if _is_binary_dir(chem_code_name_or_path):
        logger.warning(
            f"[DiskMINT Warning] chem_code_dir = {chem_code_name_or_path} is a binary folder, "
            "not a chemistry network. Using it as chem_bin_dir and the network 'reducedRGH22'. "
            "Set mint.chem_bin_dir for the binaries and mint.chem_code_dir for the network.")
        if bin_dir is None:
            bin_dir = chem_code_name_or_path
        chem_code_name_or_path = 'reducedRGH22'

    internal_path = os.path.join(current_pkg_dir, 'data', 'chem', chem_code_name_or_path)
    if os.path.isdir(chem_code_name_or_path):
        chem_dir = os.path.abspath(chem_code_name_or_path)
        logger.info(f"Using custom chemistry path: {chem_dir}")
    elif os.path.isdir(internal_path):
        chem_dir = internal_path
        logger.info(f"Using internal chemistry template: {chem_code_name_or_path}")
    elif os.path.isdir(os.path.join(current_pkg_dir, 'data', 'chem',
                                    os.path.basename(os.path.normpath(chem_code_name_or_path)))):
        # v1.7 scripts use <repo>/chemistry/<network>; that copy was removed in
        # v1.8 (identical to the shipped one in src/diskmint/data/chem)
        name = os.path.basename(os.path.normpath(chem_code_name_or_path))
        chem_dir = os.path.join(current_pkg_dir, 'data', 'chem', name)
        logger.warning(f"[DiskMINT Warning] {chem_code_name_or_path} does not exist; using the "
                       f"network '{name}' shipped with DiskMINT. Set chem_code_dir = '{name}'.")
    else:
        raise FileNotFoundError(f"Chemistry setup '{chem_code_name_or_path}' not found.\n"
                                f"Checked: {chem_code_name_or_path} (custom) AND {internal_path} (internal)")

    # --- 2. binaries ---
    if bin_dir is not None:
        missing = [b for b in _CHEM_BINARIES if not os.path.isfile(os.path.join(bin_dir, b))]
        if missing and not require_binaries:
            return chem_dir, None, None
        if missing:
            raise FileNotFoundError(
                f"chem_bin_dir = {bin_dir} does not contain {', '.join(missing)}. "
                "Compile the chemistry code (make install) or fix chem_bin_dir / DISKMINT_BIN_DIR.")
        bin_dir = os.path.abspath(bin_dir)
        return chem_dir, os.path.join(bin_dir, 'disk_main'), os.path.join(bin_dir, 'disk_extract')

    def find_binary(binary_name):
        path_in_env = shutil.which(binary_name)
        if path_in_env:
            return path_in_env
        fallbacks = [
            # a network inside a source tree: .../chemistry/<net>/../../bin (legacy layout)
            os.path.abspath(os.path.join(chem_dir, '..', '..', 'bin', binary_name)),
            # running from the source tree: root/chemistry/bin
            os.path.abspath(os.path.join(current_pkg_dir, '..', '..', 'chemistry', 'bin', binary_name)),
        ]
        for p in fallbacks:
            if os.path.isfile(p):
                return p
        return None

    bin_main = find_binary('disk_main')
    bin_extract = find_binary('disk_extract')

    if (not bin_main or not bin_extract) and not require_binaries:
        return chem_dir, bin_main, bin_extract
    if not bin_main or not bin_extract:
        logger.error("[DiskMINT Error] Could not find Fortran binaries 'disk_main' or 'disk_extract'.")
        logger.info("Please ensure they are compiled and added to your PATH,")
        logger.info("or set mint.chem_bin_dir (or the environment variable DISKMINT_BIN_DIR).")
        raise FileNotFoundError("Missing Fortran Binaries")

    return chem_dir, bin_main, bin_extract


def run_chemistry(mint, chem_code_dir, G0Hab_set=0.0, bool_save_allab=False, verbose=True,
                 chem_bin_dir=None):
    """
    Run the chemical network of the DiskMINT model.

    Args:
        mint (object): The DiskMINT model object containing the data and parameters to be saved.
        chem_code_dir (str): network name (e.g. 'reducedRGH22') or path to a network folder
        G0Hab_set (float): The G0 at the stellar surface in Habing units (optional).
        bool_save_allab (bool): Whether to save all abundance outputs to the chemistry data directory.
        verbose (bool): If true, printout some texts for debuggin and monitoring
        chem_bin_dir (str or None): folder with disk_main/disk_extract; None = search
            (see get_chemistry_paths)
    """
    
    # Absolute paths and working directories
    target_dir = radmc_data_dir = mint.file_dir
    os.chdir(target_dir)
    
    # Print initial directory info
    current_dir = os.getcwd() # os.path.dirname(os.path.abspath(__file__))

    if verbose:
        logger.info('changed to radmc3d data directory:\n' + current_dir)
    
    # data_dir = mint.file_dir # os.path.join(target_dir, 'data')
    # chem_code_dir = os.path.join(package_position, 'chemistry', 'reducedRGH22')
    """NOTE: now all the chemistry will be running inside the local folder"""
    chem_code_exe_dir = os.path.join(mint.file_dir, 'chemistry')
    
    # ---------------------------------------------------------
    # NEW: Flexible Binary Discovery (1/30/2026; v1.6.1)
    # ---------------------------------------------------------
    
    # 1. Get all paths using the new helper
    # Defaults to 'reducedRGH22' if user passes nothing
    real_chem_dir, bin_main, bin_extract = get_chemistry_paths(chem_code_dir, bin_dir=chem_bin_dir)
    
    # 2. Update source_dir logic
    # (Previously you joined 'data/chem', make sure this matches your new structure)
    # If you moved the files to src/diskmint/data/chem/reducedRGH22/data/chem/, keep this:
    source_dir = os.path.join(real_chem_dir, 'data', 'chem')
    
    if not os.path.isdir(source_dir):
        # Fallback if the folder structure is slightly shallower
        source_dir = real_chem_dir 
        
    logger.info(f"Reading chemistry input files from: {source_dir}")
    logger.info(f"Using binaries: {bin_main}, {bin_extract}")

    # fortran_executable_disk_main = bin_main
    # fortran_executable_disk_extract = bin_extract
    
    # ---------------------------------------------------------
    # End of Update
    # ---------------------------------------------------------
    
    # Write input files for the chemical network
    # write_chem_input(mint, chem_code_dir, G0Hab_set=G0Hab_set)
    # UPDATE: Pass 'real_chem_dir' (the full path), not 'chem_code_dir' (the name)
    write_network_inputs(mint, real_chem_dir, G0Hab_set=G0Hab_set)
    
    # Print initial directory info again to make sure
    current_dir = os.getcwd()
    if verbose:
        logger.info('Original script directory:\n' + current_dir)

    # Change to chemistry working directory
    if verbose:
        logger.info('Changing working directory to the chemical network dir:')
        logger.info('This dir should be X/chemistry/')
        logger.info(chem_code_exe_dir)
    os.chdir(chem_code_exe_dir)

    current_dir = os.getcwd()
    if verbose:
        logger.info('Current working directory (after change):\n' + current_dir)

    # Timing the run
    if verbose:
        time0 = time.time()
        logger.info('--------------------')
        logger.info(f'Solving Chemistry')
        logger.info(f'START at {time0:.2f} [s]')
        logger.info('%s %s', 'Wall time:', time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())) 
        logger.info(f'Elapsed = {time0 / 3600.0:.2f} HOURS')
        logger.info('--------------------')

    # Run Fortran chemistry code; go back to the model folder even if it fails
    try:
        for exe in (bin_main, bin_extract):
            result = subprocess.run([exe], cwd=chem_code_exe_dir)
            if result.returncode != 0:
                raise ChemistryError(f"{exe} failed with exit status {result.returncode} "
                                     f"(in {chem_code_exe_dir}). See its output above.")
    finally:
        os.chdir(radmc_data_dir)

    # Output timing info
    if verbose:
        time_elapsed = time.time() - time0
        logger.info('--------------------')
        logger.info(f'END after {time_elapsed:.2f} [s]')
        logger.info('%s %s', 'Wall time:', time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())) 
        logger.info(f'Cost = {time_elapsed / 3600.0:.2f} HOURS')
        logger.info('--------------------')

    # Write chemical network output
    collect_network_outputs(mint, chem_code_exe_dir, chem_network_name=os.path.basename(os.path.normpath(real_chem_dir)), bool_save_allab=bool_save_allab)

    # Return to original working directory
    os.chdir(radmc_data_dir)
    if verbose:
        logger.info('Returned to original working directory:\n' + os.getcwd())

        logger.info('Done! Chemical network finished. Use LIME or RADMC-3D for radiative transfer.')

    return 1
