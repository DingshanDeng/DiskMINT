"""Dust temperature: run the RADMC-3D thermal Monte Carlo, read the result, clean the midplane.

Moved verbatim from ``disk_density.py`` in v1.8 (the v1.7 names still work through ``diskmint.disk_density``).
"""

import os

import numpy as np

from ..errors import RADMC3DError
from ..radmc3d_wrapper import _radmc3dpy
from ..radmc3d_wrapper import runner


def clean_midplane_temperature(mint, dustdens, Tdust, wav=1330, tau_threshold=1000):
    """
    Replace the noisy Monte Carlo dust temperature deep in the disk by the value just above it.

    Args:
        mint (object): An object containing simulation parameters, including the number of dust species.
        dustdens (object): the radmc3dPy object that handles dust density and optical depth calculations. Must have a `getTau` method and a `taux` attribute.
        Tdust (ndarray): 4D array of dust temperatures with shape (nr, ntheta, nphi, dust_spec_nr).
        wav (float, optional): Wavelength in micron at which the optical depth is computed. Defaults to 1330.
            Keep 1330: with 0.55 (optical) and the same threshold the masked region starts much higher
            (elevation ~0.17 vs ~0.10 rad) and the filled midplane comes out 10-14 % too warm beyond 10 au
            (checked 2026-12-06 against a 1e8-photon reference; see plans/diskmint_v1.8_reorg_plan.md, step 2.9).
            Optical-depth figures and the chemistry inputs (``calc_tau_new``) use 0.55 micron; that is a separate choice.
        tau_threshold (float, optional): Optical depth at ``wav`` above which a cell is replaced. Defaults to 1000.

    Returns:
        ndarray: Updated 4D array of dust temperatures with the same shape as `Tdust`.

    Description:
        Few Monte Carlo photon packets reach the optically thick interior, so there the RADMC-3D dust
        temperature is noisy and can be exactly 0 K in cells no packet reached. The optical depth used is
        ``taux`` from radmc3dPy's ``getTau``: the **radial** optical depth, integrated outward from the inner
        grid edge along each theta (not a vertical optical depth), for the first phi cell. Cells with
        ``taux >= tau_threshold`` are masked. Along each radius, going from the surface (theta = 0) towards the
        midplane, every masked cell gets the temperature of the last unmasked cell above it, separately for each
        dust species. The result is vertically isothermal below the mask top. The true temperature usually keeps
        falling towards the midplane, so this overestimates the midplane temperature slightly (about 2-5 %
        at 1330 micron in the 1-Msun benchmark disk) in exchange for removing the noise and the 0 K cells.

    Raises:
        AttributeError: If `dustdens` does not have the required `getTau` method or `taux` attribute.
        ValueError: If the shapes of input arrays do not match expected dimensions.
    """
    
    # Validate input dimensions
    if Tdust.ndim != 4:
        raise ValueError(f"Expected Tdust to be a 4D array, got {Tdust.ndim}D array instead.")
    
    nr, ntheta, nz, dust_spec_nr = Tdust.shape
    
    # Make a copy of Tdust to preserve the original data
    Tdust_new = Tdust.copy()

    # Retrieve the number of dust species from `mint`
    dust_spec_nr_mint = getattr(mint, 'dust_spec_nr', None)
    if dust_spec_nr_mint is None:
        raise AttributeError("The 'mint' object must have a 'dust_spec_nr' attribute.")
    if dust_spec_nr_mint != dust_spec_nr:
        raise ValueError(f"Mismatch in number of dust species: mint.dust_spec_nr={dust_spec_nr_mint} vs Tdust.shape[3]={dust_spec_nr}.")

    # Calculate optical depth using the provided `dustdens` object
    if not hasattr(dustdens, 'getTau') or not hasattr(dustdens, 'taux'):
        raise AttributeError("The 'dustdens' object must have 'getTau' method and 'taux' attribute.")
    
    # Assuming `getTau` updates the `taux` attribute
    dustdens.getTau(idust=list(range(dust_spec_nr)), wav=wav)
    
    taux_mm = dustdens.taux[:, :, 0]  # radial optical depth at `wav`, first phi cell; shape (nr, ntheta)
    if taux_mm.shape != (nr, ntheta):
        raise ValueError(f"Expected taux_mm shape to be ({nr}, {ntheta}), got {taux_mm.shape} instead.")

    # Create a mask where taux_mm is less than the threshold
    mask = taux_mm < tau_threshold  # Shape: (nr, ntheta)

    for i_dust in range(dust_spec_nr):
        # Extract the Tdust values for the current dust species at midplane
        Tdust_species = Tdust[:, :, 0, i_dust]  # Shape: (nr, ntheta)
        
        if Tdust_species.shape != (nr, ntheta):
            raise ValueError(f"Expected Tdust_species shape to be ({nr}, {ntheta}), got {Tdust_species.shape} instead.")

        # Use where mask is True, else NaN
        Tdust_filled = np.where(mask, Tdust_species, np.nan)
        
        # Forward fill along theta (surface -> midplane): masked cells take the last unmasked value above them
        mask_valid = ~np.isnan(Tdust_filled)
        
        # Create an array of indices along theta
        theta_indices = np.arange(ntheta)
        
        # Replace invalid entries with the last valid index
        idx = np.where(mask_valid, theta_indices, 0)
        idx = np.maximum.accumulate(idx, axis=1)
        
        # Create row indices for advanced indexing
        row_indices = np.arange(nr)[:, np.newaxis]
        
        # Assign the forward-filled values to Tdust_new
        Tdust_new[:, :, 0, i_dust] = Tdust_filled[row_indices, idx]
        
    return Tdust_new


def compute_dust_temperature(mint, bool_clean_dusttemp_midplane=True, command='radmc3d mctherm'):
    """
    Calculates and updates the dust temperature by running RADMC-3D's Monte Carlo thermal simulation and optionally cleans up noise in the midplane.

    Args:
        mint (object): An object containing simulation parameters, including dust species information and fractions.
        bool_clean_dusttemp_midplane (bool, optional): Flag to determine whether to clean noise in the midplane of the dust temperature. Defaults to True.
        command (str, optional): Shell command to execute RADMC-3D's Monte Carlo thermal simulation. Defaults to 'radmc3d mctherm'.

    Returns:
        int: Returns 1 upon successful completion.

    Description:
        This function performs the following steps:
        
        1. **Run RADMC-3D Monte Carlo Thermal Simulation**:
            - Executes the provided shell command (`command`) to run RADMC-3D's `mctherm` mode, which calculates the dust temperature distribution.
        
        2. **Optional Midplane Noise Cleanup**:
            - If `bool_clean_dusttemp_midplane` is set to `True`, the function proceeds to clean up noise in the midplane of the dust temperature distribution.
            - **Steps for Cleaning Midplane Noise**:
                a. **Read Dust Density and Temperature Data**:
                    - Utilizes `radmc3dPy.analyze.readData` to read the dust density (`ddens`) and dust temperature (`dtemp`) data from RADMC-3D output files.
                
                b. **Update Dust Temperature at Midplane**:
                    - Copies the original dust temperature data and passes it to the `set_dusttemp_at_midplane` function along with the `mint` and `dustdens` objects to obtain a cleaned version of the dust temperature (`Tdust_new`).
                
                c. **Backup Original Dust Temperature File**:
                    - Renames the original `dust_temperature.dat` to `dust_temperature_originalmidplane.dat` to preserve the uncleaned data.
                
                d. **Write Cleaned Dust Temperature Data**:
                    - Opens a new `dust_temperature.dat` file and writes the cleaned dust temperature data in the required format for RADMC-3D.
                    - The data is written in Fortran-style (column-major order) to ensure compatibility with RADMC-3D's expectations.
        
        **Note**: Ensure that the `set_dusttemp_at_midplane` function is defined and accessible within the scope where this function is used.

    Raises:
        FileNotFoundError: If the RADMC-3D output files (`dust_density.inp`, `dust_temperature.dat`) are not found.
        RADMC3DError: If the RADMC-3D command fails or writes no dust_temperature.dat.
        AttributeError: If the `mint` object lacks required attributes such as `dust_spec_nr` or `fracs`.
        ValueError: If the shapes of the temperature arrays do not match expected dimensions.

    Example:
        ```python
        # Assuming `mint` and `dustdens` objects are properly initialized
        result = get_new_dust_temperature(mint)
        if result == 1:
            print("Dust temperature updated successfully.")
        else:
            print("An error occurred while updating dust temperature.")
        ```
    """
    # Run RADMC-3D Monte Carlo Thermal Simulation (raises RADMC3DError on failure)
    runner.run_radmc3d(command)
    if not os.path.isfile('dust_temperature.dat'):
        raise RADMC3DError(f"'{command}' finished but wrote no dust_temperature.dat in {os.getcwd()}.")

    # Optional: Clean noise in the midplane of the dust temperature
    if bool_clean_dusttemp_midplane:
        # Read dust temperature and density data from RADMC-3D output
        try:
            dustdens = _radmc3dpy.readData(dtemp=True, ddens=True) # , binary=False)
        except FileNotFoundError as e:
            raise FileNotFoundError("Required RADMC-3D output files not found.") from e

        # Copy original dust temperature data
        Tdust = dustdens.dusttemp.copy()

        # Clean the dust temperature at the midplane
        Tdust_new = clean_midplane_temperature(mint, dustdens, Tdust)

        # Backup the original dust_temperature.dat file (also for the initial Gaussian run)
        os.replace('dust_temperature.dat', 'dust_temperature_originalmidplane.dat')

        # Retrieve dimensions from the dust temperature array
        nr, ntheta, nphi, nrspec = Tdust.shape

        # Write the cleaned dust temperature data to a new dust_temperature.dat file
        try:
            with open('dust_temperature.dat', 'w') as f:
                f.write('1\n')  # Format number
                f.write(f"{nr * ntheta * nphi}\n")  # Number of cells
                f.write(f"{nrspec}\n")  # Number of dust species

                for i in range(nrspec):
                    # Flatten the 3D dust temperature array for the current species in Fortran order
                    data = Tdust_new[:, :, :, i].ravel(order='F')
                    # Write the flattened data to the file with scientific notation
                    np.savetxt(f, data, fmt="%13.6e")
                    f.write('\n')  # Ensure separation between species
        except IOError as e:
            raise IOError("Failed to write the cleaned dust_temperature.dat file.") from e

    return 1
