#!/usr/bin/env python
# -*- coding: utf-8 -*-
# author: Dingshan Deng @ University of Arizona
# contact: dingshandeng@arizona.edu
# created: 04/14/2025
# new version updated: 04/14/2025
# DiskMINT v1.5.0


"""
Many of the following functions 
are based on the radmc3dPy v2.0.0 
by Attila Juhasz, 
maintained by Cornelis Dullemond

manully took out the radmc3dOctree support below
"""

import os, sys, copy
import traceback

# import warnings

try:
    import numpy as np
    from scipy.interpolate import interp1d
    import subprocess as sp
except ImportError:
    np = None
    interp1d = None
    scipy = None
    sp = None
    print(' Numpy or Scipy or subprocess cannot be imported ')
    print(' To use this python module, you need to install Numpy, Scipy, and subprocess')
    print(traceback.format_exc())


from . import constants as const
from . import model
from . import modelgrid

class radmc3dDustOpac(object):
    """
    Class to handle dust opacities.


    Attributes
    ----------

    wav     : list
                Each element of the list contains an ndarray with the wavelength grid

    freq    : list
                Each element of the list contains an ndarray with the frequency grid

    nwav    : list
                Each element of the list contains an integer with the number of wavelengths

    kabs    : list
                Each element of the list contains an ndarray with the absorption coefficient per unit mass

    ksca    : list
                Each element of the list contains an ndarray with the scattering coefficient per unit mass

    phase_g : list
                Each element of the list contains an ndarray with the hase function

    ext     : list
                Each element of the list contains a string wht the file name extension of the duskappa_ext.Kappa file

    therm   : list
                Each element of the list contains a bool, if it is set to False the dust grains are quantum-heated
                (default: True)

    idust   : lisintt
                Each element of the list contains an integer with the index of the dust species in the dust density
                distribution array

    scatmat : list
                Each element is a boolean indicating whether the dust opacity table includes (True) the full scattering
                matrix or not (False)

    nang    : list
                Each element is a string, containing the number of scattering angles in the scattering matrix if its
                given

    scatang : list
                Each element is a numpy ndarray containing the scattering angles in the scattering matrix if its given

    z11     : list
                Each element is a numpy ndarray containing the (1,1) element of the scattering angles in the scattering
                matrix if its given

    z12     : list
                Each element is a numpy ndarray containing the (1,2) element of the scattering angles in the scattering
                matrix if its given

    z22     : list
                Each element is a numpy ndarray containing the (2,2) element of the scattering angles in the scattering
                matrix if its given

    z33     : list
                Each element is a numpy ndarray containing the (3,3) element of the scattering angles in the scattering
                matrix if its given

    z34     : list
                Each element is a numpy ndarray containing the (3,4) element of the scattering angles in the scattering
                matrix if its given

    z44     : list
                Each element is a numpy ndarray containing the (4,4) element of the scattering angles in the scattering
                matrix if its given

    """

    # --------------------------------------------------------------------------------------------------
    def __init__(self):

        self.wav = []
        self.freq = []
        self.nwav = []
        self.nfreq = []
        self.kabs = []
        self.ksca = []
        self.phase_g = []
        self.ext = []
        self.idust = []
        self.therm = []
        self.scatmat = []
        self.z11 = []
        self.z12 = []
        self.z22 = []
        self.z33 = []
        self.z34 = []
        self.z44 = []
        self.scatang = []
        self.nang = []
        self.references = []
        self.materialdensity = []

    def writeOpac(self, fname=None, ext=None, idust=None, scatmat=False):
        """
        Writes dust opacities to file

        Parameters
        ----------
        fname       : str
                      Name of the file to write the dust opacties into

        ext         : str
                      If fname is not specified, the output file name will be generated as dustkappa_EXT.inp or
                      dustkapscatmat_EXT.inp depending on the file format

        idust       : int
                      Dust species index whose opacities should be written to file

        scatmat     : bool
                      If True the full scattering matrix will be written to file on top of the opacities (i.e.
                      the file name should be dustkapscatmat_EXT.inp). If False only the dust opacities and the
                      asymmetry parameter (if present) will be written to file (dustkappa_EXT.inp type files)

        """

        if fname is None:
            if ext is None:
                msg = 'Neither fname nor ext is specified. Filename cannot be generated '
                raise ValueError(msg)
            else:
                if idust is None:
                    msg = 'idust is not specified. If output file name should be generated both ext and idust should ' \
                          'be set'
                    raise ValueError(msg)
                else:
                    if scatmat == True:
                        fname = 'dustkapscatmat_' + ext + '.inp'
                    else:
                        fname = 'dustkappa_' + ext + '.inp'

        with open(fname, 'w') as wfile:
            if scatmat == True:
                wfile.write('1\n')  # Format number
                wfile.write('%d\n' % self.nwav[idust])
                wfile.write('%d\n' % self.nang[idust])
                wfile.write('\n')
                for i in range(self.nwav[idust]):
                    wfile.write('%16.9e %16.9e %16.9e %16.9e\n' % (self.wav[idust][i],
                                                                   self.kabs[idust][i],
                                                                   self.ksca[idust][i],
                                                                   self.phase_g[idust][i]))
                wfile.write('\n')
                for j in range(self.nang[idust]):
                    wfile.write('%16.9e\n' % (self.scatang[idust][j]))
                wfile.write('\n')
                for i in range(self.nwav[idust]):
                    for j in range(self.nang[idust]):
                        wfile.write('%16.9e %16.9e %16.9e %16.9e %16.9e %16.9e\n' % (self.z11[idust][i, j],
                                                                                     self.z12[idust][i, j],
                                                                                     self.z22[idust][i, j],
                                                                                     self.z33[idust][i, j],
                                                                                     self.z34[idust][i, j],
                                                                                     self.z44[idust][i, j]))
                wfile.write('\n')
            else:
                if self.ksca[idust].mean() != -999.:
                    if self.phase_g[idust].mean() != -999.:
                        wfile.write('3\n')  # Format number
                    else:
                        wfile.write('2\n')  # Format number
                else:
                    wfile.write('1\n')  # Format number

                wfile.write('%d\n' % self.nwav[idust]) # Nr of wavelengths

                if self.ksca[idust].mean() != -999.:
                    if self.phase_g[idust].mean() != -999.:
                        for i in range(self.nwav[idust]):
                            wfile.write('%16.9e %16.9e %16.9e %16.9e\n' % (self.wav[idust][i],
                                                                           self.kabs[idust][i],
                                                                           self.ksca[idust][i],
                                                                           self.phase_g[idust][i]))
                    else:
                        for i in range(self.nwav[idust]):
                            wfile.write('%16.9e %16.9e %16.9e\n' % (self.wav[idust][i], self.kabs[idust][i],
                                                                           self.ksca[idust][i]))
                else:
                    for i in range(self.nwav[idust]):
                        wfile.write('%16.9e %16.9e \n' % (self.wav[idust][i], self.kabs[idust][i]))

                wfile.write('\n')


    def readOpac(self, ext=None, idust=None, scatmat=None, old=False):
        """Reads the dust opacity files.

        Parameters
        ----------

        ext  : list
                File name extension (file names should look like 'dustkappa_ext.inp')

        idust: list
                Indices of the dust species in the master opacity file (dustopac.inp') - starts at 0

        scatmat: list
                If specified, its elements should be booleans indicating whether the opacity file
                contains also the full scattering matrix (True) or only dust opacities (False)

        old   : bool, optional
                If set to True the file format of the previous, 2D version of radmc will be used
        """

        # Check the input keywords and if single strings are given convert them to lists
        # This assumes, though, that there is a single dust opacity file or dust species, though!!
        if ext is None:
            if idust is None:
                msg = 'Unknown ext and idust. File name extension must be given to be able to read the opacity ' \
                      'from file.'
                raise ValueError(msg)
            else:
                if isinstance(idust, int):
                    idust = [idust]
        else:
            if isinstance(ext, str):
                ext = [ext]

            if (len(ext) == 1) & (ext[0] != ''):
                if idust is not None:
                    msg = 'Either idust or ext should be specified, but not both'
                    raise ValueError(msg)

        if scatmat is None:
            # If the scatmat keyword is not given (i.e. if it is None) then assume that
            # it is False for all dust species
            scatmat = []
            if idust is None:
                for i in range(len(ext)):
                    scatmat.append(False)

            else:
                for i in range(len(idust)):
                    scatmat.append(False)
        else:
            if isinstance(scatmat, bool):
                scatmat = [scatmat]

        for i in range(len(scatmat)):
            self.scatmat.append(scatmat[i])

        # Find the file name extensions in the master opacity file if idust is specified instead of ext
        if idust:
            # Read the master dust opacity file to get the dust indices and dustkappa file name extensions
            mopac = self.readMasterOpac()

            ext = []
            for ispec in idust:
                if (ispec + 1) > len(mopac['ext']):
                    msg = 'No dust species found at index ' + ("%d" % ispec)
                    raise ValueError(msg)
                else:
                    ext.append(mopac['ext'][ispec])

        # If only the extension is specified look for the master opacity file and find the index of this dust species
        #  or set the index to -1 if no such dust species is present in the master opacity file
        else:
            # # Read the master dust opacity file to get the dust indices and dustkappa file name extensions
            idust = [i for i in range(len(ext))]

        # Now read all dust opacities
        for i in range(len(ext)):
            if scatmat[i]:
                fname = 'dustkapscatmat_' + ext[i] + '.inp'
                print('Reading ' + fname)

                references = ""
                glue = ""
                rhomat = None
                with open(fname, 'r') as rfile:

                    # Check the file format (skipping comments)
                    iformat_str = rfile.readline()
                    while iformat_str[0]=='#':
                        if(iformat_str[2:12]=='@reference'):
                            ref = iformat_str[12:].strip()
                            if(ref[0]=='='): ref=ref[1:]
                            ref=ref.strip()
                            references = references+glue+ref
                            glue='\n'
                        elif(iformat_str[2:10]=='@density'):
                            rhomat = iformat_str[10:].strip()
                            if(rhomat[0]=='='): rhomat=rhomat[1:]
                            rhomat=rhomat.strip()
                            rhomat=rhomat.split(' ')
                            rhomat=float(rhomat[0])
                        iformat_str = rfile.readline()
                    iformat = int(iformat_str)
                    if iformat != 1:
                        msg = 'Format number of the file dustkapscatmat_' + ext[i] + '.inp (iformat=' + ("%d" % iformat) + ') is unkown'
                        raise ValueError(msg)

                    # Now read the rest of the file
                    data = np.fromfile(rfile, count=-1, sep=" ", dtype=np.float64)
                    hdr  = np.array(data[:2], dtype=np.int_)
                    nlam = hdr[0]
                    nang = hdr[1]
                    data = data[2:]

                self.nwav.append(nlam)
                self.nfreq.append(nlam)
                self.nang.append(nang)
                self.ext.append(ext[i])
                self.idust.append(idust[i])

                self.references.append(references)
                self.materialdensity.append(rhomat)

                # Get the opacities
                data_opac = np.reshape(data[:nlam*4], [nlam, 4])
                data = data[nlam*4:]
                self.wav.append(data_opac[:, 0])
                self.freq.append(const.cc / data_opac[:, 0] * 1e4)
                self.kabs.append(data_opac[:, 1])
                self.ksca.append(data_opac[:, 2])
                self.phase_g.append(data_opac[:, 3])

                # Get the angular grid
                self.scatang.append(data[:nang])
                data = data[nang:]

                # Now get the scattering matrix
                data = np.reshape(data, [nlam, nang, 6])
                self.z11.append(data[:, :, 0])
                self.z12.append(data[:, :, 1])
                self.z22.append(data[:, :, 2])
                self.z33.append(data[:, :, 3])
                self.z34.append(data[:, :, 4])
                self.z44.append(data[:, :, 5])

            else:
                if not old:
                    fname = 'dustkappa_' + ext[i] + '.inp'

                    print('Reading '+fname)

                    references = ""
                    glue = ""
                    rhomat = None
                    with open(fname, 'r') as rfile:

                        # Check the file format (skipping comments)
                        iformat_str = rfile.readline()
                        while iformat_str[0]=='#':
                            if(iformat_str[2:12]=='@reference'):
                                ref = iformat_str[12:].strip()
                                if(ref[0]=='='): ref=ref[1:]
                                ref=ref.strip()
                                references = references+glue+ref
                                glue='\n'
                            elif(iformat_str[2:10]=='@density'):
                                rhomat = iformat_str[10:].strip()
                                if(rhomat[0]=='='): rhomat=rhomat[1:]
                                rhomat=rhomat.strip()
                                rhomat=rhomat.split(' ')
                                rhomat=float(rhomat[0])
                            iformat_str = rfile.readline()
                        iformat = int(iformat_str)
                        if (iformat < 1) | (iformat > 3):
                            msg = 'Unknown file format in the dust opacity file ' + fname
                            raise ValueError(msg)

                        # Now read the rest of the file
                        data = np.fromfile(rfile, count=-1, sep=" ", dtype=np.float64)
                        hdr  = np.array(data[:1], dtype=np.int_)
                        nlam = hdr[0]
                        data = data[1:]

                    self.ext.append(ext[i])
                    self.idust.append(idust[i])
                    self.nwav.append(nlam)
                    self.nfreq.append(nlam)

                    self.references.append(references)
                    self.materialdensity.append(rhomat)

                    # If only the absorption coefficients are specified
                    if iformat == 1:
                        data = np.reshape(data, [nlam, 2])
                        self.wav.append(data[:, 0])
                        self.freq.append(const.cc / data[:, 0] * 1e4)
                        self.kabs.append(data[:, 1])
                        self.ksca.append([-999.])
                        self.phase_g.append([-999.])

                    # If the absorption and scattering coefficients are specified
                    elif iformat == 2:
                        data = np.reshape(data, [nlam, 3])
                        self.wav.append(data[:, 0])
                        self.freq.append(const.cc / data[:, 0] * 1e4)
                        self.kabs.append(data[:, 1])
                        self.ksca.append(data[:, 2])
                        self.phase_g.append([-999.])

                    # If the absorption and scattering coefficients and also the scattering phase
                    # function are specified
                    elif iformat == 3:
                        data = np.reshape(data, [nlam, 4])
                        self.wav.append(data[:, 0])
                        self.freq.append(const.cc / data[:, 0] * 1e4)
                        self.kabs.append(data[:, 1])
                        self.ksca.append(data[:, 2])
                        self.phase_g.append(data[:, 3])

                else:
                    fname = 'dustopac_' + ext[i] + '.inp'
                    print('Reading '+fname)
                    freq = np.fromfile('frequency.inp', count=-1, sep=" ", dtype=np.float64)
                    nfreq = int(freq[0])
                    freq = freq[1:]
                    self.ext.append(ext[i])
                    self.idust.append(idust[i])

                    data = np.fromfile(fname, count=-1, sep=" ", dtype=np.float64)
                    hdr = np.array(data[:2], dtype=np.int_)
                    data = data[2:]
                    if hdr[0] != nfreq:
                        msg = fname + ' contains a different number of frequencies than frequency.inp'
                        raise ValueError(msg)

                    wav = const.cc / freq * 1e4
                    kabs = data[:nfreq]
                    ksca = data[nfreq:]

                    self.wav.append(wav[::-1])
                    self.freq.append(freq[::-1])
                    self.kabs.append(kabs[::-1])
                    self.ksca.append(ksca[::-1])
                    self.phase_g.append([-1])

        return 0

    @staticmethod
    def readMasterOpac():
        """Reads the master opacity file 'dustopac.inp'.
        It reads the dustkappa filename extensions (dustkappa_ext.inp) corresponding to dust species indices

        Returns
        -------

        Returns a dictionary with the following keys:

            *ext   : list of dustkappa file name extensions

            *therm : a list of integers specifying whether the dust grain is thermal or quantum heated
            (0 - thermal, 1 - quantum heated)
        """

        with open('dustopac.inp', 'r') as rfile:

            # file format
            dum = rfile.readline()
            # nr of dust species
            ndust = int(rfile.readline().split()[0])
            # Comment line
            dum = rfile.readline()

            ext = []
            therm = []
            scatmat = []
            for idust in range(ndust):
                # Check if we have dust opacities also for the full scattering matrix
                dum = rfile.readline().split()
                if int(dum[0]) == 1:
                    scatmat.append(False)
                elif int(dum[0]) == 10:
                    scatmat.append(True)

                # Check if the dust grain is thermal or quantum heated
                dum = int(rfile.readline().split()[0])
                if dum == 0:
                    therm.append(True)
                else:
                    therm.append(False)
                # Dustkappa filename extension
                dum = rfile.readline().split()[0]
                ext.append(dum)
                # Comment line
                dum = rfile.readline()

        return {'ext': ext, 'therm': therm, 'scatmat': scatmat}
