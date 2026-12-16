# -*- coding: utf-8 -*-
import os
import re
import copy
import matplotlib.pyplot as plt
import numpy as np
from .log import PizzaSetup
import glob
from .libpizza import fast_read, scanDir


class PizzaTs(PizzaSetup):
    """
    This python class is used to read and plot the different time series
    written by the code:

       * Kinetic energy: e_kin.TAG
       * Heat transfer: heat.TAG
       * Chemical composition: composition.TAG
       * Power budget: power.TAG
       * Length scales: length_scales.TAG
       * Double diffusion: double_diff.TAG

    Here are a couple of examples of how to use this function.

    >>> # plot the most recent e_kin.TAG file found in the directoy
    >>> PizzaTs(field='e_kin')
    >>>
    >>> # stack **all** the power.TAG file found in the directory
    >>> ts = PizzaTs(field='power', all=True)
    >>> print(ts.time, ts.buoPower) # print time and buoyancy power
    >>>
    >>> # If you only want to read the file ``heat.N0m2z``
    >>> ts = PizzaTs(field='heat', tag='N0m2z', iplot=False)
    """

    def __init__(self, datadir='.', field='e_kin', iplot=True, all=False,
                 tag=None):
        """
        :param datadir: working directory
        :type datadir: str
        :param field: the file you want to plot
        :type field: str
        :param iplot: when set to True, display the plots (default True)
        :type iplot: bool
        :param all: when set to True, the complete time series is reconstructed
                    by stacking all the corresponding files from the working
                    directory (default False)
        :type all: bool
        :param tag: read the time series that exactly corresponds to the
                    specified tag
        :type tag: str
        """
        self.field = field
        pattern = os.path.join(datadir, 'log.*')
        logFiles = scanDir(pattern)

        if tag is not None:
            pattern = os.path.join(datadir, f'{self.field}.{tag}')
            files = scanDir(pattern)

            #  Either the log.tag directly exists and the setup is easy to
            #  obtain
            if os.path.exists(os.path.join(datadir, f'log.{tag}')):
                PizzaSetup.__init__(self, datadir=datadir, quiet=True,
                                    nml=f'log.{tag}')
            #  Or the tag is a bit more complicated and we need to find
            #  the corresponding log file
            else:
                st = os.path.join(datadir, fr'{self.field}\.(.*)')
                mask = re.compile(st)
                if mask.match(files[-1]):
                    ending = mask.search(files[-1]).groups(0)[0]
                    if logFiles.__contains__(os.path.join(
                                             datadir, f'log.{ending}')):
                        PizzaSetup.__init__(self, quiet=True, datadir=datadir,
                                            nml=f'log.{ending}')

            # Concatenate the files that correspond to the tag
            for k, file in enumerate(files):
                filename = file
                data = fast_read(filename)
                if k == 0:
                    tslut = TsLookUpTable(data, self.field)
                else:
                    tslut += TsLookUpTable(data, self.field)

        # If no tag is specified, the most recent is plotted
        elif not all:
            if len(logFiles) != 0:
                PizzaSetup.__init__(self, quiet=True, nml=logFiles[-1])
                name = f'{self.field}.{self.tag}'
                filename = os.path.join(datadir, name)
                data = fast_read(filename)
            else:
                mot = f'{self.field}.*'
                dat = [(os.stat(i).st_mtime, i) for i in glob.glob(mot)]
                dat.sort()
                filename = dat[-1][1]
                data = fast_read(filename)
            tslut = TsLookUpTable(data, self.field)

        # If no tag is specified but all=True, all the directory is plotted
        else:
            if len(logFiles) != 0:
                PizzaSetup.__init__(self, quiet=True, nml=logFiles[-1])
            pattern = os.path.join(datadir, f'{self.field}.*')
            files = scanDir(pattern)
            for k, file in enumerate(files):
                filename = file
                data = fast_read(filename)
                if len(data) > 0: # File is not empty
                    if k == 0:
                        tslut = TsLookUpTable(data, self.field)
                    else:
                        tslut += TsLookUpTable(data, self.field)

        try:
            # Copy look-up table arguments into MagicTs object
            for attr in tslut.__dict__:
                setattr(self, attr, tslut.__dict__[attr])
        except NameError:  # In case ts Look-up table cannot be defined
            print(f'No file corresponding to field "{self.field}" found')

        if iplot:
            self.plot()

    def plot(self):
        """
        Plotting subroutines. Only called if 'iplot=True'
        """
        if self.field == 'e_kin':
            fig, ax = plt.subplots()
            ax.plot(self.time, self.us2, ls='-', label='us**2')
            ax.plot(self.time, self.up2, ls='-', label='up**2')
            ax.plot(self.time, self.up2_axi, ls='--', c='C1',
                    label='up_axi**2')
            ax.plot(self.time, self.ekin, ls='-', c='k')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Ekin (2D)')
            fig.tight_layout()
        elif self.field == 'e_kin_3D':
            fig, ax = plt.subplots()
            ax.plot(self.time, self.us2, ls='-', label='us**2')
            ax.plot(self.time, self.up2, ls='-', label='up**2')
            #ax.plot(self.time, self.uz2, ls='-', c='#aec7e8', label='uz**2')
            ax.plot(self.time, self.up2_axi, ls='--', c='C1',
                    label='up_axi**2')
            ax.plot(self.time, self.ekin, ls='-', c='k')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Ekin (3D)')
            fig.tight_layout()
        elif self.field == 'reynolds':
            fig, ax = plt.subplots()
            ax.plot(self.time, self.rey, label='Re')
            ax.plot(self.time, self.rey_fluct, label='Re fluct')
            ax.plot(self.time, self.rey_zon, label='Re zon')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Reynolds (2D)')
            fig.tight_layout()
        elif self.field == 'reynolds_3D':
            fig, ax = plt.subplots()
            ax.plot(self.time, self.rey, label='Re_3D')
            ax.plot(self.time, self.rey_fluct, label='Re_3D fluct')
            ax.plot(self.time, self.rey_zon, label='Re_3D zon')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Reynolds (3D)')
            fig.tight_layout()
        elif self.field == 'heat':
            fig, ax = plt.subplots()
            ax.plot(self.time, self.topnuss, label='Top Nusselt')
            ax.plot(self.time, self.botnuss, label='Bottom Nusselt')
            ax.plot(self.time, self.volnuss, label='Volume Nusselt')
            if not self.l_non_rot:
                ax.plot(self.time, self.shellnuss, label='Shell Nusselt')
            ax.legend(loc='lower right', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Nusselt number')
            fig.tight_layout()
        elif self.field == 'comp' or self.field == 'composition':
            fig, ax = plt.subplots()
            ax.plot(self.time, self.topsh, label='Top Sherwood')
            ax.plot(self.time, self.botsh, label='Bottom Sherwood')
            ax.plot(self.time, self.volsh, label='Volume Sherwood')
            ax.legend(loc='lower right', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Sherwood number')
            fig.tight_layout()
        elif self.field == 'double_diff':
            fig, ax = plt.subplots()
            if hasattr(self, 'sc'):
                Lewis = self.sc/self.pr
                Rrho = abs(self.ra/self.raxi)*Lewis
                if Rrho < 1.:
                    ax.plot(self.time, 1./self.flux_ratio, label=r'$\gamma^{-1}$')
                    ax.plot(self.time, 1./self.density_ratio/Lewis,
                            label=r'$1/R_\rho^*/Le$')
                else:
                    ax.plot(self.time, self.flux_ratio_turb, label=r'$\gamma_{turb}$')
                    ax.plot(self.time, self.density_ratio/Lewis,
                            label=r'$R_\rho^*/Le$')
            ax.legend(loc='best', frameon=False)
            ax.set_ylim(0., 1.)
            ax.set_xlabel('Time')
            ax.set_ylabel('Flux ratio')
            fig.tight_layout()

            fig1, ax1 = plt.subplots()
            Nu = 1.+self.fconv_temp/self.fcond_temp
            Sh = 1.+self.fconv_xi/self.fcond_xi
            ax1.plot(self.time, Nu, label=r'$\mathcal{N}u$')
            ax1.plot(self.time, Sh, label=r'$\mathcal{S}h$')
            ax1.legend(loc='best', frameon=False)
            ax1.set_xlabel('Time')
            ax1.set_ylabel('Fluxes')
            fig1.tight_layout()
        elif self.field == 'power':
            fig, ax = plt.subplots()
            if abs(self.buoPower).max() > 0.:
                ax.plot(self.time, self.buoPower, label='Thermal buoyancy')
            if abs(self.chemPower).max() > 0.:
                ax.plot(self.time, self.chemPower, label='Chemical buoyancy')
            ax.semilogy(self.time, self.viscDiss, label='Viscous diss.')
            if abs(self.ekpump_zon).max() > 0.:
                ax.plot(self.time, self.ekpump_zon,
                        label='Ekman friction of zonal flow')
            if abs(self.ekpump_tot).max() > 0.:
                ax.plot(self.time, self.ekpump_tot, label='Total Ekman friction')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Power (2D)')
            fig.tight_layout()
        elif self.field == 'power_3D':
            fig, ax = plt.subplots()
            if abs(self.buoPower).max() > 0.:
                ax.plot(self.time, self.buoPower, label='Thermal buoyancy')
            if abs(self.chemPower).max() > 0.:
                ax.plot(self.time, self.chemPower, label='Chemical buoyancy')
            ax.plot(self.time, self.viscDiss, label='Viscous diss.')
            if abs(self.ekpump_zon).max() > 0.:
                ax.plot(self.time, self.ekpump_zon,
                        label='Ekman friction of zonal flow')
            if abs(self.ekpump_tot).max() > 0.:
                ax.plot(self.time, self.ekpump_tot, label='Total Ekman friction')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Power (3D)')
            fig.tight_layout()
        elif self.field == 'enst_power':
            fig, ax = plt.subplots()
            if abs(self.enst_power).max() > 0:
                ax.plot(self.time, self.enst_power, label='Thermal buoyancy')
            if abs(self.enst_chem).max() > 0:
                ax.plot(self.time, self.enst_chem, label='Chemical buoyancy')
            if abs(self.enst_pump).max() > 0:
                ax.plot(self.time, self.enst_pump, label='Ekman pumping')
            ax.plot(self.time, self.enst_visc, label='Viscosity')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Enstrophy power (2D)')
            fig.tight_layout()
        elif self.field == 'enst_power_3D':
            fig, ax = plt.subplots()
            if abs(self.enst_power).max() > 0:
                ax.plot(self.time, self.enst_power, label='Thermal buoyancy')
            if abs(self.enst_chem).max() > 0:
                ax.plot(self.time, self.enst_chem, label='Chemical buoyancy')
            if abs(self.enst_pump).max() > 0:
                ax.plot(self.time, self.enst_pump, label='Ekman pumping')
            ax.plot(self.time, self.enst_visc, label='Viscosity')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Enstrophy power (3D)')
            fig.tight_layout()
        elif self.field == 'phase':
            fig, ax = plt.subplots()
            ax1 = ax.twinx()
            ax.plot(self.time, self.rmelt_mean, label='r melt')
            ax1.plot(self.time, self.tmelt_mean, label='T melt', color='C1')
            ax.set_xlabel('Time')
            ax.set_ylabel('r melt')
            ax1.set_ylabel('T(r melt)')
            fig.tight_layout()

            fig, ax = plt.subplots()
            ax.semilogy(self.time, self.ekinS/self.ekinL)
            ax.set_xlabel('Time')
            ax.set_ylabel('Relative energy fraction in solidus')
            fig.tight_layout()
        elif self.field == 'length_scales':
            fig, ax = plt.subplots()
            ax.semilogy(self.time, self.lus_peak, label='Peak $u_s^2$')
            ax.semilogy(self.time, self.lint, label='Integral')
            ax.semilogy(self.time, self.ldiss, label='Dissipation')

            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Length scales')
            fig.tight_layout()
        elif self.field == 'corr':
            fig, ax = plt.subplots()
            ax.plot(self.time, self.corr)
            ax.set_xlabel('Time')
            ax.set_ylabel('Correlation')
            fig.tight_layout()
        elif self.field == 'vphi_power':
            fig, ax = plt.subplots()
            ax.plot(self.time, self.rey_stress, label='Reynolds stress')
            ax.plot(self.time, -self.pump, label='Ekman pumping')
            ax.plot(self.time, -self.visc, label='viscosity')
            ax.legend(loc='best', frameon=False)
            ax.set_xlabel('Time')
            ax.set_ylabel('Power (zonal flows)')
            fig.tight_layout()
        elif self.field == 'timestep':
            fig, ax = plt.subplots()
            ax.step(self.time, self.dt)
            ax.set_yscale('log')
            ax.set_xlabel('Time')
            ax.set_ylabel('Time step size')
            fig.tight_layout()


class TsLookUpTable:
    """
    The purpose of this class is to create a lookup table between the numpy
    array that comes from the reading of the time series and the corresponding
    column.
    """

    def __init__(self, data, field):
        """
        :param data: numpy array that contains the data
        :type data: numpy.ndarray
        :param field: name of the field (i.e. 'eKinR', 'eMagR', 'powerR', ...)
        :type field: str
        """

        self.field = field

        if self.field == 'e_kin':
            self.time = data[:, 0]
            self.us2 = data[:, 1]
            self.up2 = data[:, 2]
            self.up2_axi = data[:, 3]
            self.ekin = self.us2+self.up2
        elif self.field == 'e_kin_3D':
            self.time = data[:, 0]
            self.us2 = data[:, 1]
            self.up2 = data[:, 2]
            self.uz2 = data[:, 3]
            self.up2_axi = data[:, 4]
            self.ekin = self.us2+self.up2+self.uz2
        elif self.field == 'timestep':
            self.time = data[:, 0]
            self.dt = data[:, 1]
        elif self.field == 'heat':
            self.time = data[:, 0]
            self.topnuss = data[:, 1]
            self.botnuss = data[:, 2]
            self.volnuss = data[:, 3]
            self.shellnuss = data[:, 4]
            self.toptemp = data[:, 5]
            self.bottemp = data[:, 6]
            self.beta_t = data[:, 7]
        elif self.field == 'comp' or self.field == 'composition':
            self.time = data[:, 0]
            self.topsh = data[:, 1]
            self.botsh = data[:, 2]
            self.volsh = data[:, 3]
            self.topxi = data[:, 4]
            self.botxi = data[:, 5]
            self.beta_xi = data[:, 6]
        elif self.field == 'reynolds' or self.field == 'reynolds_3D':
            self.time = data[:, 0]
            self.rey = data[:, 1]
            self.rey_zon = data[:, 2]
            self.rey_fluct = data[:, 3]
        elif self.field == 'phase':
            self.time = data[:, 0]
            self.rmelt_mean = data[:, 1]
            self.tmelt_mean = data[:, 2]
            self.rmelt_min = data[:, 3]
            self.rmelt_max = data[:, 4]
            self.volS = data[:, 5]
            self.ekinS = data[:, 6]
            self.ekinL = data[:, 7]
            self.phase_min = data[:, 8]
            self.phase_max = data[:, 9]
        elif self.field == 'double_diff':
            self.time = data[:, 0]
            self.density_ratio = data[:, 1]
            self.flux_ratio = data[:, 2]
            self.flux_ratio_turb = data[:, 3]
            self.fcond_temp = data[:, 4]
            self.fconv_temp = data[:, 5]
            self.fcond_xi = data[:, 6]
            self.fconv_xi = data[:, 7]
            self.ftot_temp = self.fcond_temp+self.fconv_temp
            self.ftot_xi = self.fcond_xi+self.fconv_xi
        elif self.field == 'power':
            self.time = data[:, 0]
            self.buoPower = data[:, 1]
            if data.shape[-1] == 6:
                self.chemPower = data[:, 2]
                self.viscDiss = data[:, 3]
                self.ekpump_zon = data[:, 4]
                self.ekpump_tot = data[:, 5]
            elif data.shape[-1] == 4:
                self.chemPower = data[:, 2]
                self.viscDiss = data[:, 3]
                self.ekpump_zon = np.zeros_like(self.time)
                self.ekpump_tot = np.zeros_like(self.time)
            else:
                self.chemPower = np.zeros_like(self.time)
                self.viscDiss = data[:, 2]
                self.ekpump_zon = np.zeros_like(self.time)
                self.ekpump_tot = np.zeros_like(self.time)
        elif self.field == 'power_3D':
            self.time = data[:, 0]
            self.buoPower = data[:, 1]
            if data.shape[-1] == 6:
                self.chemPower = data[:, 2]
                self.viscDiss = data[:, 3]
                self.ekpump_zon = data[:, 4]
                self.ekpump_tot = data[:, 5]
            elif data.shape[-1] == 5:
                self.chemPower = data[:, 2]
                self.viscDiss = data[:, 3]
                self.ekpump_zon = data[:, 4]
                self.ekpump_tot = np.zeros_like(self.time)
            else:
                self.chemPower = np.zeros_like(self.time)
                self.viscDiss = data[:, 2]
                self.ekpump_zon = data[:, 3]
                self.ekpump_tot = np.zeros_like(self.time)
        elif self.field == 'length_scales':
            self.time = data[:, 0]
            self.lus_peak = data[:, 1]
            self.lekin_peak = data[:, 2]
            self.lvort_peak = data[:, 3]
            self.lint = data[:, 4]
            self.ldiss = data[:, 5]
        elif self.field == 'corr':
            self.time = data[:, 0]
            self.rey_tens = data[:, 1]
            self.corr = data[:, 2]
        elif self.field == 'vphi_power':
            self.time = data[:, 0]
            self.up2_axi = data[:, 1]
            self.dup2dt = data[:, 2]
            self.rey_stress = data[:, 3]
            self.pump = data[:, 4]
            self.visc = data[:, 5]
        elif self.field == 'enst_power':
            self.time = data[:, 0]
            self.enst_power = data[:, 1]
            self.enst_chem = data[:, 2]
            self.enst_pump = data[:, 3]
            self.enst_visc = data[:, 4]
        elif self.field == 'enst_power_3D':
            self.time = data[:, 0]
            self.enst_power = data[:, 1]
            self.enst_chem = data[:, 2]
            self.enst_pump = data[:, 3]
            self.enst_visc = data[:, 4]

    def __add__(self, new):
        """
        This method allows to sum two look up tables together. This is python
        built-in method.
        """

        out = copy.deepcopy(new)
        timeOld = self.time[-1]
        timeNew = new.time[0]

        for attr in new.__dict__.keys():
            if attr == 'coeffs':
                out.__dict__[attr] = np.vstack((self.__dict__[attr],
                                                out.__dict__[attr][1:, :]))
            elif attr != 'field':
                if attr in self.__dict__.keys():  # If the argument already existed
                    if timeOld != timeNew:
                            out.__dict__[attr] = np.hstack((self.__dict__[attr],
                                                            out.__dict__[attr]))
                    else: # Same time
                        out.__dict__[attr] = np.hstack((self.__dict__[attr],
                                                        out.__dict__[attr][1:]))

        return out
