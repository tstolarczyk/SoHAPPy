# -*- coding: utf-8 -*-
"""
Tools for the analysis of the GRB raw data population.
Created on Wed Mar 25 09:42:14 2026

@author: Stolar
"""

import sys
import os
import time
import pickle

import numpy as np
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

from astropy.table import Table, QTable
from astropy.io import fits
import astropy.units as u
from astropy.visualization import quantity_support

from configuration import Configuration


from grb import GammaRayBurst
from niceplot import t_fmt
from utilities import get_idx

# # Transform warnings into errors - useful to find who is guilty !
# # warnings.filterwarnings('error')
# warnings.filterwarnings('ignore')


# #############################################################################
def diagnose_file(file):
    """
    Diagnose GRB fits files.

    Parameters
    ----------
    file : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    hdul = fits.open(file)

    keys_0 = list(hdul[0].header.keys())
    print(" Header keys : ")
    print(keys_0)

    tval = QTable.read(hdul["TIMES (AFTERGLOW)"])
    print(" Time storage :")
    print(tval[0])
    print(tval[-1])
    tab_key = "Energies (afterglow)"

    col_key = Table.read(hdul[tab_key]).colnames[0]
    Eval = Table.read(hdul[tab_key])[col_key].quantity
    print(" Energie storage :")
    print(Eval[0])


# ##-----------------------------------------------------------------------
def time_indices(grb):
    """Compute the time indices from the flux derivatives versus time."""
    # Move time to a matrix
    tvals = (np.array([grb.tval.value]*len(grb.Eval)).T)

    dlogf = (np.log10(grb.fluxval[1:, :].value)
             - np.log10(grb.fluxval[:-1, :].value))
    dlogt = np.log10(tvals[1:, :]) - np.log10(tvals[:-1, :])
    grb.alpha = dlogf / dlogt

    return grb


# ##------------------------------------------------------------------------
def mean_alpha(grb, debug=False):
    """Mean alpha value in the slected time interval."""
    if grb.idt2 <= grb.idt1:
        print(" mean_alpha : check array indices")
    grb.alpha_mean = np.mean(grb.alpha[grb.idt1 + 1:grb.idt2])
    grb.alpha_std = np.std(grb.alpha[grb.idt1 + 1:grb.idt2])
    if debug:
        print(f" Mean alpha value = {grb.alpha_mean:5.2f} +- "
              f"{grb.alpha_std:5.2f}")


# ##-----------------------------------------------------------------------
def spectral_indices(grb):
    """Compute the spectral indices from the derivatives versus energy."""
    # Move time to a matrix
    Evals = (np.array([grb.Eval[:].value]*(len(grb.tval)-1)))

    dlogf = (np.log10(grb.fluxval[1:, 1:].value)
             - np.log10(grb.fluxval[1:, :-1].value))
    dlogE = np.log10(Evals[:, 1:]) - np.log10(Evals[:, :-1])

    grb.gamma = dlogf / dlogE

    return grb


# ##------------------------------------------------------------------------
def mean_gamma(grb, debug=False):
    """Mean gamma value in the slected intervals."""
    # Mean gamma value in the slected time inteval
    gamma_mean = np.mean(grb.gamma[grb.idE1 + 1:grb.idE2])
    gamma_std = np.std(grb.gamma[grb.idE1 + 1:grb.idE2])

    if debug:
        print(f" Mean gamma value = {gamma_mean:5.2f} +- {gamma_std:5.2f}")

    return gamma_mean, gamma_std


# ##------------------------------------------------------------------------
def flux_peaks(grb):
    """Get maximal flux positions in time and energies on original data."""
    if grb.gamma is None:
        print("Flux peaks cannot be computed before gammas are computed")
        return

    # Maximal flux time in each E bin
    grb.tpeaks_E = grb.tval[np.argmax(grb.fluxval, axis=0)]
    grb.Fmax_tpeaks_E = np.max(grb.fluxval, axis=0)
    # Maximal flux energy in each time bin
    grb.Epeaks_t = grb.Eval[np.argmax(grb.fluxval, axis=1)]
    grb.Fmax_Epeaks_t = np.max(grb.fluxval, axis=1)

    # Find dip in E distribution from gamma changes
    # gamma_min = np.min(grb.gamma, axis=1)
    grb.Edips_t = grb.Eval[np.argmin(grb.gamma, axis=1) + 1]
    fmin = [
        grb.fluxval[itime, np.where(E == grb.Eval)].value
        for itime, E in enumerate(grb.Edips_t)
        ]
    grb.Fmin_Edips_t = np.array(fmin).flatten()*grb.fluxval.unit

    return grb


# ##-----------------------------------------------------------------------
# def FluxPeakTime(grb, Eref, debug=True):
#     """
#     Get the maximal flux in time at the reference energy.

#     Parameters
#     ----------
#     Eref : Astropy Quantity, optional
#         Reference energy. The default is 100*u.GeV.

#     Returns
#     -------
#     idmax : integer
#         Time index of the maximal flux.
#     idxref : integer
#         Energy index of teh reference energy.

#     """
#     # Get energy closest to Eref
#     idxref = np.abs(grb.Eval.to(Eref.unit).value - Eref.value).argmin()
#     if debug:
#         print(32*"-")
#         print(f" Closest energy ({Eref:}) : idx={idxref:}, "
#               f"E={grb.Eval[idxref]:5.2f}")
#     # Loop over the stored flux

#     flx_max = []
#     t_flx_max = []
#     for item, flx in enumerate(grb.fluxes):
#         # Obtain time spectrum for that energy
#         fluxref = flx[:, idxref]

#         # Get the index of maximal flux
#         idmax = fluxref.argmax()  # Get time index of max value

#         if debug:
#             print(f" Maximal flux {item:5d}: {fluxref[idmax]:5.2e} "
#                   f"@index {idmax:2d} tmax={grb.tval[idmax]:5.2f}")

#         flx_max.append(fluxref[idmax].value)
#         t_flx_max.append(grb.tval[idmax].value)

#     grb.flux_max = np.array(flx_max)*fluxref.unit
#     grb.t_flux_max = np.array(t_flx_max)*grb.tval.unit


# ##------------------------------------------------------------------------
def energy_and_time_2d(grb, ax=None):
    """
    Two-dimensionnal plot of flux versus energy and time.

    Returns
    -------
    None.

    """
    if ax is None:
        fig, (ax) = plt.subplots(nrows=1, ncols=1, figsize=(8, 6))
    else:
        fig = plt.gcf()

    with quantity_support():

        h = ax.contourf(grb.tval[grb.idt1:grb.idt2],
                        grb.Eval[grb.idE1:grb.idE2],
                        np.log10(grb.fluxval.value[grb.idt1:grb.idt2,
                                                   grb.idE1:grb.idE2].T)
                        )
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("E (GeV)")

        title = f"GRB {grb.filename.stem:} - " \
                f"{grb.Eval[grb.idE1]:4.1f} to " \
                f"{grb.Eval[grb.idE2]:4.1f} - " \
                f"{t_fmt(grb.tval[grb.idt1]):4.1f} to " \
                f"{t_fmt(grb.tval[grb.idt2]):4.1f}"
        ax.set_title(title)

        cbar = fig.colorbar(h, ax=ax)
        cbar.set_label(r"$log\phi$ "+str((grb.fluxval[0][0]).unit),
                       rotation=270, labelpad=15)

    plt.tight_layout()

    return ax


# ##------------------------------------------------------------------------
def plot_alpha(grb, ax=None):
    """Plot the alpha dsitribtuon versus t and E in the ranges."""
    if ax is None:
        fig, (ax) = plt.subplots(nrows=1, ncols=1, figsize=(8, 6))
    else:
        fig = plt.gcf()

    h = ax.contourf(grb.tval[grb.idt1:grb.idt2],
                    grb.Eval[grb.idE1:grb.idE2],
                    grb.alpha[grb.idt1:grb.idt2,
                              grb.idE1:grb.idE2].T)

    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("E (GeV)")
    title = f"GRB {grb.filename.stem:} - " \
            f"{grb.Eval[grb.idE1]:4.1f} to " \
            f"{grb.Eval[grb.idE2]:4.1f} - " \
            f"{t_fmt(grb.tval[grb.idt1]):4.1f} to " \
            f"{t_fmt(grb.tval[grb.idt2]):4.1f}"

    ax.set_title(title)
    cbar = fig.colorbar(h, ax=ax)
    cbar.set_label(r"Temporal index $\alpha$", rotation=270, labelpad=15)
    plt.tight_layout()

    return ax


# ##------------------------------------------------------------------------
def plot_gamma(grb, ax=None):
    """Plot the gamma dsitribtuon versus t and E in the ranges."""
    if ax is None:
        fig, (ax) = plt.subplots(nrows=1, ncols=1, figsize=(8, 6))
    else:
        fig = plt.gcf()

    h = ax.contourf(grb.tval[grb.idt1:grb.idt2],
                    grb.Eval[grb.idE1:grb.idE2],
                    grb.gamma[grb.idt1:grb.idt2,
                              grb.idE1:grb.idE2].T)

    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("E (GeV)")
    title = f"GRB {grb.filename.stem:} - " \
            f"{grb.Eval[grb.idE1]:4.1f} to " \
            f"{grb.Eval[grb.idE2]:4.1f} - " \
            f"{t_fmt(grb.tval[grb.idt1]):4.1f} to " \
            f"{t_fmt(grb.tval[grb.idt2]):4.1f}"

    ax.set_title(title)
    cbar = fig.colorbar(h, ax=ax)
    cbar.set_label(r"Spectral index $\gamma$", rotation=270, labelpad=15)
    plt.tight_layout()

    return ax


# ##------------------------------------------------------------------------
def plot_flux_peak_times(grb, ax=None):
    """."""
    if ax is None:
        fig, ax = plt.subplots(figsize=(12, 5))

    # Flux peak time for consecutives energies
    with quantity_support():
        for ienergy in range(len(grb.Eval)):
            ax.plot(grb.tval, grb.fluxval[:, ienergy], marker=".")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.plot(grb.tpeaks_E, grb.Fmax_tpeaks_E,
                    marker="o", mfc="none", mec="black", ls="")
    return ax


# ##------------------------------------------------------------------------
def plot_flux_peak_energies(grb, ax=None):
    """."""
    if ax is None:
        fig, ax = plt.subplots(figsize=(12, 5))

    cmap = mpl.colormaps['rainbow'].reversed()
    colors = cmap(np.linspace(0, 1, len(grb.tval)))
    with quantity_support():
        for itime, col in enumerate(colors):
            ax.plot(grb.Eval, (grb.Eval**2)*grb.fluxval[itime, :], color=col,
                    marker=".", alpha=0.5)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.plot(grb.Epeaks_t, (grb.Epeaks_t**2)*grb.Fmax_Epeaks_t,
                    marker="o", ls="", color="black")
            if itime < len(grb.Edips_t):
                ax.plot(grb.Edips_t[itime],
                        (grb.Edips_t[itime]**2)*grb.Fmin_Edips_t[itime],
                        marker="s", ls="", mfc=col, mec="black")

    return ax


# ##------------------------------------------------------------------------
def set_plot_limits(grb, E1=None, E2=None, t1=None, t2=None, debug=False):
    """
    Set plot limits as indices of the time and energy arrays.

    Parameters
    ----------
    E1 : TYPE, optional
        DESCRIPTION. The default is None.
    E2 : TYPE, optional
        DESCRIPTION. The default is None.
    t1 : TYPE, optional
        DESCRIPTION. The default is None.
    t2 : TYPE, optional
        DESCRIPTION. The default is None.
    debug : TYPE, optional
        DESCRIPTION. The default is False.

    Returns
    -------
    None.

    """
    grb.idt1 = 0 if t1 is None else get_idx(grb.tval, t1)
    grb.idt2 = len(grb.tval)-1 if t2 is None else get_idx(grb.tval, t2)
    grb.idE1 = 0 if E1 is None else get_idx(grb.Eval, E1)
    grb.idE2 = len(grb.Eval)-1 if E2 is None else get_idx(grb.Eval, E2)

    if debug:
        print("Plot limits set to ", grb.idt1, grb.idt2,
              grb.idE1, grb.idE2, grb.filename)
    return


# ##------------------------------------------------------------------------
def animated_spectra(grb,
                     emin=20 * u.GeV,
                     emax=10 * u.TeV,
                     savefig=False,
                     outdir='./out/'):
    """
    Create a gif animation of time slices. To be finalised.

    Parameters
    ----------
    emin : Astropy quantity, optional
        Minimal energy. The default is 0.02 * u.TeV.
    emax : Astropy quantity, optional
        Maximal energy. The default is 10 * u.TeV.
    savefig : Boolean, optional
        If True, save the animation to a file. The default is False.
    outdir : string, optional
        Output folder name. The default is './out/'.

    Returns
    -------
    None.

    """
    sys.exit(" animated_spectra to be sorted out - but should work !")

    from matplotlib.animation import FuncAnimation

    def get_model(i):
        return grb.models[i].spectral_model

    # Initialise plot
    fig_kw = {"num": grb.id + '_models'}
    fig, ax = plt.subplots(**fig_kw)

    model_init = get_model(0)

    fmin, fmax = model_init(energy=emax), model_init(energy=emin)

    x = np.linspace(emin.value, emax.value, 100) * u.TeV
    y = model_init(energy=x)

    ax.set(xlim=(emin.value, emax.value), ylim=(fmin.value, fmax.value))
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Energy [TeV]')
    ax.set_ylabel('Flux [1 / (cm2 s TeV)]')
    ax.set_ylim([1.e-20, 1.e-6])
    ax.grid(which='both')
    line = ax.plot(x, y, color='k', lw=2)[0]

    # ## --------------------------------------------------
    def animate(i):
        model = get_model(i)
        y = model(energy=x)
        line.set_ydata(y)
        ax.set_title(f'{grb.id:} ; '
                     f'z={grb.z:.2f}; dt={grb.tval[i].value:6.2f} s')
    # ## --------------------------------------------------

    anim = FuncAnimation(fig, animate, interval=500,
                         frames=len(grb.tval))
    if savefig is True:
        if not os.path.exists(outdir):
            os.makedirs(outdir)
        filename = Path(outdir, grb.id + '_animate.gif')
        anim.save(str(filename), writer='ffmpeg')
        # anim.save(filename, writer='imagemagick')
    else:
        plt.draw()


# ##------------------------------------------------------------------------
def update(grb, plot=False):
    """."""
    # GRB190114C MAGIC-like
    set_plot_limits(grb, t1=62*u.s, t2=2400*u.s, E1=300*u.GeV, E2=1000*u.GeV)
    # set_plot_limits(grb, t1=1*u.h, t2=2*u.d, E1=300*u.GeV, E2=1000*u.GeV)

    time_indices(grb)
    mean_alpha(grb)
    spectral_indices(grb)
    mean_gamma(grb)
    flux_peaks(grb)

    if plot:
        fig, (ax1, ax2, ax3) = plt.subplots(nrows=1, ncols=3, figsize=(20, 5))
        energy_and_time_2d(grb, ax=ax1)
        plot_alpha(grb, ax=ax2)
        plot_gamma(grb, ax=ax3)
        plt.tight_layout()

        # Plot the flux peaks
        plot_flux_peak_times(grb)
        plot_flux_peak_energies(grb)


# ##------------------------------------------------------------------------
def dump_to_file(data, filename):
    """Dump data to disk."""
    with open(filename, "wb") as outfile:
        pickle.dump(data, outfile)
        print(" Data are dumped to ", filename)


# ##------------------------------------------------------------------------
def read_from_disk(filename):
    """Read class instance from disk."""
    with open(Path(filename), "rb") as f:
        data = pickle.load(f)
    return data

# class Fluxes():
#     """Blabla."""

#     # ##-----------------------------------------------------------------------
#     def __init__(self):
#         """Initialize."""
#         self.Eval = None
#         self.tval = None

#         self.ids = None  # GRB identifiers
#         self.fluxes = None
#         self.Fpeaks = None
#         self.alpha = None # Time indices from the time derivative
#         self.gamma = None # Spectral indices from the energy derivative

#     # ##-----------------------------------------------------------------------
#     @classmethod
#     def from_fits(cls, filelist):
#         """
#         Get the times.

#         Parameters
#         ----------
#         filelist : TYPE
#             DESCRIPTION.

#         Returns
#         -------
#         tval : TYPE
#             DESCRIPTION.
#         Eval : TYPE
#             DESCRIPTION.
#         fluxval : TYPE
#             DESCRIPTION.
#         """
#         cls = Fluxes()

#         ngrb = len(filelist)
#         first = True
#         ids = []
#         fluxes = []
#         fpeaks = []

#         for item, fname in enumerate(filelist):

#             # Get GRB identifier
#             gid =''.join(c for c in Path(fname).stem if c.isdigit())
#             ids.append(gid)
#             print(">>>> ", gid)

#             # Read file, header and keys
#             hdul = fits.open(fname)
#             hdr = hdul[0].header
#             keys_0 = list(hdul[0].header.keys())


#             # Get the time and energy bins from the first file only
#             # It assumes that all data files have the same binning
#             if first:

#                 # Assign the flux to the end of the interval
#                 print(" FLUX is associated to the end of the time interval")
#                 tval = QTable.read(hdul["TIMES (AFTERGLOW)"])
#                 # cls.tval = np.array(tval[tval.colnames[0]].value)\
#                 #     * tval[0][0].unit
#                 cls.tval = np.array(tval[tval.colnames[1]].value)\
#                     * tval[1][0].unit

#                 tab_key = "Energies (afterglow)"
#                 col_key = Table.read(hdul[tab_key]).colnames[0]
#                 Eval = Table.read(hdul[tab_key])[col_key].quantity
#                 cls.Eval = np.array(Eval)*Eval[0].unit

#                 print("Processing items :", end=" ")

#                 first = False

#             # It can be long , give news from time to time
#             if (ngrb > 10 and np.mod(item, int(ngrb/50)) == 0) or ngrb <= 10:
#                 print(item, end=' ')

#             # Peak flux - used for seclecting the data
#             if "PHFLUX" in keys_0:
#                 Fpeak = hdr['PHFLUX']*u.Unit("cm-2.s-1")
#             elif "PHFX" in keys_0:
#                 Fpeak = hdr['PHFX']*u.Unit("cm-2.s-1")
#             fpeaks.append(Fpeak.value)

#             # Afterglow flux
#             flux = QTable.read(hdul["SPECTRA (AFTERGLOW)"])
#             flux_unit = u.Unit(flux.meta["UNITS"])
#             if str(flux_unit).find("ph") > -1:
#                 flux_unit = flux_unit/u.Unit("ph")  # Removes ph

#             # Store the flux. Note the transposition
#             itmax = len(tval) - 1
#             jEmax = len(Eval) - 1
#             fluxval = np.zeros((itmax+1, jEmax+1))

#             for i in range(0, itmax+1):
#                 for j in range(0, jEmax+1):
#                     fluxval[i][j] = flux[j][i]
#             fluxes.append(fluxval)

#         cls.fluxes = np.array(fluxes)*flux_unit
#         cls.Fpeaks = np.array(fpeaks)*Fpeak.unit
#         cls.ids = np.array(ids)

#         return cls

#     # ##-----------------------------------------------------------------------
#     def FluxPeakTime(self, Eref, debug=True):
#         """
#         Get the maximal flux in time at the reference energy.

#         Parameters
#         ----------
#         Eref : Astropy Quantity, optional
#             Reference energy. The default is 100*u.GeV.

#         Returns
#         -------
#         idmax : integer
#             Time index of the maximal flux.
#         idxref : integer
#             Energy index of teh reference energy.

#         """
#         # Get energy closest to Eref
#         idxref = np.abs(self.Eval.to(Eref.unit).value - Eref.value).argmin()
#         if debug:
#             print(32*"-")
#             print(f" Closest energy ({Eref:}) : idx={idxref:}, "
#                   f"E={self.Eval[idxref]:5.2f}")
#         # Loop over the stored flux

#         flx_max = []
#         t_flx_max = []
#         for item, flx in enumerate(self.fluxes):
#             # Obtain time spectrum for that energy
#             fluxref = flx[:, idxref]

#             # Get the index of maximal flux
#             idmax = fluxref.argmax()  # Get time index of max value

#             if debug:
#                 print(f" Maximal flux {item:5d}: {fluxref[idmax]:5.2e} "
#                       f"@index {idmax:2d} tmax={self.tval[idmax]:5.2f}")

#             flx_max.append(fluxref[idmax].value)
#             t_flx_max.append(self.tval[idmax].value)

#         self.flux_max = np.array(flx_max)*fluxref.unit
#         self.t_flux_max = np.array(t_flx_max)*self.tval.unit




#     # ##-----------------------------------------------------------------------
#     @staticmethod


# ###############################################################################
# if __name__ == "__main__":

#     sys.path.append("../../")

#     outfilename = "explore_simulation_from_fits.bin"
#     save = True

#     # Bigger texts and labels
#     import seaborn as sns
#     sns.set_context("poster")  # poster, talk, notebook, paper

#     if save is True:
#         # Build a default Configuration to use the sourc_ids function
#         sys.argv = ["", "-c", "../../data/config_ref.yaml", "-f", "1"]
#         cf = Configuration.command_line()

#         cf.ifirst = 1
#         cf.nsrc = 10

#         filelist = cf.source_ids(os.environ["HAPPY_IN"])
#         flxs = Fluxes.from_fits(filelist)

#         print(" Constant number of bins: ")
#         print("   Energies : ", len(flxs.Eval))
#         print("   Times    : ", len(flxs.tval))
#         flxs.dump_to_file(outfilename)

#     else:
#         flxs = Fluxes.read_from_disk(outfilename)

#     # Plot Fpeak distribution
#     with quantity_support():
#         fig, ax = plt.subplots()
#         ax.hist(np.log10(flxs.Fpeaks.value))
#         ax.set_xlabel("log 10 Fpeak (" + str(flxs.Fpeaks[0].unit) + ")")

#     # Get Maximal flux time and plot
#     bins = np.logspace(0, 5, 50)
#     energies = [50*u.GeV, 100*u.GeV, 500*u.GeV]
#     fig, axes = plt.subplots(nrows=1, ncols=len(energies),
#                              figsize=(len(energies)*10, 10), sharey=True)

#     axes[0].set_ylabel("Counts")
#     for Eref, ax in zip(energies, axes):
#         flxs.FluxPeakTime(Eref=Eref)
#         with quantity_support():
#             _, bins, _ = ax.hist(flxs.t_flux_max, bins=bins,
#                                  label=MyLabel(flxs.t_flux_max,
#                                                label=str(Eref)))

#             mask = np.where(flxs.Fpeaks.value >= 1)
#             ax.hist(flxs.t_flux_max[mask], bins=bins, alpha=1.0,
#                     label=MyLabel(flxs.t_flux_max[mask],
#                                   label=r"$F_{peak} > 1$"))

#             ax.set_xlabel(r"$T_{ \phi_{max} }$ ("
#                           + ax.get_xlabel()+")")
#             ax.set_xscale("log")
#             ax.set_yscale("log")
#             ax.legend()
#             ax.grid(axis="both",  ls=":")
#     plt.tight_layout()

#     print("...completed")


# #############################################################################
if __name__ == "__main__":

    # folder = "//Dapdc5/stolar/My Documents/CTAO_Analysis/GRB_paper/SoHAPPy/data/det3s_ISM/"
    folder = "//Dapdc5/stolar/My Documents/CTAO_Analysis/GRB_paper/SoHAPPy/data/det3s_WIND/"
    files_json = [Path(f) for f in os.listdir(folder)]

    # ## Concatenate all files
    first = True
    cf = Configuration.command_line()
    for f in files_json:
        cf.ifirst = Path(folder, f)
        # print(cf.ifirst)
        if first:
            filelist = cf.source_ids(os.environ["HAPPY_IN"])
            first = False
        else:
            files_new = cf.source_ids(os.environ["HAPPY_IN"])
            # print(len(filelist), len(files_new))
            filelist = np.concatenate((filelist, files_new))
        # print(" --> Size = ", len(filelist))

    # grbp.diagnose_file(filelist[0])
    print(" Total number of GRBs = ", len(filelist))

    Fpeakmin = 0

    # Create all GRB population array
    first = True
    debug = False

    Fpeakmin = 0  # 1
    start_pop = time.time()   # Start chronometer

    # Store the GRBs if conditions are fulfilled
    grbs = []
    for item, file in enumerate(filelist):
        if first is True:
            print("Processing items :", end=" ")
            first = False

        grb = GammaRayBurst().from_fits(Path(file), minimal=True, debug=debug)
        # print(f"/{grb.Fpeak.value:4.2f}",end="")

        if grb.Fpeak.value >= Fpeakmin:
            print("#", item, end=' ')
            update(grb)
            grbs.append(grb)

    #     # print(" FOUND")
    #     analyze(grb, plot=False)[0]
    #     alphas.append(grbp.mean_alpha(grb)[0])
    #     tpeaks_E.append(grb.tpeaks_E)
    grbs = np.array(grbs)
    end_pop = time.time()
    elapsed = end_pop - start_pop
    print("\n" + 33*"-*")
    print(f" Duration   = {elapsed:8.2f} (s)")
    print(f"  per GRB   = {elapsed/(item+1):8.2f} (s)")
    print(" Sample size = ", sys.getsizeof(grbs))

    # dump_to_file(grbs, "GRBs_ISM_all.bin")
    dump_to_file(grbs, "GRBs_WIND_all.bin")

    print(" Completed...")
    # grb0 = grbs[0]
    # # print(grb0.alpha)
    # set_plot_limits(grb0)
    # mean_alpha(grb0, debug=True)
