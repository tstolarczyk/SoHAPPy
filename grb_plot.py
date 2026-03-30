"""
Contains the classes and tools to handle a GRB object.

This object is a collection of lightcurve bins for each of which is given an
energy spectrum, an explosion (trigger) time and physical characteristics.

Created on Tue Jan 22 11:41:34 2019

@author: Stolar
"""

import numpy as np

import matplotlib.pyplot as plt
from matplotlib import cm

import astropy.units as u
from astropy.time import Time
from astropy.coordinates import AltAz
from astropy.visualization import quantity_support

from niceplot import single_legend
from niceprint import t_str

# # Transform warnings into errors - useful to find who is guilty !
# # warnings.filterwarnings('error')
# warnings.filterwarnings('ignore')


# ##-----------------------------------------------------------------------
# ## PLOTS
# ##-----------------------------------------------------------------------
def plot(grb, e_unit="GeV", f_unit="1/ (GeV cm2 s)", pdf=None):
    """
    Display a series of plot of the present instance.

    The figures can also be printed to a pdf file.

    Parameters
    ----------
    pdf : PdfPages instance, optional
        pdf output destination. The default is None.

    Returns
    -------
    None.

    """
    fig_ts = plot_time_spectra(grb,
                               e_unit=e_unit,
                               f_unit=f_unit).get_figure()
    fig_es = plot_energy_spectra(grb,
                                 e_unit=e_unit,
                                 f_unit=f_unit).get_figure()

    # Visibility might not have been computed yet
    fig_vn = grb.vis["North"].plot(grb) \
        if grb.vis["North"] is not None else None
    fig_vs = grb.vis["South"].plot(grb) \
        if grb.vis["South"] is not None else None

    if pdf is not None:
        pdf.savefig(fig_ts)
        pdf.savefig(fig_es)
        if fig_vn is not None:
            pdf.savefig(fig_vn)
        if fig_vs is not None:
            pdf.savefig(fig_vs)


# ##-----------------------------------------------------------------------
def plot_time_spectra(grb,
                      n_E_2disp=6,
                      t_min=0*u.s,
                      t_max=1*u.yr,
                      e_min=10*u.GeV,
                      e_max=10*u.TeV,
                      e_index=2,
                      e_unit="GeV",
                      f_unit="1/ (GeV cm2 s)",
                      f_min=1.e-20*u.Unit("1/ (GeV cm2 s)"),
                      ax=None):
    """
    Plot a series of lightcurves for some energies.

    Parameters
    ----------
    n_E_2disp : integer, optional
        Number of energies to be sampled. The default is 6.
    e_min : Astropy Qauntity, optional
        Minimum energy. The default is 10*u.GeV.
    e_max : Astropy Qauntity, optional
        Maximal energy. The default is 10*u.TeV.
    e_unit : string, optional
        Astropy unit for energies in the plot. The default is GeV.
    f_unit: string, optional
        Astropy units for flux. The default is "1/ (GeV cm2 s)".
    f_min: Astropy Quantity, optional
        Minimal flux to be displayed. The default is
        1.e-20*u.Unit("1/ (GeV cm2 s)")
    ax : Matplotlib Axes, optional
        Current axis. The default is None.

    Returns
    -------
    ax : matplotlib axes
        Current axis.

    """
    if ax is None:
        fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(10, 6))
    else:
        fig = ax.get_figure()

    # Time limits
    t_min = max(t_min, min(grb.tval))
    t_max = min(t_max, max(grb.tval))

    # Compute the mask corresponding to this window
    t_unit = grb.tval[0].unit
    time_mask = ((grb.tval.value >= t_min.to(t_unit).value)
                 & (grb.tval.value <= t_max.to(t_unit).value))
    times = grb.tval

    # Energy sampling - convert units and restricty to available data
    e_min = e_min.to(e_unit)
    e_max = e_max.to(e_unit)
    f_min = f_min.to(f_unit)

    e_min = max(e_min.value, min(grb.Eval).to(e_unit).value)
    e_max = min(e_max.value, max(grb.Eval).to(e_unit).value)
    E = np.logspace(np.log10(e_min), np.log10(e_max),
                    n_E_2disp)*u.Unit(e_unit)

    # ## -----------------------------------
    # ## Compute the partial and total fluxes
    # ## -----------------------------------

    # Afterglow is always here
    # unit     = grb.spec_afterglow[0](100*u.GeV).unit
    flx_glow = np.array([f(E).to(f_unit).value
                         for f in grb.spec_afterglow])
    flx_glow = flx_glow*u.Unit(f_unit)

    if grb.prompt:
        # Prompt
        unit = grb.spec_prompt[0](100*u.GeV).unit
        flx_prompt = np.array([f(E).to(f_unit) for f in grb.spec_prompt])
        flx_prompt = flx_prompt*u.Unit(f_unit)

        # Prompt + afterglow
        glow_before = flx_glow[:(grb.id90+1), :].value
        flx_tot = flx_prompt.value + glow_before
        glow_after = flx_glow[grb.id90+1:, :].value
        flx_tot = np.concatenate((flx_tot, glow_after)) * unit.to(f_unit)
    else:
        flx_tot = flx_glow

    max_flx_tot = np.max(flx_tot[time_mask])  # In the time window

    # Attenuated flux
    unit = grb.models[0].spectral_model(100*u.GeV).unit
    flx_tot_att = np.array([f.spectral_model(E).value
                            for f in grb.models])
    flx_tot_att = flx_tot_att*unit.to(f_unit)

    # ## -----------------------------------
    # ## Plot the various fluxes for the E series
    # ## -----------------------------------

    with quantity_support():

        for i, _ in enumerate(E):
            color = cm.Dark2(i/len(E))  # cm.cool, cm.rainbow...

            ax.plot(times, flx_tot[:, i],
                    color=color, ls="-", alpha=0.8, lw=1, label="Total")

            if grb.prompt:
                ax.plot(times, flx_glow[:, i],
                        color=color, alpha=0.7, ls=":", label="afterglow")

                ax.plot(times[:(grb.id90+1)],
                        flx_prompt[:, i],
                        color=color, ls="--", alpha=0.5, label="prompt")

            ax.plot(times, flx_tot_att[:, i],
                    color=color, ls="-", marker=".",
                    label=str(round(E[i].value)*E[i].unit))

        if grb.prompt:
            ax.axvline(grb.t90, color="grey", ls=":", alpha=0.2)
            ax.text(x=grb.t90, y=1.2*f_min,
                    s="$t_{90}$="+str(round(grb.t90.value,
                                            1)*grb.t90.unit),
                    rotation=0, fontsize=14)
        else:
            if t_min <= 30*u.s <= t_max:
                ax.axvline(30*u.s, color="black", ls="--", alpha=0.5)
                ax.text(x=35*u.s, y=1.25*f_min, s="30 s",
                        rotation=0, fontsize=14)

            if t_min <= 1*u.d <= t_max:
                ax.axvline(1*u.d, color="black", ls="--", alpha=0.5)
                ax.text(x=1.05*u.d, y=1.25*f_min, s="1 d",
                        rotation=0, fontsize=14)

            if t_min <= 2*u.d <= t_max:
                ax.axvline(2*u.d, color="black", ls="--", alpha=0.5)
                ax.text(x=2.05*u.d, y=1.25*f_min, s="2 d",
                        rotation=0, fontsize=14)

        ax.set_ylim(ymin=f_min, ymax=2*max_flx_tot)
        ax.set_xlim(xmin=0.95*t_min, xmax=1.05*t_max)

    ax.set_xlabel("Time (s)")
    title = f"{grb.id:}: {len(grb.Eval):>2d} E points"
    ax.set_title(title, fontsize=12)
    ax.set_yscale("log")
    ax.set_xscale("log")

    ax.grid(which="both", ls="-", color="lightgrey", alpha=0.5)

    single_legend(fig, loc='upper left', fontsize=11,
                  bbox_to_anchor=[1.02, 0.5])

    plt.tight_layout()

    return ax


# ##------------------------------------------------------------------------
def plot_energy_spectra(grb, n_t_2disp=5,
                        e_min=0.005*u.GeV,
                        e_index=2,
                        e_unit="GeV",
                        f_unit="1/ (GeV cm2 s)",
                        f_min=1.e-20*u.Unit("1/ (GeV cm2 s)"),
                        ax=None):
    """
    Energy spectra for various measurement points in time.

    Note: the plot methods handle the labels, should not be overwritten

    Parameters
    ----------
    n_E_2disp : integer, optional
        Number of curves to show in energy spectra. The default is 5.
    e_min : Quantity Energy, optional
        Minimal energy in the plot. The default is 1*u.GeV.
    e_index : integer, optionnal
        Flux is multiplied by Energy to e_index. The default is 2.
    e_unit : string, optional
        Astropy unit for energies in the plot. The default is GeV.
    f_unit: string, optional
        Astropy units for flux. The default is "1/ (GeV cm2 s)".
    f_min: Astropy Quantity, optional
        Minimal flux to be displayed. The default is
        1.e-20*u.Unit("1/ (GeV cm2 s)")
    ax : matplotlib axis, optional
        Figure axis. The default is None.

    Returns
    -------
    ax : matplotlib axes
        Current axis.

    """
    if ax is None:
        _, ax = plt.subplots(nrows=1, ncols=1, figsize=(10, 6))

    # Compute number of spectra to be shown
    nspectra = len(grb.tval) - 1
    if nspectra > n_t_2disp:
        dnt = int(round(nspectra/n_t_2disp))
        tidx = list(range(0, nspectra, dnt))
        # tidx = list(range(0,grb.id90))
        # tidx = [12, 13, 14, 15] + tidx # Typical Prompt times
    else:
        dnt = 1
        tidx = [1]

    # Convert energies and flux
    e_min = e_min.to(e_unit)
    f_min = f_min.to(f_unit)

    # Plot in color some of the energy spectra and the initial data points
    with quantity_support():

        # In the present version, there is only one prompt spectrum
        # up to t90
        if grb.prompt:  # if no prompt id90 =-1
            ax.plot(grb.E_prompt.to(e_unit),
                    (grb.E_prompt**e_index)*grb.flux_prompt,
                    alpha=0.5, ls="--", color="black",
                    label=r"$Prompt \ 0-t_{90}$")

        for i in tidx:
            t = grb.tval[i]
            flux = grb.fluxval[i, :]  # Afterglow

            # Plot the GRB interpolated spectra
            grb.models[i].spectral_model\
                .plot([min(grb.Eval), max(grb.Eval)],
                      ax,
                      energy_power=e_index,
                      # flux_unit = f_unit,
                      label=f"t= {t_str(t):>s}")

            # Plot the initial data points (should fit)
            c = ax.lines[-1].get_color()  # Last color
            ax.plot(grb.Eval,
                    grb.Eval**e_index*flux,
                    ls='--', lw=1., marker=".", alpha=0.5, color=c)

        # Plot the rest faded out
        for i in range(0, nspectra):
            t = grb.tval[i]
            grb.models[i].spectral_model\
                .plot([min(grb.Eval), max(grb.Eval)],
                      ax,
                      energy_power=e_index,
                      # flux_unit = f_unit,
                      alpha=0.2, color="grey", lw=1)

        ax.axvline(10*u.GeV, color="grey", alpha=0.2)
    #       ax.text(x = 10*u.GeV, y=ymin*50, s="10 GeV",
    #                   rotation=270, fontsize=14,va="bottom")
        title = f"{grb.id}: z={grb.z:3.1f} - "\
                f"{grb.eblmodel} EBL -{len(grb.tval):>2d} Flux points"

    if n_t_2disp <= 15:
        ax.legend(fontsize=12)  # Too many t slices
    ax.set_title(title, fontsize=12)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(ymin=(e_min**e_index*f_min).value)
    ax.set_xlim(xmin=max(e_min.to(e_unit).value,
                         grb.Eval[0].to(e_unit).value))

    plt.tight_layout()

    return ax


# ##-----------------------------------------------------------------------
def energy_over_timeslices(grb, ncols=6):
    """
    Plot energy spectra along the time bins.

    The number of Time bin is variable.
    """
    # Compute grid size
    idxmax = len(grb.tval)
    nrows = int(idxmax/ncols)+1
    if idxmax % ncols == 0:
        nrows = nrows-1

    fig, ax = plt.subplots(nrows=nrows, ncols=ncols, figsize=(15, 15),
                           sharex=True,
                           sharey=True)

    for icol in range(0, ncols):
        for irow in range(0, nrows):

            # print(irow,icol,icol+ncols*irow)
            idx = icol+ncols*irow
            a = ax[irow][icol]
            if idx < idxmax:
                a.plot(np.log10(grb.Eval.value),
                       np.log10(grb.fluxval[idx].value),
                       marker='.',
                       markerfacecolor='r',
                       markeredgecolor='r',
                       label=f"t= {grb.tval[idx]:6.2f}")
                a.grid("both")
                a.legend()
            a.set_xlim(-0.5, 4.5)
            a.set_ylim(-22, -4)
            # This has been thought necessary - strange it works without
            # if (irow != nrows-1): a.set_xticklabels([])
            # if (icol != 0):       a.set_yticklabels([])

    fig.add_subplot(111, frameon=False)
    # hide tick and tick label of the big axis
    plt.tick_params(labelcolor='none',
                    top=False, bottom=False,
                    left=False, right=False)
    plt.xlabel("$log(E (GeV))$", size=20)
    plt.ylabel("$log(Flux (Gev^{-1} cm^{-2} s^{-1}) )$", size=20)

    fig.suptitle(grb.id, size=20, y=0.9)
    plt.subplots_adjust(hspace=.001, wspace=0.001)


# ##-----------------------------------------------------------------------
def plot_altitude(grb, times, site=None, ax=None, tshift=0*u.s):
    """
    Plot the altitude of the GRB with a certain time shift.

    Parameters
    ----------
    times : list of Astropy Time
        list of times, defined elsewhere.
    site : string, optional
        A string defining the site. The default is None.
    tshift : Astropy time, optional
        A time shift for the plot. The default is 0*u.s.
    ax : Matplotlib Axes, optional
        Current axis. The default is None.

    Returns
    -------
    ax : Matplotlib Axes
        Current axis.
    """
    ax = plt.gca() if ax is None else ax

    # ## Altitude sampling for plots - absolute time
    altaz = grb.radec.transform_to(AltAz(obstime=Time(times,
                                                      format="mjd"),
                                         location=site))

    # ## Change time reference if requested
    tref = grb.t_trig - tshift
    times = times - tshift  # Change reference

    # ## GRB altitude and minimum
    ax.plot(times.datetime,
            altaz.alt.value,
            color="darkblue", alpha=0.5,
            marker="", label="Altitude")

    # ## Trigger (dot and vertical line)
    alttrig = grb.radec.transform_to(AltAz(obstime=Time(grb.t_trig,
                                                        format="mjd"),
                                           location=site)).alt.value
    ax.plot(tref.datetime, alttrig, label="Trigger",
            marker="o", markersize=10,
            color="tab:orange")
    ax.axvline(tref.datetime, ls=":", color="tab:orange")

    # ## Trigger + 1 day (dot and vertical line)
    trigtime = Time(grb.t_trig, format="mjd") + 1*u.day
    altend = grb.radec.transform_to(AltAz(obstime=trigtime,
                                          location=site)).alt.value
    ax.plot((tref + 1*u.day).datetime, altend,
            label="Trigger + 1 day",
            marker="o", markersize=10, color="black")
    ax.axvline((tref+1*u.day).datetime, ls=":", color="grey")

    ax.set_ylim(ymin=0, ymax=1.2*max(altaz.alt.value))
    ax.set_ylabel("Altitude (°)")

    return ax


# ##-----------------------------------------------------------------------
def plot_flux(grb, ax=None, Eref=100*u.GeV, tshift=0*u.s):
    """
    Plot the flux at the given energy, with a certain time shift.

    Parameters
    ----------
    tshift : Astropy time, optional
        A time shift for the plot. The default is 0*u.s.
    Eref : Astropy Quantity, optional
        The reference energy. The default is 100*u.GeV.
    ax : Matplotlib Axes, optional
        Current axis. The default is None.

    Returns
    -------
    ax : Matplotlib Axes
        Current axis.
    """
    ax = plt.gca() if ax is None else ax

    flux = [g.spectral_model(Eref).value
            for g in grb.models]*grb.models[0].spectral_model(Eref).unit
    ax.plot((Time(grb.t_trig, format="mjd")
             + grb.tval - tshift).datetime,
            flux,
            marker=".", ls="--", lw=1, color="tab:purple",
            label=rf"$E \sim {Eref}$")
    ax.set_yscale("log")

    ax.legend()

    return ax


# ##-----------------------------------------------------------------------
def time_over_energyband(grb, ncols=5):
    """
    Plot time spectra along the energy bins.

    The number of energy bins is fixed.

    Parameters
    ----------
    ncols : integer, optional
        Number of columns in the plot. The default is 5.

    Returns
    -------
    None.

    """
    ncols = 5
    nrows = int(len(grb.Eval)/ncols)
    fig, ax = plt.subplots(nrows=nrows, ncols=ncols, figsize=(20, 20))
    for irow in range(0, nrows):
        for icol in range(0, ncols):

            # print(irow,icol,icol+8*irow)
            idx = icol+5*irow
            a = ax[irow][icol]
            label = f"E= {grb.Eval[idx]:6.2f}"

            # Artificially adds 1 s to avoid log(0)
            a.plot(np.log10(grb.tval.value),
                   np.log10(grb.fluxval[:, idx].value),
                   marker='.',
                   markerfacecolor='grey', markeredgecolor='grey',
                   label=label)

            a.set_xlim(-0.5, 5.5)
            a.set_ylim(-22, -4)
            if irow != nrows-1:
                a.set_xticklabels([])
            if icol != 0:
                a.set_yticklabels([])
            a.grid("both")
            a.legend()

    fig.add_subplot(111, frameon=False)

    # hide tick and tick label of the big axis
    plt.tick_params(labelcolor='none',
                    top=False, bottom=False,
                    left=False, right=False)
    plt.xlabel("$log(t $ $(s))$", size=20)
    plt.ylabel("$log(Flux$ $(Gev^{-1} cm^{-2} s^{-1}) )$", size=20)

    title = grb.id
    # + " Obs. : North = {:6.2f}h - South = {:6.2f}h".format(dt_n,dt_s)

    fig.suptitle(title, size=16, y=0.9)
    plt.subplots_adjust(hspace=.001, wspace=0.001)
    plt.show(block=False)
