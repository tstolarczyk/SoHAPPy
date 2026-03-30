"""
Contains the classes and tools to handle a GRB object.

This object is a collection of lightcurve bins for each of which is given an
energy spectrum, an explosion (trigger) time and physical characteristics.

Created on Tue Jan 22 11:41:34 2019

@author: Stolar
"""

import sys
import pickle
import random
import warnings

from pathlib import Path
import numpy as np

import yaml
from yaml.loader import SafeLoader

import astropy
import astropy.units as u
from astropy.table import Table, QTable
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy.coordinates import AltAz

import observatory as obs
from visibility import Visibility


from ebl import EBL_from_file

from niceprint import warning, failure, t_fmt


from gammapy.modeling.models import PointSpatialModel, SkyModel
from gammapy.modeling.models import EBLAbsorptionNormSpectralModel
from gammapy.modeling.models import TemplateSpectralModel

# Transform warnings into errors - useful to find who is guilty !
# warnings.filterwarnings('error')
warnings.filterwarnings('ignore')

__all__ = ["GammaRayBurst"]


# #############################################################################
class GammaRayBurst():
    r"""
    A class to store GRB properties.

    The GRB information is read from files or computed from parameters in a
    `yaml` file.

    A GRB is composed of several parameters among which, a name, a redshift,
    a position in the sky, and measurement points in time at which
    an energy spectrum is given.

    Each energy spectrum is given as a series of flux measurements but is then
    stored as an interpolated spectrum (i.e. the energy bin width has a modest
    importance).

    The GRB properties like `z` and `Eiso` connect the afterglow and prompt
    emissions together.

    The original energy bins can be limited by a maximal maximal energy
    (Limitation in time can also be obtained from the visibility computation).

    The spectra are usually modified for an EBL absorption, or the absorbed
    flux is given in the file in some cases.

    The afterglow flux can be adjusted by a multiplicative factor for
    various tests.

    If requested, the associated prompt spectrum is read and added to the
    afterglow spectra to give the total contribution.

    **Note:**

    Following a question on the `Slack gammapy` channel on November
    27 :sup:`th` , and the answer by Axel Donath:

    The following statement later in the code gave an error
    (:code:`dlist_onoff` is a collection of `Dataset`)
    :code:`dlist_onoff.write(datapath,prefix="cls",overwrite=True)`
    gives:

     ..  code-block:: python

        ..\\gammapy\\modeling\\models\\spectral.py",
        line 989, in to_dict "data": self.energy.data.tolist(),
        NotImplementedError: memoryview: unsupported format >f


    This error comes from the fact that the energy list as to be
    explicitely passed as a float as done below: :code:`cls.Eval.astype(float)`
    (A `Quantity` is passed as requested but the underlying numpy
    dtype is not supported by :code:`energy.data.tolist()`)

    """

    ignore = ["id", "filename", "Eval", "tval", "tstart", "tstop", "fluxval",
              "spec_afterglow", "prompt", "id90", "E_prompt", "flux_prompt",
              "spec_prompt", "models", "vis"]
    """ Ignore these members when dumping the class out."""

    e_range = [10*u.GeV, 100*u.TeV]
    """ Default energy range for the energy spectra for yaml GRBs"""

    t_range = [1*u.s, 5*u.d]
    """ Default time range (after trigger) for the lightcurve, for yaml GRBs"""

    date_start = Time('2028-01-01T00:00:00.000', scale="utc", format="isot")
    date_stop = Time('2034-12-31T23:59:59.000', scale="utc", format="isot")
    date_span = (date_stop - date_start)
    """ Default trigger range in case no information is given (2557 days)"""

    # ##-----------------------------------------------------------------------
    def __init__(self, z=0):
        """
        Initialize a default cls.

        Returns
        -------
        None.

        """
        self.id = 'dummy'
        self.filename = None  # File with the spectral and lightcurve data
        self.z = 0  # Redshift
        self.eblmodel = None

        # GRB properties - Dummy default values
        self.radec = SkyCoord(ra=100*u.deg, dec=-15*u.deg, frame="icrs")
        self.Eiso = 0.*u.erg
        self.Liso = 0.*u.Unit("erg/s")
        self.Epeak = 0.*u.keV
        self.t90 = 0.*u.s
        self.G0H = 0.*u.dimensionless_unscaled
        self.G0W = 0.*u.dimensionless_unscaled
        self.Fpeak = 0.*u.erg
        self.Fpeak_GBM = 0.*u.erg
        self.gamle = 0.*u.dimensionless_unscaled
        self.gamhe = 0.*u.dimensionless_unscaled

        # GRB explosion time and observation
        self.t_trig = self.date_start

        # ------------
        # ## Afterglow
        # ------------

        # Afterglow Flux table - Spectra at a series of points in time
        self.Eval = [0]*u.GeV  # Energy values
        self.tval = [0]*u.s  # Time values
        self.tstart = self.t_trig  # Start time in seconds
        self.tstop = self.t_trig   # Stop time in seconds

        # Raw flux arrays
        self.fluxval = [0]*u.Unit("1 / (cm2 GeV s)")

        # Afterglow interpolated arrays
        self.spec_afterglow = []

        # # Technical limits used for plots
        # self.idt1 = 0
        # self.idt2 = 0
        # self.idE1 = 0
        # self.idE2 = 0

        # self.alpha = None  # Array of time indices
        # self.gamma = None  # Array of spectral indices

        # self.tpeaks_E = None  # Maximal flux time in each E bin
        # self.Fmax_tpeaks_E = None  # Maximal flux at tpeaks_E

        # self.Epeaks_t = None  # Maximal flux energy in each time bin
        # self.Fmax_Epeaks_t = None  # Maximal flux at Epeaks_t

        # self.Edips_t = None  # Minimal gamma time for each time
        # self.Fmin_Edips_t = None  # Flux at minimal gamma for each time

        # -------------------
        # ## Prompt component
        # -------------------
        # Default : no prompt
        self.prompt = False

        # Afterglow Slice id at which the prompt stops
        self.id90 = -1

        # Prompt energy bins
        self.E_prompt = [0]*u.GeV

        # Prompt raw flux value
        self.flux_prompt = 1*u.Unit("1 / (cm2 GeV s)")

        # One Interpolated, non attenuated E-spectrum
        self.spec_prompt = None

        # -------------
        # ## Total flux
        # -------------
        # If the prompt flux exist, this the sum of both flux until the
        # last time bin of the afterglow flux below t90 of the prompt.

        # Gammapy Skymodel models (one per t slice)
        self.models = []

        # -------------
        # ## Visibility
        # -------------
        # Visibility - dictionnary with site entries
        self.vis = dict.fromkeys(["North", "South"])

    # ## ----------------------------------------------------------------------
    @classmethod
    def from_fits(cls,
                  file_name,
                  prompt=None,
                  ebl=None,
                  elimit=None,
                  tlimit=None,
                  dt=0.0,
                  magnify=1,
                  minimal=False,
                  debug=False):
        """
        Read the GRB data from a `fits` file.

        Fluxes are given for a series of (t,E) values
        So far no flux exists beyond the last point (no extrapolation).

        The spectrum is stored as a table, :obj:`TemplateSpectralModel`, that
        takes as an input a series of flux values as a function of the energy.
        The model will return values interpolated in log-space with
        :func:`scipy.interpolate.interp1d`, returning zero for energies
        outside of the limits of the provided energy array.

        In this function, the trigger time (time of the GRB explosion), is
        expected to come from the input file, with the possibility to add a
        constant time shift in days, or is set randomly over the default year.
        Alternatively, the dates can be overwritten by dates stored in
        an external file in the `SoHAPPy.py` main process using
        :func:`cls.GammaRayBurst.set_visibility` function.

        Parameters
        ----------
        cls : GammaRayBurst class
            GammaRayBurst class instance.
        file_name : Path
            GRB input file name.
        prompt: Boolean
            If True, read information from the associated prompt component.
        ebl : String, optional
            The EBL absorption model considered. If ebl is `built-in`, uses
            the absorbed specrum from the data if available. Can be `None`.
        elimit : Astropy Quantity
            Upper limit to the energies (To reduce the data size).
        tlimit: Astropy Time Quantity
            Upper limit to the time sampling (To reduce the data size).
        dt: float, optionnal
            A number of Julian days to be added to the present source trigger
            time. The default is 0.0.
        magnify : float, optional
            Flux multiplicative factor to the afterglow model flux for tests.
            Default is 1.
        debug: Boolean, optional
            Debugging flag. The default is False.


        Returns
        -------
        A GammaRayBurst instance.

        """
        # ## -----------------------------------------------------
        # ## Open file, get header, keys, and data - Fill the class members
        # ## -----------------------------------------------------
        # hdul = fits.open(get_filename(filename))
        hdul = fits.open(file_name)
        hdr = hdul[0].header
        keys_0 = list(hdul[0].header.keys())

        cls = GammaRayBurst()  # Default constructor

        cls.filename = file_name
        cls.z = hdr['Z']
        cls.eblmodel = ebl

        # Get identifier by removing all extensions
        cls.id = str(file_name.name).rstrip(''.join(file_name.suffixes))

        cls.radec = SkyCoord(ra=hdr['RA']*u.deg, dec=hdr['DEC']*u.deg,
                             frame="icrs")

        cls.Eiso = hdr['EISO']*u.erg

        if "LISO" in keys_0:
            cls.Liso = hdr["LISO"]*u.Unit("erg/s")  # New large prod. files
        else:
            cls.Liso = 0*u.Unit("erg/s")

        cls.Epeak = hdr['EPEAK']*u.keV
        cls.t90 = hdr['Duration']*u.s

        if "G0H" in keys_0:  # Not in long_WIND
            cls.G0H = hdr['G0H']
        if "G0W" in keys_0:  # Not in SHORTFITS
            cls.G0W = hdr['G0W']

        if "PHFLUX" in keys_0:
            cls.Fpeak = hdr['PHFLUX']*u.Unit("cm-2.s-1")
        elif "PHFX" in keys_0:
            cls.Fpeak = hdr['PHFX']*u.Unit("cm-2.s-1")

        cls.gamle = hdr['LOWSP']
        cls.gamhe = hdr['HIGHSP']

        if "PHFX_GBM" in keys_0:
            cls.Fpeak_GBM = hdr['PHFX_GBM']*u.Unit("cm-2.s-1")
        else:
            cls.Fpeak_GBM = 0*u.Unit("cm-2.s-1")

        # ##--------------------------
        # ## GRB trigger time
        # ##--------------------------
        # If the input file does not contain a trigger date, then set a date
        # by default. It is very likely that this source belongs to a set
        # for which a list of explosion (trigger) times should be generated.

        if "GRBJD" in keys_0:  # Not in SHORTFITS
            cls.t_trig = Time(hdr['GRBJD']*u.day + dt*u.day,
                              format="jd", scale="utc")
        elif "GRBTIME" in keys_0:  # Add start date
            cls.t_trig = Time(hdr['GRBTIME'] + dt*u.day,
                              format="jd", scale="utc")
        else:
            if debug:
                warning(f"{__name__:}.py: Trigger time absent from file,"
                        f" using random value")
            # cls.t_trig += random.uniform(0, 365)*u.day  # date_start +
            cls.t_trig = (cls.date_start
                          + random.uniform(0, cls.date_span.jd)*u.d)
        # ##--------------------------
        # ## Time intervals - so far common to afterglow and prompt
        # ##--------------------------
        tval = QTable.read(hdul["TIMES (AFTERGLOW)"])

        # Temporary : in recent fits file,
        # The flux value is a man over an interval ("t_start", "t_end").
        # The default is to consider that the flux is valid at the end of the
        # interval.

        if isinstance(tval[0][0], astropy.units.quantity.Quantity):
            cls.tval = np.array(tval[tval.colnames[0]].value)*tval[0][0].unit
        else:
            # In recent files,the time bin is given, [t1, t2].
            # Associate the flux to the end of the interval.
            cls.tval = np.array(tval["col1"])*u.s

        # Select point up to tlimit, and set last flux time to that value
        if tlimit is not None and tlimit <= cls.tval[-1]:
            ninit = len(cls.tval)  # Before reduction
            cls.tval = cls.tval[(tlimit - cls.tval) > 0]
            cls.tval[-1] = tlimit.to(u.s)
            warning(f" Data up to {t_fmt(cls.tval[-1]):5.3f} "
                    f"restricted to {t_fmt(tlimit):5.3f}")
            print(f" GRB {cls.id:}: slices {ninit:} -> {len(cls.tval):}")

        cls.tstart = cls.t_trig
        cls.tstop = cls.t_trig + cls.tval[-1]

        # ##--------------------------
        # ## Afterglow Energies - Limited to elimit if defined
        # ##--------------------------
        tab_key = "Energies (afterglow)"
        col_key = Table.read(hdul[tab_key]).colnames[0]
        cls.Eval = Table.read(hdul[tab_key])[col_key].quantity
        cls.Eval = np.array(cls.Eval)*cls.Eval[0].unit

        if elimit is not None and elimit <= cls.Eval[-1]:
            warning(f" Data up to {cls.Eval[-1]:5.3f} "
                    f"restricted to {elimit:5.3f}")
            cls.Eval = cls.Eval[cls.Eval <= elimit]

        # ##--------------------------
        # ## Afterglow flux
        # ##--------------------------

        # Get flux, possibly already absorbed
        if ebl == "in-file":  # Read default absorbed model
            flux = QTable.read(hdul["EBL-ABS. SPECTRA (AFTERGLOW)"])
        else:
            flux = QTable.read(hdul["SPECTRA (AFTERGLOW)"])

        flux_unit = u.Unit(flux.meta["UNITS"])
        if str(flux_unit).find("ph") > -1:
            flux_unit = flux_unit/u.Unit("ph")  # Removes ph

        # Store the flux. Note the transposition
        ntimes = len(cls.tval)
        nEs = len(cls.Eval)
        cls.fluxval = np.zeros((ntimes, nEs))*flux_unit

        for i in range(0, ntimes):
            for j in range(0, nEs):
                cls.fluxval[i][j] = magnify * flux[j][i] * flux_unit  # transp!

        # Build time series of interpolated spectra - limited to dtmax
        for i in range(len(cls.tval)):
            glow = TemplateSpectralModel(energy=cls.Eval.astype(float),
                                         values=cls.fluxval[i],
                                         interp_kwargs={"values_scale": "log"})
            cls.spec_afterglow.append(glow)

        # ##--------------------------
        # ## Prompt - a unique energy spectrum
        # ##--------------------------

        # Get the prompt if potentially visible and if requested
        cls.prompt = False  # No prompt component was found
        if prompt is not None:
            if Path(prompt).is_dir():
                # Deduce prompt folder from GRB path name
                cls.spec_prompt = cls.get_prompt(folder=prompt, debug=debug)
                if cls.spec_prompt is not None:
                    cls.prompt = True
            else:
                sys.exit(f" {prompt:} is not a valid data folder :")

        # ##--------------------------
        # ## Total attenuated spectra
        # ##--------------------------
        if not minimal:
            for i, _ in enumerate(cls.tval):
                spec_tot = cls.spec_afterglow[i]
                if cls.prompt:
                    if i <= cls.id90:
                        spec_tot += cls.spec_prompt[i]
                m = SkyModel(spectral_model=cls.EBLabsorbed(spec_tot),
                             spatial_model=PointSpatialModel(
                                 lon_0=cls.radec.ra,
                                 lat_0=cls.radec.dec,
                                 frame="icrs"
                                 ),
                             name="model_" + str(i))
                cls.models.append(m)

        # ## Close fits file
        hdul.close()

        return cls

    # ##-----------------------------------------------------------------------
    @classmethod
    def historical_from_yaml(cls,
                             filename,
                             ebl=None,
                             elimit=None,
                             tlimit=None,
                             magnify=1,
                             dtmax=0.5*u.h,
                             nebin=25):
        """
        Read the characteristics of a parameterised GRB from a `yaml` file.

        It is assumed that the energy and time decays are not correlated and
        follow two independent power laws.
        The function associates spectra to a list of time intervals
        in order to comply with the more general case in this class.
        Note that the spectra are considered to be from the afterglow only.

        Parameters
        ----------
        fielname : string
            input yaml file name.
        ebl : String, optional
            The EBL absorption model considered. If ebl is `built-in`, uses
            the absorbed specrum from the data if available. Can be `None`.
        elimit : Astropy Quantity
            Upper limit to the energies (To reduce the data size).
        tlimit: Astropy Time Quantity
            Upper limit to the time sampling. tlimit is used to reduce the time
            span and the data size in memory but can also be used to extend the
            default maximal duration set in t_range.
        magnify : float, optional
            Flux multiplicative factor to the afterglow model flux for tests.
        dtmax : Astropy Quantity, optional
            Time bin maximal length. The default is 0.5*u.h.
        nebin: integer, optional
            Number of energy bins. The default is 25.

        Returns
        -------
        A `GammaRayBurst` instance.
        """
        cls = GammaRayBurst()  # This calls the constructor

        cls.filename = filename

        # Reads the yaml file
        with open(cls.filename, encoding="utf-8") as f:
            data = yaml.load(f, Loader=SafeLoader)

        cls.z = data["z"]
        cls.eblmodel = ebl
        cls.id = data["name"]

        cls.radec = SkyCoord(data["ra"], data["dec"], frame='icrs')
        cls.Eiso = u.Quantity(data["Eiso"])

        cls.Epeak = u.Quantity(data['Epeak'])
        cls.t90 = u.Quantity(data['t90'])
        cls.G0H = data['G0H']
        cls.G0W = data['G0W']
        cls.Fpeak = u.Quantity(data['Fluxpeak'])
        cls.gamle = data['gamma_le']
        cls.gamhe = data['gamma_he']

        # ##--------------------------
        # ## GRB trigger time
        # ##--------------------------
        cls.t_trig = Time(data["t_trig"], format="datetime", scale="utc")

        # ##--------------------------
        # ## Time intervals for the simulation
        # ##--------------------------
        ntbin = data["ntbin"]

        # Implement a time binning in log space, never exceeding a certain
        # duration. Extension/reduction of the duration is possible using
        # `tlimit`.
        if tlimit is None:
            tmax = cls.t_range[1]
        else:
            tmax = max(cls.t_range[1], tlimit)

        if ntbin == 1:  # A single time bin
            cls.tval = np.array([cls.t_range[0].to(u.s).value,
                                 tmax.to(u.s).value])*u.s
        else:  # A log. scale binning with a minimal allowed duration

            # First generate in log
            tsamp = np.logspace(np.log10(cls.t_range[0].to(u.s).value),
                                np.log10(tmax.to(u.s).value),
                                ntbin)

            # Find when differences exceed the maximal allowed value
            idmax = np.where(np.diff(tsamp) > dtmax.to(u.s).value)[0][0]

            # Generate flat from that value
            tflat = np.arange(tsamp[idmax],
                              tmax.to(u.s).value,
                              dtmax.to(u.s).value)

            # Concatenate the two arrays
            cls.tval = np.concatenate((tsamp[:idmax], tflat))*u.s

        # Define the start and stop of the observation from the bins
        cls.tstart = cls.t_trig + cls.tval[0]
        cls.tstop = cls.t_trig + cls.tval[-1]

        # ##--------------------------
        # ## Afterglow Energies - Default Energy ranges
        # ##--------------------------
        eo_min = cls.e_range[0]
        eo_max = cls.e_range[1].to(eo_min.unit)

        cls.Eval = np.logspace(np.log10(eo_min.value),
                               np.log10(eo_max.value), nebin)*eo_min.unit

        # if `elimit ` requires it, reduce the energy range.
        if elimit is not None and elimit <= cls.Eval[-1]:
            warning(f" Data up to {cls.Eval[-1]:5.3f} "
                    f"restricted to {elimit:5.3f}")
            cls.Eval = cls.Eval[cls.Eval <= elimit]

        # ##--------------------------
        # ## Afterglow flux
        # ##--------------------------

        K = u.Quantity(data["K"])
        E0 = u.Quantity(data["E0"])
        gamma = data["gamma"]
        t0 = u.Quantity(data["t0"])
        beta = data["beta"]

        cls.fluxval = np.zeros((len(cls.tval), len(cls.Eval)))*K.unit

        for i, t in enumerate(cls.tval):
            for j, E in enumerate(cls.Eval):
                dnde = K*(E/E0)**-gamma * (t/t0)**-beta
                cls.fluxval[i][j] = magnify * dnde.to(K.unit)

        # ##--------------------------
        # ## Prompt - No prompt foreseen in this case
        # ##--------------------------
        cls.prompt = False

        # ##--------------------------
        # ## Total attenuated spectra
        # ##--------------------------
        # See note in from_fits for explanatins on some parameters
        for i, t in enumerate(cls.tval):

            tab = TemplateSpectralModel(energy=cls.Eval.astype(float),
                                        values=cls.fluxval[i],
                                        interp_kwargs={"values_scale": "log"})

            cls.spec_afterglow.append(tab)  # Needed for display

            m = SkyModel(spectral_model=cls.EBLabsorbed(tab),
                         spatial_model=PointSpatialModel(lon_0=cls.radec.ra,
                                                         lat_0=cls.radec.dec,
                                                         frame="icrs"),
                         name="model_"+str(i))

            cls.models.append(m)

        return cls

    # ##-----------------------------------------------------------------------
    @classmethod
    def prompt_from_Zeljka(cls,
                           file_name,
                           item="99",
                           # prompt=None,
                           redshift=0,
                           ebl=None,
                           # elimit=None,
                           # tlimit=None,
                           # dt=0.0,
                           magnify=1,
                           debug=False):
        """
        Read the GRB from Zeljka data.

        Returns
        -------
        A GammaRayBurst instance.

        """
        import pandas as pd

        # ## -----------------------------------------------------
        # ## Open file, get header, keys, and data - Fill the class members
        # ## -----------------------------------------------------
        if not file_name.exists():
            sys.exit("File not found")
        else:
            data = pd.read_excel(file_name, engine='openpyxl')

        # Transform the pandas dataframe into an astropy table
        tdata = Table.from_pandas(data)

        cls = GammaRayBurst()  # Default constructor

        cls.id = item
        cls.filename = file_name

        cls.z = redshift
        cls.eblmodel = ebl

        # ##--------------------------
        # ## Time intervals
        # ##--------------------------
        # Omit the 0-300s first columns
        t_bins = np.array([eval(col) for col in tdata.colnames[2:]])*u.s
        # print(t_bins)
        cls.tval = t_bins[:, 0] + 0.5*(t_bins[:, 1] - t_bins[:, 0])

        cls.tstart = cls.t_trig
        cls.tstop = cls.t_trig + cls.tval[-1]

        # ##--------------------------
        # ##  Energies
        # ##--------------------------
        energies = (tdata["nu (Hz)"].data)*u.Hz
        cls.Eval = energies.to(u.GeV,  equivalencies=u.spectral())

        # # ##--------------------------
        # # ## Afterglow mean flux in the time slice
        # # ##--------------------------
        # Now get the integrated fluxes, divide by the time span
        flux = np.zeros((len(cls.tval), len(cls.Eval)))
        for it, colname in enumerate(tdata.columns[2:]):
            # print(it, colname, t_bins[it])
            flux[it] = (tdata[colname]
                        / (t_bins[it, 1].value - t_bins[it, 0].value))
        flux = flux*u.Unit("erg/(cm2 Hz)")/u.s
        flux = flux * ((tdata["nu (Hz)"].data)*u.Hz)
        flux = flux.to("GeV/(cm2 s)")
        flux = flux / cls.Eval**2
        cls.fluxval = flux

        # Build time series of interpolated spectra - limited to dtmax
        for i in range(len(cls.tval)):
            glow = TemplateSpectralModel(energy=cls.Eval.astype(float),
                                         values=cls.fluxval[i],
                                         interp_kwargs={"values_scale": "log"})
            cls.spec_afterglow.append(glow)

        # ##--------------------------
        # ## Total attenuated spectra
        # ##--------------------------
        for i, _ in enumerate(cls.tval):
            spec_tot = cls.spec_afterglow[i]
            m = SkyModel(spectral_model=cls.EBLabsorbed(spec_tot),
                         spatial_model=PointSpatialModel(lon_0=cls.radec.ra,
                                                         lat_0=cls.radec.dec,
                                                         frame="icrs"),
                         name="model_" + str(i))
            cls.models.append(m)

        return cls

    # ##-----------------------------------------------------------------------
    @classmethod
    def time_resolved_prompt(cls, filename, glowname=None,
                             ebl=None,
                             z=0*u.dimensionless_unscaled, magnify=1):
        """
        Instantiate time-resolved spectra (test).

        It reads prompt data from a file and associate the prompt to the
        afterglow if requested (or keep the default from the constructor
        otherwise, with possibility to supersede the redshift and the flux
        multiplicative factor). It does not add the two spectra as this would
        require to work on the energy and time binnings that are different and
        this is not implemented yet.

        Parameters
        ----------
        filename : Path
            Prompt file path.
        glowname : Path, optional
            Afterglow file path. The default is None.
        ebl : string, optional
            Name of the EBL model. The default is None.
        z : Quantity, optional
            redshift. The default is 0*u.dimensionless_unscaled.
        magnify : float, optional
            Multiplicative factor of the flux. The default is 1.

        Returns
        -------
        GammaRayBurst
            New instance.

        """
        if not filename.exists():
            sys.exit(f"File {filename:} not found")

        # Read prompt data -supersede defaults
        cls = GammaRayBurst()
        cls. z = z
        cls.magnifiy = magnify
        cls.eblmodel = ebl

        # Copy missing data from the corresponding afterglow
        if glowname is not None:
            glow = GammaRayBurst.from_fits(glowname)
            # print(glow)
            cls.z = glow.z
            cls.radec = glow.radec
            cls.Eiso = glow.Eiso
            cls.Liso = glow.Liso
            cls.Epeak = glow.Epeak
            cls.Fpeak = glow.Fpeak
            cls.t90 = glow.t90
            cls.G0H = glow.G0H
            cls.G0W = glow.G0W
            cls.gamle = glow.gamle
            cls.gamhe = glow.gamhe
            cls.Fpeak_GBM = glow.Fpeak_GBM
            cls.t_trig = glow.t_trig

        # Reads prompt data
        hdul = fits.open(filename)
        cls.id = Path(filename.name).stem

        cls.Eval = Table.read(hdul, hdu=1)["energy"].quantity*u.TeV

        cls.tval = Table.read(hdul, hdu=2)["time"].quantity*u.s
        cls.tstart = cls.t_trig
        cls.tstop = cls.t_trig + cls.tval[-1]

        flux = Table.read(hdul, hdu=3)
        flux_unit = u.Unit("1/(cm2 TeV s)")
        icol_t = len(flux.colnames)  # column number - time
        jrow_E = len(flux[flux.colnames[0]])  # row number

        # Note the transposition from flux to fluxval
        cls.fluxval = np.zeros((icol_t, jrow_E))*flux_unit
        for i in range(0, icol_t):
            for j in range(0, jrow_E):
                f = flux[j][i]
                if f > 1:
                    # print(i,j,f)
                    f = 0  # Correct a bug in event #172 - to be removed
                cls.fluxval[i][j] = magnify*f*flux_unit  # transp!

        for i in range(len(cls.tval)):
            # Note that TableModel makes an interpolation
            prpt = TemplateSpectralModel(energy=cls.Eval.astype(float),
                                         values=cls.fluxval[i],
                                         interp_kwargs={"values_scale": "log"})
            # Use the afterglow place holder to store the prompt
            cls.spec_afterglow.append(prpt)

            m = SkyModel(spectral_model=cls.EBLabsorbed(prpt, ebl),
                         spatial_model=PointSpatialModel(lon_0=cls.radec.ra,
                                                         lat_0=cls.radec.dec,
                                                         frame="icrs"),
                         name="model_"+str(i))
            cls.models.append(m)

        # Not adding the averaged on time prompt
        cls.prompt = False

        hdul.close()

        return cls

    # ##-----------------------------------------------------------------------
    def EBLabsorbed(self, tab):
        """
        Return the EBL-absorbed model of the current instance.

        Absorption data are either obtained from the Gammapy datasets or from
        external proprietary files. Data are unchanged if the GRB has
        already attenuated spectra or if no absorption is considered.

        Parameters
        ----------
        tab : Gammapy TemplateSpectralModel
            A flux versus energy as an interpolated table.
        model : String
            An EBL model name among those available.
        debug : Boolean, optional
            If True let's talk a bit. The default is False.

        Returns
        -------
        attflux : TemplateSpectralModel
            An attenuated flux versus energy as an interpolated table.

        """
        attflux = tab  # Initialise to the unabsorbed flux
        if self.eblmodel is None or self.eblmodel == 'in-file':
            return attflux

        if self.eblmodel != "gilmore":
            eblabs = \
             EBLAbsorptionNormSpectralModel.read_builtin(self.eblmodel,
                                                         redshift=self.z)
            attflux = tab*eblabs
        else:
            eblabs = EBL_from_file("data/ebl/others/ebl_gilmore12-10GeV.dat")
            # Change flux for absorption, recreate model
            # I di not fine a clever way
            attenuated = []
            for E in self.Eval:
                attenuated.append(tab(E).value*eblabs(E, self.z))
            attenuated *= tab(np.mean(self.Eval)).unit
            attflux = TemplateSpectralModel(energy=self.Eval.astype(float),
                                            values=attenuated,
                                            interp_kwargs={"values_scale":
                                                           "log"})

        return attflux

    # ##-----------------------------------------------------------------------
    def set_visibility(self,
                       item, loc, observatory="CTAO",
                       tmin=None, tmax=None,
                       info=None, n_night=None, n_skip=0,
                       status="", dbg=False):
        """
        Attach a visibility to a GRB instance.

        Either recompute it if a keyword has been given and a dictionnary
        retrieved or read it from the specified folder or dictionnary.

        * If a dictionnary is given, it can be:

            1. From the :obj:`visibility.yaml` file - the visibility is
                computed on the fly.
            2. Not from the :obj:`visibility.yaml` file, the dictionnary
                contains a computed visibility from a `json` file.

        * The keyword is among those:

            * **built-in**, the visibility is read from the fits file.
            * **forced**, the visibility is build assuming one infinite
              night.
            * **permanent**, the visibility is permanent, i.e. the night is
              infinite and the GRB is above the horizon. In that case it
              can be useful to force the zenith angle to be fixed at a
              certain value.

        Parameters
        ----------
        item : integer
            GRB identifier.
        loc : string
            Site identifier.
        observatory : string, optional
            Observatory. The default is "CTAO".
        tmin : Astropy Time, optional
            Starting time for computation. The default is None.
        tmax : Astropy Time, optional
            End time for computation. The default is None.
        info : string or dictionnary, optional
            Visibility type. The default is None.
        n_night : integer, optional
            Maximum number of nights to be considered. The default is None.
        n_skip : integer, optional
            Number of nights to be skipped in the beginning.
            The default is None.
        status : string, optional
            A keyword characterising the current visibility. The default is "".
        dbg : boolean, optional
            If True, tells the story. The default is False.

        Returns
        -------
        None
        """
        # Define observation window
        tmin = self.tstart if tmin is None\
            else self.tstart + tmin
        tmax = self.tstop if tmax is None\
            else self.tstart + tmax

        # ## Update the default - At this stage the visibility is maximal
        self.vis[loc] = Visibility(pos=self.radec,
                                   site=obs.xyz[observatory][loc],
                                   tmin=tmin, tmax=tmax,
                                   name=self.id+"_"+loc,
                                   depth=n_night, skip=n_skip,
                                   status=status)

        if info == "permanent":
            self.vis[loc].status = info  # Keep track of that special case
            return self

        if isinstance(info, dict):  # A dictionnary not a keyword

            if "altmin" in info.keys():  # Compute from dictionnary

                # Compute from dictionnary elements
                self.vis[loc] = self.vis[loc].compute(param=info, debug=dbg)

            else:  # A dictionnary of all visibilities (from a .json file)
                self.vis[loc] = Visibility.from_dict(info[str(item) + "_"+loc])

        # Not a dictionnary
        elif info == "built-in":
            # sys.exit("{}.py : built-in vis. reading to be reimplemented"
            #          .format(__name__))
            # infolder is not passed
            self.vis[loc] = Visibility.from_fits(self, loc=loc)

        else:  # Special or from disk

            if info == "forced":  # Infinitite nights
                self.vis[loc] = self.vis[loc].force_night()

            else:  # Binary - Obsolete - Archived bin files might be not valid
                with open(Path(info, self.id+"_"+loc+"_vis.bin"), "rb") as f:
                    self.vis[loc] = pickle.load(f)

# ##-----------------------------------------------------------------------
    def altaz(self, loc="", dt=0*u.s):
        """
        Get altitude azimuth for the GRB at a given site at GRB time t (s).

        Parameters
        ----------
        location : string
            Either `North` or `South`.
        dt : Quantity (time)
            The time elapsed since the trigger time

        Returns
        -------
        altaz : astropy.coordinates.AltAz
            The GRB poistion in the sky at the given time and site.

        """
        if not isinstance(dt, astropy.units.quantity.Quantity):
            sys.exit("Time has to be a quantity (weird behaviour otherwise")

        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            altaz = self.radec.transform_to(AltAz(obstime=dt + self.t_trig,
                                                  location=self.vis[loc].site))
        return altaz

    # ##-----------------------------------------------------------------------
    def get_prompt(self, folder=None, strict=False, debug=False):
        """
        Get the time averaged prompt component associated to the afterglow.

        The prompt spectra are produced so that they correspond to the values
        of the physical parameters from the population (Lorentz Factor,
        peak energy, photon flux, and redshift).
        A single set of spectra is given spanning over the `T90` GRB duration.
        The flux is an "average" prompt spectrum over `T90`.

        Parameters
        ----------
        folder : String, optional
            Where to find the prompt data below the 'lightcurves/prompt'
            folder. The default is None.
        strict : Boolean, optional
            If True, requires that the density profile agrees between the
            prompt and the afterglow.
        debug : Boolean, optional
            If True, let's talk a bit. The default is False.

        Returns
        -------
        List of Models
            List of `Gammapy` models for the Prompt component.

        """
        # Find back the source id number from the id
        # (assumes only the id has digits)
        gid = ""
        for s in self.id:
            if s.isdigit():
                gid += s

        if strict:
            if gid in [6, 30, 191]:
                failure(f" GRB prompt {gid:} simulated with a Wind profile")
                failure(" It cannot be associated to the current afterglow !")
                return -1, None

        # ##----------------------------
        # ## Compute weihts to "Mask" the time interval beyond t90
        # ##----------------------------

        # Find the closest time bin at t90 in the Afterglow
        # id90 is the index of the time following the t90 value
        # t90 is therefore between the index id90-1 and id90
        self.id90 = np.where(self.tval >= self.t90)[0][0]
        if self.id90 == 0:
            warning(f"{self.id:} : t90 = {self.t90:} "
                    F"is before the first afterglow time bin")
            return None

        # The given flux is per unit of time.
        # In order to take into account that the last time bin is not
        # completely covered, it is corrected by the fraction in time in this
        # bin.
        dtprompt = self.t90 - self.tval[self.id90 - 1]  # Prompt is active
        dtslice = self.tval[self.id90] - self.tval[self.id90 - 1]  # Total
        fraction = dtprompt/dtslice

        # All slices have weight 1 before the slice containing t90, the
        # fraction above for the slice containing t90, and zero beyond
        weight = np.concatenate((np.ones(self.id90),
                                 [fraction],
                                 np.zeros(len(self.tval) - self.id90-1)))

        # ##----------------------------
        # ## Read prompt data
        # ##----------------------------
        # Open file - read the lines
        filename = Path(folder, gid+"-spec.dat")
        if not filename.exists():
            failure("{filename:} does no exist")
            return None

        with open(filename, "r", encoding="utf-8") as file:
            lines = file.readlines()

        # get Gamma and z
        data = lines[0].split()
        gamma_prompt = float(data[2])
        redshift = float(data[5])

        # Consistency check - Zeljka data are rounded at 2 digits
        if np.abs(self.z - redshift) > 0.01 \
           or np.abs(self.G0H - gamma_prompt) > 0.01:
            failure(f" {self.id:10s}: "
                    f"Afterglow / prompt : z= {self.z:4.2f} / {redshift:4.2f}"
                    f"  G0H/gamma= {self.G0H:5.2f} / {gamma_prompt:5.2f}"
                    f" (G0W= {self.G0W:5.2f})")

        # Get units - omit "ph" in flux unit
        data = lines[1].split()
        unit_e = data[0][1:-1]
        unit_flx = ''.join([x + " " for x in data[2:]])[1:-2]

        # Get flux points - assign units to data, use afterglow units
        data = lines
        Eval = []
        fluxval = []
        for line in lines[4:]:
            data = line.split()
            Eval.append(float(data[0]))
            fluxval.append(float(data[1]))

        self.E_prompt = Eval*u.Unit(unit_e)
        self.flux_prompt = fluxval*u.Unit(unit_flx)

        if unit_e != self.Eval.unit:
            if debug:
                warning(f"Converting energy units from {unit_e:}"
                        f" to {self.Eval[0].unit:}")
            self.E_prompt = self.E_prompt.to(self.Eval[0].unit)

        if unit_flx != self.fluxval[0].unit:
            if debug:
                warning(f"Converting flux units from {unit_flx:} "
                        f"to {self.fluxval[0][0].unit:}")
            self.flux_prompt = self.flux_prompt.to(self.fluxval[0][0].unit)

        # ##----------------------------
        # ## Create a list of weighted models for non-zero weights
        # ##----------------------------
        models = []
        for i in range(self.id90+1):
            flux_w = self.flux_prompt*weight[i]
            models.append(TemplateSpectralModel(energy=self.E_prompt,
                                                values=flux_w,
                                                interp_kwargs={"values_scale":
                                                               "log"}))

        if debug:
            print("Prompt associated to ", self.id)
            print(f"Gamma = {gamma_prompt:}  redshift = {redshift:}")
            print(f"  {unit_e:8} : {unit_flx:10}")
            for E, flux in zip(self.E_prompt, self.flux_prompt):
                print(f"  {E.value:8.2f} : {flux.value:10.2e} ")
            islice = 0
            print(f" {'Time':>8} - {'Weight':>5} ", end="")
            for t, w in zip(self.tval, weight):
                print(f" {t:8.2f} - {w:5.2f} ", end="")
                print("*") if islice == self.id90 else print("")
                islice += 1

            print("Prompt is between: ", self.tval[self.id90-1],
                  self.tval[self.id90])

        return models

    # ##------------------------------------------------------------------------
    # ## INPUT/OUPUT
    # ##------------------------------------------------------------------------
    def __str__(self):
        """Printout the GRB properties (Not the visibilities)."""
        txt = ""
        if self.filename is not None:
            txt += f'  Read from       : {self.filename}\n'
        txt += f'  RA, DEC         : {self.radec.ra.value:>8.2f} '\
               f'{self.radec.dec.value:>8.2f}\n'
        txt += f'  Redshift        : {self.z:>8.2f}\n'
        txt += f'  EBL model       : "{self.eblmodel:}"\n'
        txt += f'  Eiso            : {self.Eiso:6.2e}\n'
        txt += f'  Epeak           : {self.Epeak:>8.4f}\n'
        txt += f'  t90             : {self.t90:>8.2f}\n'
        txt += f'  G0H / G0W       : {self.G0H:>8.2f} / {self.G0W:>8.2f}\n'
        txt += f'  Flux peak       : {self.Fpeak:>8.4f}\n'
        txt += f'  Flux peak (GBM) : {self.Fpeak_GBM:>8.4f}\n'
        txt += f'  gamma LE / HE   : {self.gamle:>8.2f} / {self.gamhe:>8.2f}\n'

        txt += f'  t_trig          : {Time(self.t_trig, format="iso"):}\n'
        txt += f'  Obs. window     : {t_fmt(min(self.tval)):>8.2f} '\
               f'{t_fmt(max(self.tval)):>8.2f}\n'
        txt += f'  Max. slice time : '\
               f'{t_fmt(max(self.tval[1:]-self.tval[:-1])):>8.2f}\n'
        txt += f'  Energy window   : {min(self.Eval):>8.2f} '\
               f'{ max(self.Eval):>8.2f}\n'
        txt += f'  Eff. duration   : '\
               f'{t_fmt(self.tval[-1]-self.tval[0]):>8.2f}\n'
        txt += f'  Bins : E, t     : {len(self.Eval):4d} '\
               f'{len(self.tval):4d} \n'
        if self.prompt:
            txt += ' Prompt component   : \n'
            txt += '  Up to slice     : {self.id90:3d}\n'
            txt += "  Bins : E        : {len(self.E_prompt):3d}\n"
        else:
            txt += '  + Prompt component not considered\n'
        if self.vis is None:
            txt += '  + Visibility not available\n'

        return txt

    # ##-----------------------------------------------------------------------
    def write_to_bin(self, folder, debug=True):
        """
        Write current instance to a binary file for further reuse.

        Parameters
        ----------
        folder : String
            Folder name.
        debug : Boolean, optional
            If True, talks a bit. The default is True.

        Returns
        -------
        None.

        """
        filename = Path(folder, self.id + ".bin")
        with open(filename, "wb") as outfile:
            pickle.dump(self, outfile)

        outfile.close()

        if debug:
            print(" GRB saved to : {filename:}")
