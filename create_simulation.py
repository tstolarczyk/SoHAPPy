# -*- coding: utf-8 -*-
"""
Created on Mon Aug  4 12:08:02 2025.

@author: Stolar
"""
import sys
import os
from pathlib import Path

import astropy.units as u
from configuration import Configuration
from grb import GammaRayBurst
from mcsim import MonteCarlo
from timeslot import Slot
from analyze import Analysis

__all__ = ["mcdata"]


# #############################################################################
def mcdata(name="190114C", loc="North", config=None,
           vis="strictmoonveto", n_night=2, n_skip=0,
           infolder=None, debug=True):
    """
    Create a MonteCarlo instance.

    Parameters
    ----------
    name : string, optional
        Source name. The default is "190114C".
    loc : String, optional
        Site identifier. The default is "North".
    config : string, optional
       Configuratn file name. The default is None.
    vis : string, optional
        Visibility keyword. The default is "strictmoonveto".
    n_night : integer, optional
        Number of nights to be computed. The default is 2.
    n_skip : integer, optional
        Number of nights to be skipped. The default is 0.
    infolder : TYPE, optional
        DESCRIPTION. The default is None.
    debug : TYPE, optional
        DESCRIPTION. The default is True.

    Returns
    -------
    mc : TYPE
        DESCRIPTION.

    """
    # Supersede the configuration parameters
    if config is None:
        config = "../../../data/config_ref.yaml"
    if Path(config).exists():
        sys.argv = ["", "-c", config]
    else:
        sys.exit(f" Configuration {config:} not found")

    cf = Configuration.command_line()
    cf.ifirst = [name]
    cf.nsrc = 1
    cf.dbg = 1
    cf.skip = n_skip
    cf.maxnight = n_night
    cf.visibility = vis
    delays = cf.get_delay()  # get delays

    # ## ----------------------------------
    # ## Create GRB
    # ## ----------------------------------
    fname = cf.source_ids(Path(os.environ["HAPPY_IN"]))[0]

    grb = GammaRayBurst.historical_from_yaml(fname,
                                             ebl=cf.ebl_model,
                                             elimit=cf.elimit,
                                             tlimit=cf.tlimit,
                                             magnify=cf.magnify)
    if debug:
        print(grb)
        grb.plot()

    # ## ----------------------------------
    # ## Create visibility
    # ## ----------------------------------
    visinfo = cf.decode_visibility_keyword()

    grb.set_visibility(0, loc, n_night=n_night, n_skip=n_skip, info=visinfo)
    if debug:
        grb.vis[loc].print()
        grb.vis[loc].plot(grb)

    # ## ----------------------------------
    # ## Simulate GRB
    # ## ----------------------------------
    mc = MonteCarlo(niter=1, fluctuate=False, seed=2021,
                    edense=True, emin=10*u.GeV, emax=10*u.TeV)
    origin = Slot(grb)
    slot = origin.copy(name="loc")
    slot.apply_visibility(delay=delays[loc], site=loc)

    slot.dress(irf_dir=Path(infolder, cf.irf_dir),
               arrays=cf.arrays, zenith=cf.fixed_zenith)
    if debug:
        slot.plot()

    # ## ----------------------------------
    # ## Analyze simulation
    # ## ----------------------------------
    ana = Analysis(slot,
                   nstat=mc.niter,
                   alpha=cf.alpha,
                   cl=cf.det_level)

    mc.run(slot, ana, boost=cf.do_accelerate)
    #  ana.run()  # is that necessary ?

    return mc


# #############################################################################
if __name__ == "__main__":

    import pickle
    from dev_setup import set_env

    # Bigger texts and labels
    import seaborn as sns
    sns.set_context("talk")  # poster, talk, notebook, paper

    # This is required to have the EBL models read from gammapy
    os.environ['GAMMAPY_DATA'] = str(Path(Path(__file__).absolute().parent,
                                          "data"))

    infolder, _ = set_env(style="notebook")

    visibility = "nomoonveto"
    loc = "North"
    grb_id = "190114C"
    tlimit = 10*u.d
    tag = "10d"

    # tlimit = 0.8*u.d
    # tag = "1d"

    archive = Path("test_mcdata")
    simfile = Path(archive, "GRB"+grb_id+"_"+loc+"_"+visibility+"_"+tag+".bin")

    if simfile.exists():
        print(" READ FROM DISK")
        mc = pickle.load(open(simfile, "rb"))
    else:
        print(" CREATE AND SAVE TO DISK")
        config = "data/config_ref.yaml"
        mc = mcdata(name=grb_id, vis=visibility, loc=loc, tlimit=tlimit,
                    config=config, infolder=infolder)
        # with open(simfile, "wb") as outfile:
        #     pickle.dump(mc, outfile)
