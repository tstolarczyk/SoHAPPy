# -*- coding: utf-8 -*-
"""
Created on Wed Dec 17 16:30:03 2025.

@author: Stolar
"""
import os
import sys
from pathlib import Path
from timeslot import Slot
from configuration import Configuration
from mcsim import MonteCarlo
from analyze import Analysis
from niceprint import Log, heading
from matplotlib.backends.backend_pdf import PdfPages

from grb import GammaRayBurst

infolder = Path(os.environ["HAPPY_IN"])
resfolder = Path(os.environ["HAPPY_OUT"])
log = Log("prompt_zb.log")

# -----------------------------------------------------------------------------
def zeljka_test(filename, cf, redshift=0):
    """."""

    infile = Path(infolder, cf.data_dir, filename)

    grb = GammaRayBurst.prompt_from_Zeljka(file_name=infile,
                                           item=filename[:filename.find(".")],
                                           redshift=redshift,
                                           ebl="dominguez")

    # IRF folder
    irf_dir = Path(infolder, cf.irf_dir)

    # Compute visibility
    for loc in ["North", "South"]:
        grb.set_visibility(0, loc, info="permanent")

    if cf.save_fig and cf.show > 0:
        name = Path(filename).stem
        pdf_out = PdfPages(Path(".", name+"_booklet.pdf"))
    else:
        pdf_out = None

    if (cf.niter <= 1 and cf.do_fluctuate is True) \
       or cf.dbg > 0 or cf.nsrc == 1:
        log.banner(grb.id)
        log.prt(grb)
        heading("VISIBILITIES")
        grb.vis["North"].print(log=log)
        grb.vis["North"].summary(grb.t_trig)
        grb.vis["South"].print(log=log)
        grb.vis["South"].summary(grb.t_trig)

    if cf.show > 0:
        grb.plot(pdf=pdf_out)

    # Create original slot (slices) and fix observation points
    delay = cf.get_delay()

    origin = Slot(grb,
                  opt="end",
                  name=grb.id,
                  debug=True)

    for loc in ["North", "South", "Both"]:

        name = grb.id + "-" + loc
        if not cf.silent:  # For large production, be silent
            log.banner(f" SIMULATION  : {name:<50s} ")

        # Create a MC object
        # It has dummy values that will be dumped to the output
        # even if the simulation is not possible (not visible)
        mc = MonteCarlo(niter=cf.niter,
                        fluctuate=cf.do_fluctuate,
                        nosignal=False,
                        emin=None,
                        emax=None,
                        edense=cf.edense,
                        seed=cf.seed,
                        name="test ZB",
                        dbg=cf.dbg)

        still_vis = False  # Assumed not visible

        # ## ------------
        # ## Both sites - create a slot
        # ## ------------
        if loc == "Both":
            if grb.vis["North"].vis_night \
               and grb.vis["South"].vis_night:
                slot = origin.both_sites(delay=delay,
                                         debug=(cf.dbg > 1))
                if slot is not None:
                    still_vis = True

        # ## ------------
        # ## North or South, create a slot
        # ## ------------
        else:
            if grb.vis[loc].vis_night:  # Apply delays to original slot

                slot = origin.copy(name="loc")
                still_vis = slot.apply_visibility(delay=delay[loc],
                                                  site=loc)
        # ## ------------
        # ## Run simulation if still visible;, prepare analysis
        # ## ------------

        if still_vis:
            # Add IRF features and run - Note that this can
            # modify the number of slices (merging)
            slot.dress(irf_dir=irf_dir,
                       arrays=cf.arrays,
                       zenith=cf.fixed_zenith)

            ana = Analysis(slot,
                           nstat=mc.niter,
                           alpha=0.2,
                           cl=0.9)

            if cf.dbg > 1:
                print(slot)
                slot.plot()

            mc.run(slot,
                   ana,
                   boost=cf.do_accelerate,
                   dump_dir=None)
        else:
            # Define a default analysis for dump_to_file
            ana = Analysis(origin, nstat=mc.niter, loc=loc)

        # ## ------------
        # ## Analyze simulated data
        # ## ------------
        if ana.err == mc.niter:  # Simulation is a success
            ana.run()
            if cf.dbg:
                ana.print(log=log)
            if cf.show:
                ana.show(pdf=pdf_out)

    pdf_out.close()


# ###########################################################################

# This is required to have the EBL models read from gammapy
os.environ['GAMMAPY_DATA'] = str(Path(Path(__file__).absolute().parent,
                                      "data"))

sys.argv = ["",
            "-c", "MyConfigs/zeljka/config_prod5_zb.yaml",
            "-d", "1"]
cf = Configuration.command_line()

filelist = list(Path(infolder, cf.data_dir).glob('*.xlsx'))
for file in filelist:
    name = file.name
    zpos = name.find("_z")
    redshift = float(name[zpos+2:zpos+4])/10
    print(file.name, "=> ", name[zpos+2:zpos+4], redshift)
    zeljka_test(name, cf, redshift=redshift)

log.close()
