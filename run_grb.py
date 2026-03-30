# -*- coding: utf-8 -*-
"""
A standalone script to execute GRB functions.
Created on Mon Dec 15 18:05:57 2025

@author: Stolar
"""

import os
import sys
import seaborn as sns
from pathlib import Path
import matplotlib.pyplot as plt

from niceprint import heading

from grb import GammaRayBurst
from configuration import Configuration


# Bigger texts and labels
sns.set_context("talk")  # poster, talk, notebook, paper

# This is required to have the EBL models read from gammapy
os.environ['GAMMAPY_DATA'] = str(Path(Path(__file__).absolute().parent,
                                      "data"))

# ##---------------------------
# ## Input source data - copy of first SoHAPPy steps
# ##---------------------------
# sys.argv = ["", "-c", "data/config_ref_omega.yaml"]
sys.argv = ["", "-c", "data/config_ref.yaml"]
cf = Configuration.command_line()


# cf.data_dir = "lightcurves/100k_long_WIND/prod5_100000_std_10nights_WIND"
# cf.ifirst = [343]
# cf.ifirst = [99991]
# cf.ifirst = ["190114C"]
# cf.ifirst = "data/det3s_ISM/combined_detected_00001_02000.json"
cf.ifirst = "data/det3s_WIND/combined_detected_100k_long_WIND_00001_05000.json"

cf.nsrc = 1
cf.prompt_dir = None
cf.save_grb = False
cf.dbg = 1
# cf.emax = u.Quantity("10 TeV")
# cf.tmax = u.Quantity("10 h")

if "HAPPY_IN" not in os.environ:
    sys.exit("Please define HAPPY_IN environment variable")
else:
    grblist = cf.source_ids(os.environ["HAPPY_IN"])

# ##---------------------------
# ## visibility parameters
# ##---------------------------
case = 1  # If case is zero, does nto copute the visibility
case = 0

# Computed from a keyword
if case == 1:
    cf.visibility = "moonlight"

# Obtained from a directory as json files
if case == 2:
    cf.visibility = "visibility/long/vis_301_400_strictmoonveto.json"

visinfo = cf.decode_visibility_keyword()

# ##---------------------------
# ## Loop over sources
# ##---------------------------
for item, fname in enumerate(grblist):

    if item > 20:
        break

    if Path(fname).suffix != ".yaml":
        grb = GammaRayBurst.from_fits(Path(fname),
                                      prompt=cf.prompt_dir,
                                      ebl=cf.ebl_model,
                                      elimit=cf.elimit,
                                      tlimit=cf.tlimit,
                                      dt=cf.tshift,
                                      magnify=cf.magnify)
    else:
        if cf.visibility == "built-in":
            sys.exit(" Error: GRB hsitorical yaml file cannot have "
                     " a built-in` visibility")
        grb = GammaRayBurst.historical_from_yaml(fname,
                                                 ebl=cf.ebl_model,
                                                 elimit=cf.elimit,
                                                 tlimit=cf.tlimit,
                                                 magnify=cf.magnify)

    if case > 0:
        for loc in ["North", "South"]:
            grb.set_visibility(item, loc, info=visinfo)

    heading(grb.id)
    print(grb)

    # Save GRB if requested
    if cf.save_grb:
        grb.write_to_bin(Path("./"))

    if grb.vis.keys() and case > 0:
        for loc in ["North", "South"]:
            grb.vis[loc].print()

    grb.plot()
    # grb.energy_and_time_2d()
    # grb.energy_over_timeslices()
    # grb.time_over_energyband()
    plt.show()

print("... completed")
