# -*- coding: utf-8 -*-
"""
Created on Tue Dec 16 11:19:16 2025.

@author: Stolar

conda install -c conda-forge openpyxl  (for xlxs)
"""
import os
import sys
import numpy as np
from pathlib import Path
import pandas as pd

import astropy.units as u

data_dir = "lightcurves/prompt/cta_newsim"
filename = "cta_multi_z01.01000.idl.obs_syicsapp_fmt.xlsx"
infile = Path(os.environ["HAPPY_IN"], data_dir, filename)
print(infile)
if not infile.exists():
    sys.exit("File not found")
else:
    data = pd.read_excel(infile, engine='openpyxl')

for col in data.columns:
    print(col)
    t_bins =
energies = np.array( [e for e in data["nu (Hz)"] ] )*u.Hz
energies = energies.to(u.GeV, equivalencies=u.spectral())
print(energies)
