# -*- coding: utf-8 -*-
"""

A Sand box to run SoHAPPy, in particular in debug mode.

Created on Mon Dec 15 17:57:46 2025.

@author: Stolar
"""

import sys
import SoHAPPy


# 3 sigma potentially detected ISMpopulation
# sys.argv = ["",
#             "-c", "data/config_ref.yaml",
#             "-f",  "data/det3s_ISM/combined_detected_00001_02000.json",
#             "--nsrc", "1", "-d", "1"]

# 3 sigma potentially detected ISMpopulation
sys.argv = ["",
            "-c", "data/config_ref.yaml",
            "-f",  "data/det3s_WIND/combined_detected_00001_05000.json",
            "--nsrc", "1", "-d", "1"]

SoHAPPy.main()
