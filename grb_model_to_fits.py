# -*- coding: utf-8 -*-
"""
Created on Thu Dec  4 09:48:56 2025.

A fucntion to read a GRB fits file and transform it into a gammapy compliant
fits file.

@author: Stolar
"""
import os
import sys
import numpy as np
from pathlib import Path
import tarfile

from astropy import Table
from astropy.io import fits

from gammapy.modeling.models import Models

from niceprint import heading
from grb import GammaRayBurst
from configuration import Configuration


# ##-----------------------------------------------------------------------
def models_to_fits(grb, output="model2fits", debug=False):
    """
    Generate data formatted as an input to the data challenge.

    Function created to provide input to the Data Challenge, 2023.
    Store the spectra as yaml records inside an astropy.table Table
    associated to the valid time interval.

    Parameters
    ----------
    output : string, optional
        The output folder name. The default is "fits".
    debug : Boolean, optional
        If True, say something. The default is False.

    Returns
    -------
    Path.
        Output file Path.

    """
    # Create dedicated folder
    folder = Path(output)
    if not folder.is_dir():
        os.makedirs(folder)

    # Generate all yaml models and get the maximum length
    yaml_list = [Models([spec]).to_yaml() for spec in grb.models]
    maxlength = max([len(m) for m in yaml_list])
    if debug:
        print("   Max. yaml model length is ", maxlength)

    # Fits filename
    output_name = Path(folder, "DC_" + grb.id + ".fits")
    print(" Now dumping ", grb.name, "to ", output_name,
          " as a FITS table")

    # Create an astropy table with 3 columns for spectra (same # of rows)
    table = Table()
    table["time_start"] = np.append([0e0],
                                    grb.tval[:-1].value)*grb.tval.unit
    table["time_stop"] = grb.tval
    table["mod"] = maxlength*" "

    for i, mod in enumerate(yaml_list):
        table["mod"][i] = mod

    # Add this stage, the data can be dumped into a fits file with
    # table.write(output_name, overwrite=True)
    # However, in order to modify the header we add a step
    hdu_spectra = fits.BinTableHDU(data=table, name="spectra")

    # Add explosion time in the header
    header = hdu_spectra.header
    header["trigger"] = grb.t_trig.isot

    # Add visibility
    table = Table()
    if len(grb.vis["North"].t_true[0]) != 0:
        table["tstart"] = [t[0].isot for t in grb.vis["North"].t_true]
        table["tstop"] = [t[1].isot for t in grb.vis["North"].t_true]
    else:
        table["tstart"] = [-1]
        table["tstop"] = [-1]

    hdu_visN = fits.BinTableHDU(data=table, name="vis_N")

    table = Table()
    if len(grb.vis["South"].t_true[0]) != 0:
        table["tstart"] = [t[0].isot for t in grb.vis["South"].t_true]
        table["tstop"] = [t[1].isot for t in grb.vis["South"].t_true]
    else:
        table["tstart"] = [-1]
        table["tstop"] = [-1]
    hdu_visS = fits.BinTableHDU(data=table, name="vis_S")

    # Create the hdulist, write to output
    hdul = fits.HDUList()
    hdul.append(hdu_spectra)
    hdul.append(hdu_visN)
    hdul.append(hdu_visS)

    # Write to file
    hdul.writeto(output_name, overwrite=True)
    hdul.close()

    return output_name


# ##-----------------------------------------------------------------------
def model_to_yaml(grb, output="yaml"):
    """
    Dump the time values for each energy specturm into a text file.

    Dump all spectra associated to the source into `yaml` files, tar and
    compresss the files, delete the originals.

    Parameters
    ----------
    output : string, optional
        Output folder name. The default is "yaml".

    Returns
    -------
    None.

    """
    # Create dedicated folder
    folder = Path(output, grb.filename + "/")
    if not folder.is_dir():
        os.makedirs(folder)

    print(" Now dumping ", grb.filename, "to ", folder)

    # Dump measurement times
    name = Path(folder, grb.filename + "_times.txt")
    with open(name, "w", encoding="utf-8") as out:
        for i, t in enumerate(grb.tval):
            print(f"{i:3d} {t:>8.2f}", file=out)

    # Dump spectra and add to tar file
    with tarfile.open(Path(folder,
                           grb.filename+".tar.gz"), "w:gz") as tar:

        for i, spec in enumerate(grb.models):
            specname = f"spec_{str(i+1).zfill(3):3s}.yaml"
            specfilename = Path(folder, specname)

            # Dump data in yaml format
            with open(specfilename, "w", encoding="utf-8") as out:
                print(Models([spec]).to_yaml(), file=out)

            # Put spectrum in tar file
            tar.add(specfilename, arcname=specname)

            # Delete file
            Path.unlink(specfilename)


# ##-----------------------------------------------------------------------
def check_models_from_fits(filename):
    """
    To be checked and re-implemented or deleted.

    Parameters
    ----------
    filename : string
        Input file name.

    Returns
    -------
    None.

    """
    hdul = fits.open(filename)
    print(hdul.info())

    # Get trigger time
    hdu = hdul[1]
    print("Trigger/explosion time :", hdu.header["TRIGGER"])

    # Get spectral data
    data = hdu.data
    print(data.columns)
    # data["time_start"]
    # data["time_stop"]
    for m in data["mod"]:
        print(Models.from_yaml(m))

    # Get visibility periods
    print("Visibility windows in North")
    print(hdul["VIS_N"].data["tstart"])
    print(hdul["VIS_N"].data["tstop"])

    print("Visibility windows in South")
    print(hdul["VIS_S"].data["tstart"])
    print(hdul["VIS_S"].data["tstop"])

    hdul.close()


###############################################################################
if __name__ == "__main__":

    # A standalone function to read a GRB and make various tests
    # This is required to have the EBL models read from gammapy
    # os.environ['GAMMAPY_DATA'] = str(Path(Path(__file__).absolute().parent,
    #                                "data"))

    grb_print = True
    grb_plot = True
    save_grb = False  # (False) GRB saved to disk -> use grb.py main
    dump2yaml = False  # Obsolete
    dump2fits = False
    debug = True  # dump2fits

    # ##---------------------------
    # ## Input source data - copy of first SoHAPPy steps
    # ##---------------------------
    cf = Configuration()

    cf.ifirst = [343]
    cf.ifirst = [99991]
    cf.ifirst = ["190114C"]
    # cf.ifirst = "data/det3s/combined_detected_00001_02000.json"

    cf.nsrc = 1
    cf.dbg = 1

    if "HAPPY_IN" not in os.environ:
        sys.exit("Please define HAPPY_IN environment variable")
    else:
        grblist = cf.source_ids(os.environ["HAPPY_IN"])

    # ##---------------------------
    # ## visibility parameters
    # ##---------------------------
    case = 1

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

        if Path(fname).suffix != ".yaml":
            grb = GammaRayBurst.from_fits(Path(fname),
                                          prompt=None,
                                          ebl=cf.ebl_model,
                                          elimit=cf.elimit,
                                          tlimit=cf.tlimit,
                                          dt=cf.tshift,
                                          magnify=1)
        else:
            if cf.visibility == "built-in":
                sys.exit(" Error: GRB hsitorical yaml file cannot have "
                         " a built-in` visibility")
            grb = GammaRayBurst.historical_from_yaml(fname,
                                                     ebl=cf.ebl_model,
                                                     elimit=cf.elimit,
                                                     tlimit=cf.tlimit,
                                                     magnify=1)
        heading(grb.id)
        print(grb)

        # Save GRB if requested
        if cf.save_grb:
            grb.write_to_bin(Path("./"))

        if grb.vis.keys():
            for loc in ["North", "South"]:
                grb.vis[loc].print()

        grb.plot()

        # ### -------------------
        # ### Actions for the Data Challenge
        # ### -------------------

        # Dump GRB model to yaml files
        if dump2yaml:
            grb.model_to_yaml()

        # Dump GRB model to fits files
        if dump2fits:
            filename = grb.models_to_fits(debug=debug)
            check_models_from_fits(filename)

    print("... completed")
