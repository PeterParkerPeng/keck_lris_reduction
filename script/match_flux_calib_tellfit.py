import numpy as np
from astropy.io import fits
import glob
import pandas as pd
import matplotlib.pyplot as plt
import os
from collections import defaultdict
from astropy.time import Time
from pathlib import Path
from astropy.table import Table
from scipy.signal import medfilt
from scipy.ndimage import gaussian_filter1d
import subprocess


def match_sensfunc(sci_row, df_std):
    """
    df_std contain such format:
    file                                               arm   std_res  quality     setup                           mjd      date_obs    airmass  
    /Volumes/PortableSSD/standard_spectra/2022-08-...  blue  0.031390 GOOD        (600/4000, 560, long_1.0, 4,4)  59817.0  2022-08-26  1.026245   

    sci_row contain such format:
    
target                                              blue_files \                                           
/Volumes/PortableSSD/new_program/DA/GaiaJ1455+...   /Volumes/PortableSSD/new_program/DA/GaiaJ1455+... 
red_files                                           setup_blue                       setup_red  \          
/Volumes/PortableSSD/new_program/DA/GaiaJ1455+...   (600/4000, 560, long_1.0, 2,2)    (400/8500, 560, long_1.0, 1,2)         
mjd           date_obs    airmass  
59817.232558  2022-08-26  1.242416  

    you can use "standard_spectra_quality_selection.ipynb" to sorti the info of your keck lris science spectrum and standard spectrum

    Noted:the reason for Setup matching ignoring "binningg" is ,sometimes, standard sensfunc.fits is too bad to calibrate science file and it's also
    hard to find annother similar setup in other obeservation time,so we just ignore the "binning".

    The rule to choose the best sensfunc.fits for science file:       weight
    (1)the same setup (GRISNAME/GRASNAME,DICHNAME,SLITNAME,BINNING);  bool
    (2)same arm/band (keck_lris_blue,keck_lris_red)                   bool
    (3)closest obeservation time                                      0.5
    (4)airmass                                                        2.0
    (5)the std of standard senfunc.fits zeropoint fitting             10.0           

    we just manually chosse the weight,empirically, the std affect most ,than  airmass, date the last.
    
    """

    best_list = []

    for setup in ['setup_blue', 'setup_red']:

        arm = "blue" if setup == "setup_blue" else "red"

        mask = (
            df_std["setup"].apply(
                lambda x: x[:3] == sci_row[setup][:3] 
            )
        ) & (df_std["arm"] == arm)

        candidates = df_std[mask].copy()

        if len(candidates) == 0:
            return None

        # obs time diff
        candidates["dt"] = np.abs(
            candidates["mjd"] - sci_row["mjd"]
        )

        # airmass diff
        candidates["da"] = np.abs(
            candidates["airmass"] - sci_row["airmass"]
        )

        # sensfunc quality
        candidates["q"] = candidates["std_res"]

        # score
        candidates["score"] = (
            0.5 * candidates["dt"] +
            2.0 * candidates["da"] +
            15.0 * candidates["q"]
        )

        best = candidates.sort_values("score").iloc[0]

        best_list.append(best)

    return best_list
    
# =========================

def run_flux_calib(
    sci_pattern,
    sensfunc_path,
    output_fluxfile="fluxfile.txt",
    redux_path=None,
):
    """
    Use pypeit_flux_calib to flux calibrate multiple spec1d files.

    Parameters
    ----------
    sci_pattern : str
        Glob pattern for science spec1d files.
        Example:
        "/data/redux/Science/spec1d*.fits"

    sensfunc_path : str
        Path to matched sensfunc.fits

    output_fluxfile : str
        Temporary fluxfile name

    redux_path : str or None
        Path written into fluxfile.
        If None, auto uses directory of first science file.
    """

    sci_files = sorted(glob.glob(sci_pattern))

    if len(sci_files) == 0:
        raise ValueError(f"No science files found: {sci_pattern}")

    # auto determine redux path
    if redux_path is None:
        redux_path = os.path.dirname(sci_files[0])

    # build fluxfile
    lines = []
    lines.append("[fluxcalib]")
    lines.append("    extrap_sens = True")
    lines.append("")
    lines.append("flux read")
    lines.append(f" path {redux_path}")
    lines.append("")
    lines.append("filename | sensfile")

    for f in sci_files:

        base = os.path.basename(f)

        lines.append(
            f"{base} | {sensfunc_path}"
        )
        
    lines.append("flux end")
    # write fluxfile
    with open(output_fluxfile, "w") as ff:
        ff.write("\n".join(lines))

    print(f"Created fluxfile: {output_fluxfile}")

    # run pypeit_flux_calib
    cmd = ["pypeit_flux_calib", output_fluxfile]

    print("Running:")
    print(" ".join(cmd))

    subprocess.run(cmd, check=True)

    print("Flux calibration finished.")


def run_tellfit_on_fluxed(
    flux_pattern,
    objmodel="poly",
    redo=False,
):
    """
    Run pypeit_tellfit on each flux-calibrated spectrum.

    Parameters
    ----------
    flux_pattern : str
        Example:
        "Science/spec1d*_flux.fits"

    objmodel : str
        poly / qso / star

    redo : bool
        overwrite existing tellfit products
    """

    flux_files = sorted(glob.glob(flux_pattern))

    if len(flux_files) == 0:
        raise ValueError(
            f"No fluxed files found: {flux_pattern}"
        )

    for ff in flux_files:

        print()
        print("=" * 60)
        print("Telluric fitting:")
        print(ff)

        cmd = [
            "pypeit_tellfit",
            ff,
            "--objmodel",
            objmodel,
        ]

        if redo:
            cmd.append("--redo")

        print("Running:")
        print(" ".join(cmd))

        subprocess.run(cmd, check=True)

    print()
    print("All tellfit finished.")
    
