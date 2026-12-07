#!/usr/bin/env python
# -*- coding: utf-8 -*-
# ---------------------------------------------------------------------------------
#
#  Copyright (C) 2021-2030 Laurent Ravera, IRAP Toulouse.
#  This file is part of the ATHENA X-IFU DRE data analysis tools software.
#
#  analysis-tools is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# ---------------------------------------------------------------------------------
#
#  laurent.ravera@cnrs.fr
#  thermal_analysis.py
#
# ---------------------------------------------------------------------------------

import os
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import constants as cst
import general_tools as gt
import readData as rddt


def get_config() -> Dict[str, str]:
    """
    Extract the configuration from the session name and directory structure.

    This function analyzes the session name derived from the directory path
    to extract the session configuration details.

    Returns
    -------
    dict
        Configuration dictionary extracted from the directory path:
            - session_name (str): Name of the session.
            - dir_path (str): Base directory path.
    """

    # Data directory
    dirpath = os.path.join("..", "..")

    # Looking for the session name
    session_name = os.path.basename(os.path.realpath(dirpath))

    config = {"session_name": session_name,
              "dir_path": dirpath
              }

    return config


def calculate_allan_variance(data: np.ndarray, fs: float,
                             num_blocks: int = 5) -> Tuple[List[float],
                                                           List[float],
                                                           List[float]]:
    """
    Calculate the Allan variance and the error bars from data subsets.

    Parameters
    ----------
    data : np.ndarray
        One-dimensional array containing the time series data.
    fs : float
        Sampling frequency (in Hz).
    num_blocks : int, optional
        Number of subsets used to compute the error bars (default is 5).

    Returns
    -------
    tuple of list
        Tuple (tau_values, allan_vars, allan_errors) where tau_values
        contains the averaging times, allan_vars the Allan variances and
        allan_errors the estimated errors.
    """
    n = len(data)
    max_m = n // 2
    tau_values = []
    allan_vars = []
    allan_errors = []

    for m in range(2, max_m):
        tau = m / fs
        tau_values.append(tau)

        # Split the data into blocks (num_blocks)
        block_size = n // num_blocks
        block_avgs = []
        for block in range(num_blocks):
            subset_data = data[block * block_size:(block + 1) * block_size]
            avg_data = np.array([
                np.mean(subset_data[i:i + m])
                for i in range(0, len(subset_data) - m, m)
            ])
            block_avgs.append(0.5 * np.mean(np.diff(avg_data) ** 2))

        # Average of the variances over the subsets
        allan_var = np.mean(block_avgs)
        allan_vars.append(allan_var)

        # Calculation of the standard error
        allan_error = np.std(block_avgs) / np.sqrt(num_blocks)
        allan_errors.append(allan_error)

    return tau_values, allan_vars, allan_errors


def analyseThermalAccuracy(config: Dict[str, str], hk_name: str,
                           date_name: str = 'Date(EGSE)', start: int = 0,
                           verbose: bool = True) -> None:
    """
    Analyze the accuracy of the thermal measurements with the Allan variance.

    The results are plotted and saved in a figure.

    Parameters
    ----------
    config : dict
        Configuration dictionary containing at least the keys "dir_path",
        "session_name" and "module".
    hk_name : str
        Name of the housekeeping column to analyze.
    date_name : str, optional
        Name of the date column (default is 'Date(EGSE)').
    start : int, optional
        Index used to start taking the data into account (default is 0).
    verbose : bool, optional
        If True, print detailed information during execution.
    """
    # Data directory
    dirpath = config["dir_path"]
    session_name = config["session_name"]

    path_hk = os.path.join(dirpath, cst.hkDirName)
    path_plot = os.path.join(dirpath, cst.plotDirName)
    plot_file_name = ('thermal_stability_' + config["module"] + '_'
                      + hk_name[:-4] + '.png')
    plot_full_file_name = os.path.join(path_plot, plot_file_name)

    title = ('Thermistor stability (' + config["module"] + ', '
             + hk_name[:-4] + ')\n' + session_name)

    gt.createdir(path_plot)

    files = [f for f in os.listdir(path_hk)
             if os.path.isfile(os.path.join(path_hk, f))
             and f.startswith(config["module"])
             and f.endswith(".csv")]

    # Checking number of files
    if len(files) == 0:
        raise ValueError(
            "Error, no HK files found in this session for module "
            + config["module"])

    fig = plt.figure(figsize=(7, 9))

    # Reading of the CSV file
    df = pd.read_csv(os.path.join(path_hk, files[0]), sep=';',
                     encoding='cp1252')

    hk = df[hk_name]
    time_csv = df[date_name]

    time = gt.convert_time(time_csv)
    # average time step
    time_step = (time - np.roll(time, 1))[1:].mean()
    # sampling frequency
    fs = 1 / time_step
    print("Sampling frequency is {0:4.2f} Hz".format(fs))

    time -= time[0]

    # Calculation of the Allan variance
    tau_values, allan_vars, allan_errors = calculate_allan_variance(
        hk[start:], fs, 100)

    # Plot of the results
    xreq = 1e3
    yreq = 20e-3
    ymin = 1e-3
    tmin = 0.8
    tmax = 2000
    tmax_line_thick = 2

    ax1 = fig.add_subplot(2, 1, 1)
    ax1.plot(time, hk, 'k')
    ax1.plot(time[start:], hk[start:], 'r')
    ax1.set_title(title)
    ax1.set_xlabel("Time (s)")
    ax1.set_ylabel("Temperature (°C)")
    ax1.grid(True, which="both", ls="--")

    y_label = 'Allan standard deviation (°C)'
    ax2 = fig.add_subplot(2, 1, 2)
    ax2.errorbar(tau_values, np.sqrt(allan_vars), yerr=allan_errors,
                 fmt='o', capsize=5)
    ax2.loglog(tau_values, np.sqrt(allan_vars))
    ax2.loglog([tmin, tmax], [yreq, yreq], '--', color='red')
    ax2.loglog([xreq, xreq], [1e-9, 1e3], '--', color='k',
               linewidth=tmax_line_thick)
    ax2.set_xlabel('Duration of averaging (s)')
    ax2.set_ylabel(y_label)
    ax2.set_xlim([tmin, tmax])
    std_max = 2 * np.sqrt(allan_vars[0])
    ax2.set_ylim([ymin, min(10e-1, std_max)])
    ax2.grid(True, which="both", ls="--")

    fig.tight_layout()
    plt.savefig(plot_full_file_name, dpi=300, bbox_inches='tight')

    print("plot saved in file ", plot_full_file_name)

# ---------------------------------------------------------------------------------


def thermal_analysis(verbose: bool = True) -> None:
    """
    Analyze the thermal behavior of the DEMUX.

    Parameters
    ----------
    verbose : bool, optional
        If True, print detailed information during execution.
    """

    line_str = "/---------------------------------------------------------"
    config = get_config()

    # Looking for the DMX modules with HK files
    dmx_models = gt.get_dmx_models(config, cst.hkDirName)
    if len(dmx_models) == 0:
        raise ValueError("Error, no HK files found in this session !")

    path_hk = os.path.join(config["dir_path"], cst.hkDirName)

    for dmx_model_name in dmx_models:
        # Looking for DEMUX identifiers (board, model, firmware)
        try:
            dmx_model, board_id, fw_version = rddt.read_fwVersion_dmxModel(
                path_hk, dmx_model_name)
        except ValueError as err:
            print("  " + str(err) + " for module " + dmx_model_name)
            continue

        config["module"] = dmx_model_name
        config["dmxModel"] = dmx_model
        config["boardId"] = board_id
        config["fwVersion"] = fw_version

        if verbose:
            print(line_str)
            print("/ Thermal stability test: ")
            print("/ Test session name:      " + config["session_name"])
            print("/ DEMUX module:           " + dmx_model_name)
            print(line_str)
            print("/ Firmware version:       {0:}".format(config["fwVersion"]))
            print(line_str)
            print("\n")

        analyseThermalAccuracy(config, "TEMP_MAX(°C)", start=0,
                               verbose=verbose)
        analyseThermalAccuracy(config, "TEMP_AVE(°C)", start=0,
                               verbose=verbose)
