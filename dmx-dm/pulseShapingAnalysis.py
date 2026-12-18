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
#  pulseShapingAnalysis.py
#
# ---------------------------------------------------------------------------------

# imports
import os
from typing import Tuple

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator

import constants as cst
import general_tools as gt
import readData as rddt

COLORS = [
    '#FF0000', '#0000FF', '#006400', '#FFA500', '#800080', '#008B8B',
    '#8B0000', '#696969', '#A52A2A', '#000000', '#4682B4', '#556B2F',
    '#4B0082', '#B8860B', '#C0C0C0', '#CD5C5C', '#8B008B', '#FFD700',
    '#228B22', '#00008B'
]


# ----------------------------------------------------------------------
def get_session_info() -> Tuple[str, str, str, str]:
    """Extract the session configuration from the directory structure.

    The function derives the session name, the boxcar length, and the
    paths to the data, housekeeping and plot directories. It also creates
    the plot directory if it does not exist.

    Returns
    -------
    session_name : str
        The session name.
    path_data : str
        Path to the data directory.
    path_hk : str
        Path to the housekeeping data directory.
    path_plot : str
        Path to the plot directory.
    """
    # data directory
    dirpath = os.path.join("..", "..")

    session_name = os.path.basename(os.path.realpath(dirpath))

    path_data = os.path.join(dirpath, cst.dataDirName)
    path_hk = os.path.join(dirpath, cst.hkDirName)
    path_plot = os.path.join(dirpath, cst.plotDirName)

    return session_name, path_data, path_hk, path_plot


# ----------------------------------------------------------------------
def pulseShapingAnalysis(verbose: bool = False) -> None:
    """Plots dumps data in order o verify that the pulse shaping is as expected.

    Parameters
    ----------
    verbose : bool, optional
        If True, print the name of each read file. Default is False.

    Returns
    -------
    None
    """
    # session configuration
    session_name, data_path, hk_path, plot_path = get_session_info()
    
    gt.createdir(plot_path)


    # looking for the DMX modules with data files
    config = {"dir_path": os.path.dirname(data_path)}
    dmx_models = gt.get_dmx_models(config, cst.dataDirName)
    if len(dmx_models) == 0:
        raise ValueError("Error, no data files found in this session !")

    xlabel = 'Samples'
    ylabel = 'Error signal Dump (ADU)'

    x_min = 0
    x_max = 60

    for dmx_model_name in dmx_models:
        # looking for DEMUX identifiers (board, model, firmware)
        try:
            _, _, fw_version = rddt.read_fwVersion_dmxModel(
                hk_path, dmx_model_name)
        except ValueError as err:
            print("  " + str(err) + " for module " + dmx_model_name)
            continue

        # checking the presence of data files for this module
        dump_files = rddt.find_dump_files(data_path, dmx_model_name)
        if len(dump_files) == 0:
            print("  Error, no data files found for module "
                  + dmx_model_name + " !")
            continue

        if verbose:
            gt.print_line_str()
            print("/ Pulse shaping test ")
            print("/ Test session name:   " + session_name)
            gt.print_line_str()
            print("/ DEMUX module:        " + dmx_model_name)
            print("/ Firmware version:     {0:}".format(fw_version))
            gt.print_line_str()
            print("\n")

        # #######
        # Processing the dumps
        # #######

        # searching dump files
        files = rddt.find_dump_files(data_path, dmx_model_name)

        # reading and averaging the dumps
        dump = np.zeros((cst.nColPerDemux, 2 * cst.nSamplesPerRow * cst.muxFactor))
        for file in files:
            col_dumps, _ = rddt.read_dump_from_hdf5(
                os.path.join(data_path, file))
            dump += col_dumps
        dump /= len(files)

        for col_id in range(cst.nColPerDemux):
            plot_file_name = os.path.join(
                plot_path,
                '{0:}_pulse_shaping_col{1:}.png'.format(
                    dmx_model_name, col_id))
            sup_title = 'Test of pulse shaping function\n' + dmx_model_name + ', column {0:}\n'.format(col_id) + session_name

            fig = plt.figure(figsize=(9, 7))
            plt.suptitle(sup_title)

            # doing the plots
            ax1 = fig.add_subplot(2, 1, 1)
            ax1.plot(dump[col_id, :], color='b', label='Dump data')
            ax1.set_xlabel(xlabel)
            ax1.set_ylabel(ylabel)
            ax2 = fig.add_subplot(2, 1, 2)
            ax2.plot(dump[col_id, x_min:x_max], color='b', linewidth=0.5, marker='o', markersize=5, label='Zoom')
            ax2.set_xlabel(xlabel)
            ax2.set_ylabel(ylabel)

            fig.tight_layout()

            plt.savefig(plot_file_name, dpi=300, bbox_inches='tight')
            if verbose:
                print("results plotted in file " + plot_file_name)
