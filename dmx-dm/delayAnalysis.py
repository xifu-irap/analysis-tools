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
#  delayAnalysis.py
#
# ---------------------------------------------------------------------------------

# imports
import os
import re
from typing import Tuple

import matplotlib.pyplot as plt
import numpy as np

import constants as cst
import general_tools as gt
import readData as rddt

X_ZOOM = 49

COLORS = [
    '#FF0000', '#0000FF', '#006400', '#FFA500', '#800080', '#008B8B',
    '#8B0000', '#696969', '#A52A2A', '#000000', '#4682B4', '#556B2F',
    '#4B0082', '#B8860B', '#C0C0C0', '#CD5C5C', '#8B008B', '#FFD700',
    '#228B22', '#00008B'
]
NB_COL = len(COLORS)


# ----------------------------------------------------------------------
def detect_rising_edge(sig: np.ndarray) -> int:
    """Detect the position of the first rising edge of a signal.

    Parameters
    ----------
    sig : np.ndarray
        One-dimensional signal array.

    Returns
    -------
    int
        Index of the first sample above the rising edge threshold.
    """
    diff = sig[1:] - sig[:-1]
    threshold = diff.min() + (diff.max() - diff.min()) * 0.75
    i_rising_edge = np.where(diff > threshold)[0][0]
    return i_rising_edge


# ----------------------------------------------------------------------
def get_session_info() -> Tuple[str, str, str, str]:
    """Extract the paths of the session directories.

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
    dir_path = os.path.join("..", "..")
    path_hk = os.path.join(dir_path, cst.hkDirName)
    path_data = os.path.join(dir_path, cst.dataDirName)
    path_plot = os.path.join(dir_path, cst.plotDirName)
    gt.createdir(path_plot)
    session_name = os.path.basename(os.path.realpath(dir_path))
    return session_name, path_data, path_hk, path_plot


# ----------------------------------------------------------------------
def delayAnalysis(test_type: str, nb_steps_max: int = 0,
                  verbose: bool = False) -> None:
    """Characterize the delay compensation of the feedback or OFCO signals.

    The DEMUX modules to process are determined from the data files located
    in the data directory. The processing is repeated for each module found:
    the dump files of the module are read and the results are plotted in the
    /PLOTS directory of the session.

    Parameters
    ----------
    test_type : str
        Type of the delay test: "FDBK-DELAY-----" or "OFCOMUX-DELAY--".
    nb_steps_max : int, optional
        Maximum number of delay steps to plot. If 0, all the steps are
        plotted (default is 0).
    verbose : bool, optional
        If True, print some information during the processing
        (default is False).

    Returns
    -------
    None
    """
    match test_type:
        case "FDBK-DELAY-----":
            test_name = "FEEDBACK DELAY"
            file_name = "fdbkDelay_"
            index_step = 1
        case "OFCOMUX-DELAY--":
            test_name = "OFCO-MUX DELAY"
            file_name = "ofcoMuxDelay_"
            index_step = 1
        case _:
            raise ValueError(
                "Unknown test type: {0!r}".format(test_type))

    # session configuration
    session_name, data_path, hk_path, plot_path = get_session_info()

    # looking for the DMX modules with data files
    config = {"dir_path": os.path.dirname(data_path)}
    dmx_models = gt.get_dmx_models(config, cst.dataDirName)
    if len(dmx_models) == 0:
        raise ValueError("Error, no data files found in this session !")

    # looking for test configuration parameters
    split = re.split(r'[_-]+', session_name)
    start_str = split[-2]
    end_str = split[-1]
    start = int(start_str[1:])
    if start_str[0] == "M":
        start *= -1
    end = int(end_str[1:])
    if end_str[0] == "M":
        end *= -1
    nb_steps_tot = (end - start) / index_step + 1

    # limitation of the number of steps
    if nb_steps_max != 0:
        nb_steps = nb_steps_max
    else:
        nb_steps = int(nb_steps_tot)

    xlabel = 'Time (ns)'

    for dmx_model_name in dmx_models:
        # looking for DEMUX identifiers (board, model, firmware)
        try:
            dmx_model, board_id, fw_version = rddt.read_fwVersion_dmxModel(
                hk_path, dmx_model_name)
        except ValueError as err:
            print("  " + str(err) + " for module " + dmx_model_name)
            continue

        # checking the presence of dump files for this module
        dump_files = rddt.find_dump_files(data_path, dmx_model_name)
        if len(dump_files) == 0:
            print("  Error, no delay data files found for module "
                  + dmx_model_name + " !")
            continue

        if verbose:
            gt.print_line_str()
            print("/ " + test_name + " test ")
            print("/ Test session name:   " + session_name)
            gt.print_line_str()
            print("/ DEMUX module:        " + dmx_model_name)
            print("/ Firmware version:     {0:}".format(fw_version))
            gt.print_line_str()
            print("\n")

        for col_id in range(cst.nColPerDemux):
            plot_file_name = os.path.join(
                plot_path,
                dmx_model_name + '_' + file_name
                + 'col{0:}.png'.format(col_id))
            ylabel = 'Dump of error signal (ADU)'

            files = rddt.find_dump_files(data_path, dmx_model_name)
            files = np.sort(files)

            if len(files) != nb_steps_tot:
                raise ValueError(
                    'Wrong number of files ({0:} instead of {1:})'.format(
                        len(files), int(nb_steps_tot)))

            # searching the position of the first rise
            col_dumps, _ = rddt.read_dump_from_hdf5(
                os.path.join(data_path, files[0]))
            rise_pos = detect_rising_edge(col_dumps[col_id, :])

            fig = plt.figure(figsize=(12, 10))
            ax1 = fig.add_subplot(2, 1, 1)  # global plot
            ax2 = fig.add_subplot(2, 1, 2)  # zoom plot

            plt.suptitle(
                "Characterisation of the " + test_name
                + " compensation (column {0:})\n".format(col_id)
                + '(' + dmx_model_name + ', ' + session_name + ')')

            x_time = (np.arange(2 * cst.nSamplesPerRow * cst.muxFactor)
                      * 1e9 / cst.fSamp)

            for i, file in enumerate(files[:nb_steps]):
                col_dumps, _ = rddt.read_dump_from_hdf5(
                    os.path.join(data_path, file))

                # doing plot
                setting = start + i * index_step
                if setting == 0:
                    linewidth = 4
                else:
                    linewidth = 2
                setting_ns = int(setting * 1e9 / cst.fSamp)
                lbl = 'Delay = {0:2d} ns'.format(setting_ns)

                ax1.plot(x_time, col_dumps[col_id, :],
                         color=COLORS[i % NB_COL], label=lbl,
                         linewidth=1)
                ax2.plot(x_time, col_dumps[col_id, :],
                         color=COLORS[i % NB_COL], label=lbl,
                         linewidth=linewidth)

            ax1.set_ylabel(ylabel)
            ax1.set_xlabel(xlabel)

            x1_max = (2 * cst.nSamplesPerRow * cst.muxFactor
                      * 1e9 / cst.fSamp)

            # definition of the major and minor intervals for the grid
            ax1.set_xticks(np.arange(0, x1_max, 4096))
            ax1.set_xticks(np.arange(0, x1_max, 512), minor=True)

            # activation of the major and minor grids
            ax1.grid(which='major', linestyle='-', linewidth='0.6',
                     color='black')
            ax1.grid(which='minor', linestyle='--', linewidth='0.4',
                     color='gray')

            if test_type != "OFCODAC-DELAY--":
                x2_min = rise_pos * 1e9 / cst.fSamp
                x2_max = (rise_pos + X_ZOOM - 1) * 1e9 / cst.fSamp
                ax2.set_ylabel(ylabel)
                ax2.set_xlabel(xlabel)
                ax2.legend(loc='upper right')
                ax2.set_xlim([x2_min, x2_max])
                ax2.set_xticks(np.arange(x2_min, x2_max, 64))
                ax2.set_xticks(np.arange(x2_min, x2_max, 8), minor=True)
                ax2.grid(which='major', linestyle='-', linewidth='0.6',
                         color='black')
                ax2.grid(which='minor', linestyle='--', linewidth='0.4',
                         color='gray')

            fig.tight_layout()

            plt.savefig(plot_file_name, dpi=300, bbox_inches='tight')
            if verbose:
                print("results plotted in file " + plot_file_name)
