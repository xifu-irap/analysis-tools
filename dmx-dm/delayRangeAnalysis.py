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
#  delayRangeAnalysis.py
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
def delayRangeAnalysis(test_type: str, verbose: bool = False) -> None:
    """Characterize the delay compensation range of the DEMUX.

    The DEMUX modules to process are determined from the data files located
    in the data directory. The processing is repeated for each module found:
    the dump files of the module are read and the results are plotted in the
    /PLOTS directory of the session.

    Parameters
    ----------
    test_type : str
        Type of the delay test: "FDBK-DELAY-----" or "OFCOMUX-DELAY--".
    verbose : bool, optional
        If True, print some information during the processing
        (default is False).

    Returns
    -------
    None
    """
    match test_type:
        case "FDBK-DELAY-----":
            test_name = "FEEDBACK DELAY RANGE"
            name = "fdbkDelay_range"
            xlabel = 'Feedback delay (ADU)'
        case "OFCOMUX-DELAY--":
            test_name = "OFCO-MUX DELAY RANGE"
            name = "ofcoMuxDelay_range"
            xlabel = 'Ofco MUX delay (ADU)'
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
    nb_steps = end - start + 1

    ylabel = 'Dump delay wrt to the first one (ns)'

    for dmx_model_name in dmx_models:
        # looking for DEMUX identifiers (board, model, firmware)
        try:
            _, _, fw_version = rddt.read_fwVersion_dmxModel(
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

        for colid in range(cst.nColPerDemux):
            plot_file_name = os.path.join(
                plot_path,
                dmx_model_name + '_' + name
                + '_col{0:}.png'.format(colid))

            files = rddt.find_dump_files(data_path, dmx_model_name)
            files = np.sort(files)

            if len(files) != nb_steps:
                raise ValueError(
                    'Wrong number of files ({0:} instead of {1:})'.format(
                        len(files), nb_steps))

            fig = plt.figure(figsize=(8, 7))
            ax1 = fig.add_subplot(2, 1, 1)  # global plot
            ax2 = fig.add_subplot(2, 1, 2)  # step size plot
            plt.suptitle(
                "Characterisation of the " + test_name
                + " compensation (column {0:})\n".format(colid)
                + '(' + dmx_model_name + ', ' + session_name + ')')

            edge_position = np.zeros(nb_steps)

            for index, file in enumerate(files):
                col_dumps, _ = rddt.read_dump_from_hdf5(
                    os.path.join(data_path, file))

                # shifting the search by index to avoid side effects
                edge_position[index] = index + detect_rising_edge(
                    col_dumps[colid, index:])

            # using the first dump as a reference
            edge_position -= edge_position[0]
            # converting the edge position in time
            edge_position = edge_position / cst.fSamp * 1e9
            x = np.arange(nb_steps) + start

            # doing plot
            ax1.scatter(x, edge_position, s=0.2)
            ax1.set_xlabel(xlabel)
            ax1.set_ylabel(ylabel)

            frame_duration = (cst.nPixPerCol * cst.nSamplesPerRow
                              / cst.fSamp * 1e9)
            step_size = ((edge_position[1:] - edge_position[:-1])
                         % frame_duration)
            ax2.scatter(x[:-1], step_size, s=0.2)
            ax2.set_ylim([step_size.min() - 1, step_size.max() + 1])
            ax2.set_xlabel(xlabel)
            ax2.set_ylabel("Size of steps % Frame duration (ns)")
            fig.tight_layout()

            plt.savefig(plot_file_name, dpi=300, bbox_inches='tight')
            if verbose:
                print("results plotted in file " + plot_file_name)
