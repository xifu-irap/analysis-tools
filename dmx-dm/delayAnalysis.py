# ---------------------------------------------------------------------------------
# !/usr/bin/env python
# -*- coding: utf-8 -*-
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

"""Characterize the delay compensation of the feedback or OFCO signals."""

import os
import re
from typing import Sequence, Tuple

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
        Index of the first sample above the rising edge threshold, or 0
        if no sample exceeds the threshold.
    """
    diff = sig[1:] - sig[:-1]
    if len(diff) == 0:
        return 0
    threshold = diff.min() + (diff.max() - diff.min()) * 0.75
    i_rising_edge = np.where(diff > threshold)[0]
    if len(i_rising_edge) == 0:
        return 0
    return int(i_rising_edge[0])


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
def plot_dumps(
    config: dict, files: Sequence[str], data_path: str,
    file_name_prefix: str, nb_steps_max: int = 20,
    verbose: bool = False,
) -> None:
    """Plot the dumps of the error signal for each delay step.

    The dump files are read from the data directory and the error signal
    of each column is plotted in a global view and in a zoom around the
    rising edge of the first dump. The results are saved in the /PLOTS
    directory of the session.

    Parameters
    ----------
    config : dict
        Configuration dictionary containing the keys "test_name",
        "dmx_model", "session_name", "start" and "nb_steps".
    files : Sequence[str]
        Sorted list of the dump file names of the module.
    data_path : str
        Path to the data directory.
    file_name_prefix : str
        Prefix of the plot file names.
    nb_steps_max : int, optional
        Maximum number of delay steps to plot. If 0, all the steps are
        plotted (default is 20).
    verbose : bool, optional
        If True, print some information during the processing
        (default is False).

    Returns
    -------
    None
    """
    xlabel = 'Time (ns)'
    ylabel = 'Dump of error signal (ADU)'
    x_time = (np.arange(2 * cst.nSamplesPerRow * cst.muxFactor)
              * 1e9 / cst.fSamp)

    if nb_steps_max == 0:
        nb_steps = config["nb_steps"]
    else:
        nb_steps = min(nb_steps_max, config["nb_steps"])

    for colid in range(cst.nColPerDemux):
        plot_file_name = file_name_prefix + '_zoom_col{0:}.png'.format(colid)

        # searching the position of the first rise
        col_dumps, _ = rddt.read_dump_from_hdf5(
            os.path.join(data_path, files[0]))
        rise_pos = detect_rising_edge(col_dumps[colid, :])

        fig = plt.figure(figsize=(12, 10))
        ax1 = fig.add_subplot(2, 1, 1)  # full range plot
        ax2 = fig.add_subplot(2, 1, 2)  # zoom plot

        plt.suptitle(
            'Characterisation of the ' + config["test_name"]
            + ' compensation, ' + config["dmx_model"]
            + ', column {0:}\n'.format(colid)
            + '\n' + config["session_name"])

        for i, file in enumerate(files[:nb_steps]):
            col_dumps, _ = rddt.read_dump_from_hdf5(
                os.path.join(data_path, file))

            # doing plot
            setting = config["start"] + i
            if setting == 0:
                linewidth = 4
            else:
                linewidth = 2
            setting_ns = int(setting * 1e9 / cst.fSamp)
            lbl = 'Delay = {0:2d} ns'.format(setting_ns)

            ax1.plot(x_time, col_dumps[colid, :],
                     color=COLORS[i % NB_COL], label=lbl, linewidth=1)
            ax2.plot(x_time, col_dumps[colid, :],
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
        plt.close(fig)
        if verbose:
            print("results plotted in file " + plot_file_name)


# ----------------------------------------------------------------------
def plot_delays(
    config: dict, files: Sequence[str], data_path: str,
    file_name_prefix: str, xlabel: str, verbose: bool = False,
) -> None:
    """Characterize the delay compensation range of the DEMUX.

    The rising edge of the error signal is detected in each dump file and
    its position is plotted for each delay step, together with the size of
    the steps with respect to the frame duration. The results are saved in
    the /PLOTS directory of the session.

    Parameters
    ----------
    config : dict
        Configuration dictionary containing the keys "test_name",
        "dmx_model" and "session_name".
    files : Sequence[str]
        Sorted list of the dump file names of the module.
    data_path : str
        Path to the data directory.
    file_name_prefix : str
        Prefix of the plot file names.
    xlabel : str
        Label of the x-axis.
    verbose : bool, optional
        If True, print some information during the processing
        (default is False).

    Returns
    -------
    None
    """
    ylabel = 'Dump delay wrt to the first one (ns)'

    edge_position = np.zeros((cst.nColPerDemux, len(files)))

    # reading data from dumps to detect edge position
    for index, file in enumerate(files):
        col_dumps, _ = rddt.read_dump_from_hdf5(
            os.path.join(data_path, file))

        for colid in range(cst.nColPerDemux):
            # shifting the search by index to avoid side effects
            edge_position[colid, index] = index + detect_rising_edge(
                col_dumps[colid, index:])

    # doing one plot per column
    for colid in range(cst.nColPerDemux):
        plot_file_name = file_name_prefix + '_range_col{0:}.png'.format(colid)

        fig = plt.figure(figsize=(10, 8))
        ax1 = fig.add_subplot(2, 1, 1)  # delay plot
        ax2 = fig.add_subplot(2, 1, 2)  # step size plot
        plt.suptitle(
            'Characterisation of the ' + config["test_name"]
            + ' compensation, ' + config["dmx_model"]
            + ', column {0:}\n'.format(colid)
            + '\n' + config["session_name"])

        # using the first dump as a reference
        edge_position[colid, :] -= edge_position[colid, 0]
        # converting the edge position in time
        edge_position[colid, :] = edge_position[colid, :] / cst.fSamp * 1e9
        start = 0
        x = np.arange(len(files)) + start

        # doing plot
        ax1.scatter(x, edge_position[colid, :], s=0.2)
        ax1.set_xlabel(xlabel)
        ax1.set_ylabel(ylabel)

        frame_duration = (cst.nPixPerCol * cst.nSamplesPerRow
                          / cst.fSamp * 1e9)
        step_size = ((edge_position[colid, 1:] - edge_position[colid, :-1])
                     % frame_duration)
        ax2.scatter(x[:-1], step_size, s=0.2)
        if len(step_size) > 0:
            ax2.set_ylim([step_size.min() - 1, step_size.max() + 1])
        ax2.set_xlabel(xlabel)
        ax2.set_ylabel("Size of steps % Frame duration (ns)")
        fig.tight_layout()

        plt.savefig(plot_file_name, dpi=300, bbox_inches='tight')
        plt.close(fig)
        if verbose:
            print("results plotted in file " + plot_file_name)


# ----------------------------------------------------------------------
def delay_analysis(
    test_type: str, nb_steps_max: int = 0, verbose: bool = False,
) -> None:
    """Characterize the delay compensation of the feedback or OFCO signals.

    The DEMUX modules to process are determined from the data files located
    in the data directory. The processing is repeated for each module found:
    the dump files of the module are read and the results are plotted in the
    /PLOTS directory of the session.

    Parameters
    ----------
    test_type : str
        Type of the delay test: "FDBK-DELAY-DMXA", "FDBK-DELAY-DMXB",
        "OFCO-DELAY-DMXA" or "OFCO-DELAY-DMXB".
    nb_steps_max : int, optional
        Maximum number of delay steps to plot. If 0, all the steps are
        plotted (default is 0).
    verbose : bool, optional
        If True, print some information during the processing
        (default is False).

    Returns
    -------
    None

    Raises
    ------
    ValueError
        If the test type is unknown, if no data file is found, or if the
        number of dump files of a module does not match the number of delay
        steps expected from the session name.
    """
    config = gt.get_config()

    match test_type:
        case "FDBK-DELAY-DMXA" | "FDBK-DELAY-DMXB":
            config["test_name"] = "FDBK DELAY"
            name = "fdbkDelay_"
            xlabel = 'Fdbk delay (ADU)'
        case "OFCO-DELAY-DMXA" | "OFCO-DELAY-DMXB":
            config["test_name"] = "OFCO DELAY"
            name = "ofcoDelay_"
            xlabel = 'Ofco delay (ADU)'
        case _:
            raise ValueError(
                "Unknown test type: {0!r}".format(test_type))

    # data directory
    data_path = os.path.join(config["dir_path"], cst.dataDirName)

    # creation of a directory for the plot files
    plot_path = os.path.join(config["dir_path"], cst.plotDirName)
    gt.createdir(plot_path)

    # looking for test configuration parameters
    split = re.split(r'[_-]+', config["session_name"])
    start_str = split[-2]
    end_str = split[-1]
    start = int(start_str[1:])
    if start_str[0] == "M":
        start *= -1
    end = int(end_str[1:])
    if end_str[0] == "M":
        end *= -1
    nb_steps = end - start + 1
    config["start"] = start
    config["nb_steps"] = nb_steps

    # looking for the DMX modules with data files
    dmx_models = gt.get_dmx_models(config, cst.dataDirName)
    if len(dmx_models) == 0:
        raise ValueError("Error, no data files found !")

    # processing of each module found
    for dmx_model in dmx_models:
        config["dmx_model"] = dmx_model

        # hk directory
        hk_path = os.path.join(config["dir_path"], cst.hkDirName)
        _, _, fw_version = rddt.read_fwVersion_dmxModel(
            hk_path, config["dmx_model"])

        if verbose:
            gt.print_line_str()
            print("/ " + config["test_name"] + " test ")
            print("/ Test session name:   " + config["session_name"])
            gt.print_line_str()
            print("/ DEMUX module:        " + config["dmx_model"])
            print("/ Firmware version:     {0:}".format(fw_version))
            gt.print_line_str()
            print("\n")

        # checking the presence of dump files for this module
        dump_files = rddt.find_dump_files(data_path, config["dmx_model"])
        if len(dump_files) != nb_steps:
            raise ValueError(
                'Wrong number of files ({0:} instead of {1:})'.format(
                    len(dump_files), int(nb_steps)))
        dump_files = np.sort(dump_files)

        file_name_prefix = os.path.join(
            plot_path, config["dmx_model"] + '_' + name)
        plot_delays(config, dump_files, data_path, file_name_prefix,
                    xlabel, verbose)
        plot_dumps(config, dump_files, data_path, file_name_prefix,
                   nb_steps_max, verbose)
        
# ----------------------------------------------------------------------