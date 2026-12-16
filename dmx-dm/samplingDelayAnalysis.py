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
#  samplingDelayAnalysis.py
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
def get_session_info() -> Tuple[str, int, str, str, str]:
    """Extract the session configuration from the directory structure.

    The function derives the session name, the boxcar length, and the
    paths to the data, housekeeping and plot directories. It also creates
    the plot directory if it does not exist.

    Returns
    -------
    session_name : str
        The session name.
    bxl : int
        The boxcar length extracted from the session name.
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

    # looking for the boxcar length in the session name
    index_bxl = session_name.find("BXL") + len("BXL")
    bxl = int(session_name[index_bxl])

    path_data = os.path.join(dirpath, cst.dataDirName)
    path_hk = os.path.join(dirpath, cst.hkDirName)
    path_plot = os.path.join(dirpath, cst.plotDirName)
    gt.createdir(path_plot)

    return session_name, bxl, path_data, path_hk, path_plot


# ----------------------------------------------------------------------
def samplingDelayAnalysis(verbose: bool = False) -> None:
    """Analyze the sampling delay and the boxcar length settings.

    The DEMUX modules to process are determined from the data files located
    in the data directory. The processing is repeated for each module found:
    the dump and the error data files of the module are read and the results
    are plotted in the /PLOTS directory of the session.

    Parameters
    ----------
    verbose : bool, optional
        If True, print the name of each read file. Default is False.

    Returns
    -------
    None
    """
    # session configuration
    session_name, bxl, data_path, hk_path, plot_path = get_session_info()

    # looking for the DMX modules with data files
    config = {"dir_path": os.path.dirname(data_path)}
    dmx_models = gt.get_dmx_models(config, cst.dataDirName)
    if len(dmx_models) == 0:
        raise ValueError("Error, no data files found in this session !")

    xlabel = 'Time (ns)'
    ylabel1 = 'Error signal Dump (ADU)'

    x_min = 0
    x_max = 320

    t = np.arange(2 * cst.nSamplesPerRow * cst.muxFactor) * 1e9 / cst.fSamp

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
            print("  Error, no sampling delay data files found for module "
                  + dmx_model_name + " !")
            continue

        if verbose:
            gt.print_line_str()
            print("/ Sampling delay and Boxcar length test ")
            print("/ Test session name:   " + session_name)
            gt.print_line_str()
            print("/ DEMUX module:        " + dmx_model_name)
            print("/ Firmware version:     {0:}".format(fw_version))
            gt.print_line_str()
            print("/ Box car length:       {0:} samples".format(bxl))
            gt.print_line_str()
            print("\n")

        for col_id in range(cst.nColPerDemux):
            plot_file_name = os.path.join(
                plot_path,
                'samplingDelay_{0:}_col{1:}_bxl{2:}.png'.format(
                    dmx_model_name, col_id, bxl))
            title1 = ('Column {0:}, nb of averaged samples = {1:}\n'
                      .format(col_id, bxl + 1)
                      + '(' + dmx_model_name + ', ' + session_name + ')')

            fig = plt.figure(figsize=(9, 7))
            plt.suptitle("Test of Sampling delay and boxcar length settings"
                         + " - " + dmx_model_name)

            # #######
            # Processing the dumps
            # #######

            # searching dump files
            files = rddt.find_dump_files(data_path, dmx_model_name)

            # reading and accumulating the dumps
            dump = np.zeros(2 * cst.nSamplesPerRow * cst.muxFactor)
            for file in files:
                col_dumps, _ = rddt.read_dump_from_hdf5(
                    os.path.join(data_path, file))
                dump += col_dumps[col_id, :]
            dump /= len(files)

            # simulating the impact of the boxcar
            dump_avg = dump.copy()
            for i in range(bxl):
                dump_avg += np.roll(dump, -1 * (i + 1))
            dump_avg /= (bxl + 1)

            # doing the plot
            ax1 = fig.add_subplot(1, 1, 1)
            ax1.plot(t, dump, color='k', label='Dump data')
            if bxl > 0:
                ax1.plot(t, dump_avg, ':', color='k',
                         label='Dump with moving average')

            # #######
            # Processing the error data files
            # #######

            # searching error files
            suffix = "_C{0:}.h5".format(col_id)
            files = [f for f in os.listdir(data_path)
                     if os.path.isfile(os.path.join(data_path, f))
                     and "SamplingDelay" in f
                     and f.startswith(dmx_model_name)
                     and f.endswith(suffix)]

            if len(files) != cst.nSamplesPerRow:
                raise ValueError(
                    'Wrong number of files ({0:} instead of {1:})'.format(
                        len(files), cst.nSamplesPerRow))

            # number of values (frames) to average over.
            # Each pixel has a constant value (+ noise) along this test.
            n_val = 256

            for index, file in enumerate(np.sort(files)):
                if verbose:
                    print("  {0:} > ".format(index) + file)

                col_data, _ = rddt.get_science_from_hdf5(
                    os.path.join(data_path, file))
                pix0 = col_data[0, :n_val].mean()

                # adding error data on the plot
                ax1.plot(t[index], pix0, 'o', color=COLORS[index],
                         label='Samp Delay = {0:} ns'.format(int(t[index])))

            ax1.set_ylabel(ylabel1)
            ax1.set_title(title1)
            ax1.set_xlabel(xlabel)
            ax1.legend(loc='upper right')
            ax1.set_xlim([x_min, x_max])

            # set the major grid spacing
            ax1.xaxis.set_major_locator(MultipleLocator(32))
            ax1.yaxis.set_major_locator(MultipleLocator(1000))

            # set the minor grid spacing
            ax1.xaxis.set_minor_locator(MultipleLocator(8))
            ax1.yaxis.set_minor_locator(MultipleLocator(500))

            # enable the major grid
            ax1.grid(True, which='major', linestyle='-', linewidth='0.8',
                     color='black')

            # enable the minor grid
            ax1.minorticks_on()
            ax1.grid(True, which='minor', linestyle=':', linewidth='0.5',
                     color='gray')

            fig.tight_layout()

            plt.savefig(plot_file_name, dpi=300, bbox_inches='tight')
            if verbose:
                print("results plotted in file " + plot_file_name)
