# pre_processing/load_library/tidal_benchmark_load_visualiser.py
"""Plot the tidal benchmark's load profiles. Run it as a script from the repository root, or call the function.

The plots label their lines with the ``matplotlib-label-lines`` package, which no extra of onedfem brings.
"""

import glob
import logging
import os
import sys

import numpy as np
import pandas as pd

from onedfem._extras import require_plot
from onedfem.pre_processing.parsing import parse_distributed_load

logger = logging.getLogger(__name__)

#: Where the profiles are, from the repository root.
DATA_DIRECTORY = "src/onedfem/pre_processing/load_library/load_profiles/tidal_benchmark/"


def extract_tsr(filename: str) -> int | None:
    """Tip speed ratio in a load profile's file name, or None (with a warning) without one."""
    try:
        return int(filename.split("TSR")[-1].split("_")[0])
    except Exception as e:
        logger.warning(f"Could not extract TSR from filename {filename}: {e}")
        return None


def plot_load_profiles(data_directory: str = DATA_DIRECTORY, hub_radius: float = 0.0) -> None:
    """Show forces and moments along the blade, one line per ``load_profile_TSR*_*.txt`` in ``data_directory``.

    ``hub_radius`` (m) is added to the positions along the blade, which start at its root.
    Raises ``FileNotFoundError`` when the directory has no such file.
    """
    require_plot()
    import matplotlib.pyplot as plt
    from labellines import labelLines

    data_directory = os.path.abspath(data_directory)
    files = glob.glob(os.path.join(data_directory, "load_profile_TSR*_*.txt"))
    if not files:
        raise FileNotFoundError(f"No files found. Check the directory path: {data_directory}")

    data_dict = {}
    for file in files:
        tsr = extract_tsr(file)
        if tsr is None:
            continue
        try:
            data = parse_distributed_load(file)
            df = pd.DataFrame(data, columns=["x", "y", "z", "F_x", "F_y", "F_z", "M_x", "M_y", "M_z"])
            df["x"] += hub_radius
            data_dict[tsr] = df
        except Exception as e:
            logger.error(f"Failed to parse data from file {file}: {e}")

    sorted_tsrs = sorted(data_dict.keys())

    fig, axes = plt.subplots(3, 2, figsize=(14, 12), sharex=True)

    force_components = ['F_x', 'F_y', 'F_z']
    moment_components = ['M_x', 'M_y', 'M_z']
    force_titles = ["Force in radial direction", "Force in flapwise direction", "Force in edgewise direction"]
    moment_titles = ["Moment around radial axis", "Moment around flapwise axis", "Moment around edgewise axis"]
    y_labels = [r"$F_x$ (N)", r"$F_y$ (N)", r"$F_z$ (N)", r"$M_x$ (Nm)", r"$M_y$ (Nm)", r"$M_z$ (Nm)"]

    for i in range(3):
        for tsr in sorted_tsrs:
            df = data_dict[tsr]
            axes[i, 0].plot(df['x'], df[force_components[i]], label=f'TSR {tsr}')
            axes[i, 1].plot(df['x'], df[moment_components[i]], label=f'TSR {tsr}')

        axes[i, 0].set_title(force_titles[i])
        axes[i, 0].set_ylabel(y_labels[i])
        axes[i, 1].set_title(moment_titles[i])
        axes[i, 1].set_ylabel(y_labels[i + 3])

        axes[i, 0].text(0.05, 0.95, r"$TSR = \Omega R (U_\infty)^{-1}$",
                       transform=axes[i, 0].transAxes, fontsize=10, verticalalignment='top')
        axes[i, 1].text(0.05, 0.95, r"$TSR = \Omega R (U_\infty)^{-1}$",
                       transform=axes[i, 1].transAxes, fontsize=10, verticalalignment='top')

        labelLines(axes[i, 0].get_lines(), zorder=2.5)
        labelLines(axes[i, 1].get_lines(), zorder=2.5)

    # Dynamic x-limits
    all_x_values = np.concatenate([df['x'].values for df in data_dict.values()])
    xmin, xmax = min(all_x_values), max(all_x_values)
    margin_x = 0.05 * (xmax - xmin)
    for ax in axes[:, 0]:
        ax.set_xlim(xmin - margin_x, xmax + margin_x)
    for ax in axes[:, 1]:
        ax.set_xlim(xmin - margin_x, xmax + margin_x)

    axes[-1, 0].set_xlabel(r"Radial Position $x$ (m)")
    axes[-1, 1].set_xlabel(r"Radial Position $x$ (m)")

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    try:
        plot_load_profiles()
    except FileNotFoundError as error:
        logger.error("%s", error)
        sys.exit(1)
