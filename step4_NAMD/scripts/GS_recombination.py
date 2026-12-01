from pathlib import Path

import h5py
import numpy as np
import matplotlib.pyplot as plt

from scipy.optimize import curve_fit
from matplotlib.ticker import FormatStrFormatter
from libra_py import units

%matplotlib inline


# ============================================================
# SETTINGS
# ============================================================

BASE_DIR = Path(
    "/projects/academic/alexeyak/miguelrecio/TiO2/TiO2_16"
)

HYDRATIONS = [0, 2, 4, 6, 8]
TEMPERATURES = [100, 300]
METHODS = ["FSSH", "MSDM"]

ICONDS = range(0, 1000, 50)

COLORS = {
    "FSSH": "red",
    "MSDM": "blue",
}

XMAX = 2000


# ============================================================
# FIXED BETA VALUES — PBE+U
# ============================================================

BETAS = {

    (0, 100, "FSSH"): 3.178,
    (0, 100, "MSDM"): 1.482,
    (0, 300, "FSSH"): 3.132,
    (0, 300, "MSDM"): 1.671,

    (2, 100, "FSSH"): 2.781,
    (2, 100, "MSDM"): 1.135,
    (2, 300, "FSSH"): 3.367,
    (2, 300, "MSDM"): 1.634,

    (4, 100, "FSSH"): 2.982,
    (4, 100, "MSDM"): 1.769,
    (4, 300, "FSSH"): 2.702,
    (4, 300, "MSDM"): 1.562,

    (6, 100, "FSSH"): 3.192,
    (6, 100, "MSDM"): 1.684,
    (6, 300, "FSSH"): 3.121,
    (6, 300, "MSDM"): 1.503,

    (8, 100, "FSSH"): 3.208,
    (8, 100, "MSDM"): 1.526,
    (8, 300, "FSSH"): 3.519,
    (8, 300, "MSDM"): 1.846,
}


# ============================================================
# RECOMBINATION MODEL
# ============================================================

def recombination_function(t, tau, beta):

    return 1.0 - np.exp(
        -(t / tau) ** beta
    )


# ============================================================
# DIRECTORY
# ============================================================

def get_step4_directory(hydration, temperature):

    return (
        BASE_DIR
        / f"H2O_{hydration}"
        / "pbeU"
        / f"{temperature}K"
        / "step3"
        / "step4"
        / "newresults"
        / "NAC-based"
    )


# ============================================================
# LOAD ONE TRAJECTORY
# ============================================================

def load_trajectory(
    hydration,
    temperature,
    method,
    icond,
):

    path = (
        get_step4_directory(
            hydration,
            temperature
        )
        / f"{method}_icond_{icond}"
        / "mem_data.hdf"
    )

    with h5py.File(path, "r") as f:

        population = np.asarray(
            f["sh_pop_adi/data"][:, 0]
        ).real.squeeze()

        time = (
            np.asarray(
                f["time/data"][:]
            )
            .real
            .squeeze()
            * units.au2fs
        )

    n = min(
        len(time),
        len(population)
    )

    return (
        time[:n],
        population[:n]
    )


# ============================================================
# ANALYSE ONE METHOD
# ============================================================

def analyse_method(
    hydration,
    temperature,
    method,
):

    beta = BETAS[
        hydration,
        temperature,
        method
    ]

    taus = []

    populations = []
    times = []


    for icond in ICONDS:

        try:

            time, pop = load_trajectory(
                hydration,
                temperature,
                method,
                icond
            )

        except FileNotFoundError:

            continue


        populations.append(
            pop
        )

        times.append(
            time
        )


        def fit_function(t, tau):

            return recombination_function(
                t,
                tau,
                beta
            )


        try:

            popt, _ = curve_fit(
                fit_function,
                time,
                pop,
                bounds=(
                    [0.0],
                    [np.inf]
                )
            )

        except RuntimeError:

            continue


        tau = popt[0]


        fitted = fit_function(
            time,
            tau
        )


        ss_res = np.sum(
            (pop - fitted) ** 2
        )

        ss_tot = np.sum(
            (pop - np.mean(pop)) ** 2
        )


        if ss_tot == 0:
            continue


        r2 = (
            1.0
            - ss_res / ss_tot
        )


        if r2 > 0.0:

            taus.append(
                tau
            )


    taus = np.asarray(
        taus
    )


    if len(taus) == 0:

        raise RuntimeError(
            f"No valid fits: "
            f"m={hydration}, "
            f"T={temperature}, "
            f"{method}"
        )


    # Same statistics as original analysis
    tau_mean = np.mean(
        taus
    )

    tau_error = (
        1.96
        * np.std(taus)
        / np.sqrt(len(taus))
    )


    # Common length for displaying raw trajectories
    common_length = min(
        len(pop)
        for pop in populations
    )

    data_time = (
        times[0][
            :common_length
        ]
    )

    populations = np.array([
        pop[:common_length]
        for pop in populations
    ])


    # Extended fitted curve
    fit_time = np.linspace(
        0,
        XMAX,
        XMAX + 1
    )

    fit_curve = recombination_function(
        fit_time,
        tau_mean,
        beta
    )


    fit_at_xmax = recombination_function(
        XMAX,
        tau_mean,
        beta
    )


    print(
        f"m={hydration} | "
        f"{temperature} K | "
        f"{method}: "
        f"{tau_mean/1000:.1f} ± "
        f"{tau_error/1000:.1f} ps"
    )


    return {
        "time": data_time,
        "populations": populations,
        "fit_time": fit_time,
        "fit_curve": fit_curve,
        "fit_at_xmax": fit_at_xmax,
        "tau": tau_mean,
        "tau_error": tau_error,
    }


# ============================================================
# FIGURE
# ============================================================

def make_recombination_figure():

    fig, axes = plt.subplots(
        5,
        2,
        figsize=(10, 14),
        sharex=True,
        sharey=False,
    )


    # Column titles
    axes[0, 0].set_title(
        "100 K",
        fontsize=18,
        fontweight="bold"
    )

    axes[0, 1].set_title(
        "300 K",
        fontsize=18,
        fontweight="bold"
    )


    for row, hydration in enumerate(
        HYDRATIONS
    ):

        for col, temperature in enumerate(
            TEMPERATURES
        ):

            ax = axes[
                row,
                col
            ]

            ymax_values = []


            # =================================================
            # FSSH + mSDM
            # =================================================

            for method in METHODS:

                result = analyse_method(
                    hydration,
                    temperature,
                    method
                )


                color = COLORS[
                    method
                ]


                # Individual trajectories:
                # only simulated interval
                for population in result[
                    "populations"
                ]:

                    ax.step(
                        result["time"],
                        population,
                        where="post",
                        color=color,
                        linewidth=0.5,
                        alpha=0.025,
                        zorder=1,
                    )


                # Fitted / extrapolated curve
                ax.plot(
                    result["fit_time"],
                    result["fit_curve"],
                    color=color,
                    linewidth=2.2,
                    label=method,
                    zorder=5,
                )


                ymax_values.append(
                    result[
                        "fit_at_xmax"
                    ]
                )


            # =================================================
            # AXES
            # =================================================

            ax.set_xlim(
                0,
                XMAX
            )


            # Exact requested Y range:
            # 0 -> 1.05 * largest fit at XMAX
            ymax = (
                1.05
                * max(
                    ymax_values
                )
            )

            ax.set_ylim(
                0,
                ymax
            )


            # Two decimals
            ax.yaxis.set_major_formatter(
                FormatStrFormatter(
                    "%.2f"
                )
            )


            # Special ticks:
            # m = 2, 100 K
            if (
                hydration == 2
                and temperature == 100
            ):

                ax.set_yticks(
                    [
                        0.00,
                        0.01,
                        0.02
                    ]
                )


            # =================================================
            # HYDRATION LABEL — CENTER LEFT
            # =================================================

            ax.text(
                0.05,
                0.50,
                rf"$m={hydration}$",
                transform=ax.transAxes,
                ha="left",
                va="center",
                fontsize=15,
            )


            # =================================================
            # AXIS LABELS
            # =================================================

            if col == 0:

                ax.set_ylabel(
                    "GS population",
                    fontsize=15,
                )


            if row == 4:

                ax.set_xlabel(
                    "Time (fs)",
                    fontsize=15,
                )


            ax.tick_params(
                axis="both",
                which="major",
                labelsize=12,
            )


            # Legend only once
            if (
                row == 0
                and col == 0
            ):

                ax.legend(
                    loc="upper left",
                    fontsize=13,
                    frameon=True,
                )


    # ========================================================
    # SPACING
    # ========================================================

    fig.subplots_adjust(
        left=0.11,
        right=0.98,
        bottom=0.06,
        top=0.97,
        hspace=0.22,

        # More space between 100 K and 300 K
        wspace=0.22,
    )


    plt.show()


# ============================================================
# RUN
# ============================================================

make_recombination_figure()