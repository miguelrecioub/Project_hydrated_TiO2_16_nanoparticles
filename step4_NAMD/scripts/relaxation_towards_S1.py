#!/usr/bin/env python3

from pathlib import Path
import re
import h5py
import numpy as np
import matplotlib.pyplot as plt

from scipy.optimize import curve_fit
from scipy.ndimage import uniform_filter1d
from matplotlib.ticker import FormatStrFormatter, MaxNLocator
from libra_py.units import au2ev, au2fs

%matplotlib inline


# ============================================================
# SETTINGS
# ============================================================

BASE_DIR = Path("/projects/academic/alexeyak/miguelrecio/TiO2/TiO2_16")
OUTPUT_DIR = Path("PBEU_relaxation_final")
OUTPUT_DIR.mkdir(exist_ok=True)

HYDRATIONS = [0, 2, 4, 6, 8]
METHODS = {"FSSH": "FSSH", "mSDM": "MSDM"}
ICONDS = range(0, 1000, 50)

S1_INDEX = 1
S10_INDEX = 10
SMOOTHING_WINDOW = 50
XMAX = 1000

FIT_CONFIG = {
    100: {
        0: {"FSSH": ("stretched", 200), "mSDM": ("single", 150)},
        2: {"FSSH": ("stretched", 500), "mSDM": ("biexp", 800)},
        4: {"FSSH": ("biexp", 380), "mSDM": ("biexp", 180)},
        6: {"FSSH": ("biexp", 800), "mSDM": ("biexp", 1000)},
        8: {"FSSH": ("biexp", 600), "mSDM": ("biexp", 600)},
    },
    300: {
        0: {"FSSH": ("biexp", 300), "mSDM": ("biexp", 500)},
        2: {"FSSH": ("biexp", 80), "mSDM": ("biexp", 380)},
        4: {"FSSH": ("single", 180), "mSDM": ("biexp", 120)},
        6: {"FSSH": ("biexp", 1000), "mSDM": ("biexp", 1000)},
        8: {"FSSH": ("stretched", 500), "mSDM": ("biexp", 700)},
    },
}


# ============================================================
# INPUT
# ============================================================

def load_hvib_matrix(path):
    text = Path(path).read_text()

    if "(" not in text:
        return np.loadtxt(path, dtype=complex)

    pattern = re.compile(
        r"\(\s*"
        r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)"
        r"\s*,\s*"
        r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)"
        r"\s*\)"
    )

    pairs = pattern.findall(text)

    values = np.array([
        float(r.replace("D", "E").replace("d", "e"))
        + 1j * float(i.replace("D", "E").replace("d", "e"))
        for r, i in pairs
    ])

    n = int(np.sqrt(len(values)))
    return values.reshape(n, n)


def load_adiabatic_energies(directory):
    files = sorted(
        directory.glob("hvib_adi_*.txt"),
        key=lambda x: int(x.stem.split("_")[-1]),
    )

    return np.array([
        np.real(np.diag(load_hvib_matrix(file)))
        for file in files
    ]) * au2ev


def load_relaxation(step4_dir, method, energies):
    trajectories = []
    times = []
    nframes = len(energies)

    for icond in ICONDS:
        path = step4_dir / f"{method}_icond_{icond}" / "mem_data.hdf"

        if not path.exists():
            continue

        with h5py.File(path, "r") as f:
            pop = np.asarray(f["sh_pop_adi/data"]).real
            time = np.asarray(f["time/data"]).real.squeeze() * au2fs

        nsteps = min(len(time), len(pop))
        pop = pop[:nsteps]
        time = time[:nsteps]

        idx = (icond + np.arange(nsteps)) % nframes
        current_energies = energies[idx]

        nstates = min(pop.shape[1], current_energies.shape[1])

        total_energy = np.sum(
            pop[:, :nstates] * current_energies[:, :nstates],
            axis=1,
        )

        trajectories.append(total_energy)
        times.append(time)

    nsteps = min(len(x) for x in trajectories)

    trajectories = np.array([
        x[:nsteps]
        for x in trajectories
    ])

    return times[0][:nsteps], trajectories.mean(axis=0)


# ============================================================
# FIT MODELS
# ============================================================

def single_exp(t, tau, E0, E1):
    return E1 + (E0 - E1) * np.exp(-t / tau)


def stretched_exp(t, tau, beta, E0, E1):
    return E1 + (E0 - E1) * np.exp(-(t / tau) ** beta)


def biexp(t, A1, tau1, A2, tau2, E1):
    return (
        E1
        + A1 * np.exp(-t / tau1)
        + A2 * np.exp(-t / tau2)
    )


def fit_relaxation(time, energy, E_S10, E_S1, fit_type, cutoff):
    mask = (time <= cutoff) & np.isfinite(energy)
    tfit = time[mask]
    yfit = energy[mask]

    if fit_type == "single":

        def model(t, tau):
            return single_exp(t, tau, E_S10, E_S1)

        popt, pcov = curve_fit(
            model,
            tfit,
            yfit,
            p0=[100.0],
            bounds=([0.01], [10000.0]),
            maxfev=50000,
        )

        tau = popt[0]
        tau_err = np.sqrt(np.diag(pcov))[0]
        fit_curve = model(time, tau)


    elif fit_type == "stretched":

        def model(t, tau, beta):
            return stretched_exp(t, tau, beta, E_S10, E_S1)

        popt, pcov = curve_fit(
            model,
            tfit,
            yfit,
            p0=[100.0, 0.8],
            bounds=([0.01, 0.01], [10000.0, 1.0]),
            maxfev=50000,
        )

        tau = popt[0]
        tau_err = np.sqrt(np.diag(pcov))[0]
        fit_curve = model(time, *popt)


    elif fit_type == "biexp":

        delta_E = E_S10 - E_S1

        def model(t, A1, tau1, A2, tau2):
            return biexp(t, A1, tau1, A2, tau2, E_S1)

        popt, pcov = curve_fit(
            model,
            tfit,
            yfit,
            p0=[0.7 * delta_E, 50.0, 0.3 * delta_E, 500.0],
            bounds=(
                [-2.0, 0.01, -2.0, 0.01],
                [2.0, 10000.0, 2.0, 10000.0],
            ),
            maxfev=100000,
        )

        A1, tau1, A2, tau2 = popt
        errors = np.sqrt(np.diag(pcov))
        tau1_err, tau2_err = errors[1], errors[3]

        if tau1 > tau2:
            A1, A2 = A2, A1
            tau1, tau2 = tau2, tau1
            tau1_err, tau2_err = tau2_err, tau1_err

        tau = tau1
        tau_err = tau1_err
        fit_curve = biexp(time, A1, tau1, A2, tau2, E_S1)

    else:
        raise ValueError(f"Unknown fit type: {fit_type}")

    return tau, tau_err, fit_curve


# ============================================================
# TICK FORMAT
# ============================================================

def format_y_ticks(ax, fig):
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))

    for nbins in range(5, 1, -1):
        ax.yaxis.set_major_locator(MaxNLocator(nbins=nbins))
        fig.canvas.draw()

        labels = [f"{tick:.2f}" for tick in ax.get_yticks()]

        if len(labels) == len(set(labels)):
            break


# ============================================================
# FIGURE
# ============================================================

def make_temperature_figure(temperature):
    fig, axes = plt.subplots(
        5,
        2,
        figsize=(12, 18),
        sharex=True,
    )

    axes[0, 0].set_title("FSSH", fontsize=18, fontweight="bold", pad=12)
    axes[0, 1].set_title("mSDM", fontsize=18, fontweight="bold", pad=12)

    for row, hydration in enumerate(HYDRATIONS):

        root = (
            BASE_DIR
            / f"H2O_{hydration}"
            / "pbeU"
            / f"{temperature}K"
            / "step3"
        )

        step3_dir = root / "newprotocol" / "newresults"
        step4_dir = root / "step4" / "newresults" / "NAC-based"

        energies = load_adiabatic_energies(step3_dir)

        E_S1 = np.mean(energies[:, S1_INDEX])
        E_S10 = np.mean(energies[:, S10_INDEX])

        for col, (method_name, method_dir) in enumerate(METHODS.items()):

            time, mean_energy = load_relaxation(
                step4_dir,
                method_dir,
                energies,
            )

            fit_type, cutoff = FIT_CONFIG[temperature][hydration][method_name]

            tau, tau_err, fit_curve = fit_relaxation(
                time,
                mean_energy,
                E_S10,
                E_S1,
                fit_type,
                cutoff,
            )

            print(
                f"{temperature} K | m={hydration} | {method_name} | "
                f"{fit_type} | tau = {tau:.2f} ± {tau_err:.2f} fs"
            )

            smooth = uniform_filter1d(
                mean_energy,
                size=SMOOTHING_WINDOW,
                mode="nearest",
            )

            ax = axes[row, col]

            ax.plot(
                time,
                mean_energy,
                linewidth=0.8,
                alpha=0.25,
                label="Raw average",
            )

            ax.plot(
                time,
                smooth,
                linewidth=2.2,
                label=r"$\langle E(t)\rangle$",
            )

            ax.plot(
                time,
                fit_curve,
                "--",
                linewidth=2.0,
                label="Fit",
            )

            ax.axhline(
                E_S10,
                linestyle=":",
                linewidth=1.2,
                label=r"$\langle E_{S_{10}}\rangle$",
            )

            ax.axhline(
                E_S1,
                linestyle=":",
                linewidth=1.2,
                color="black",
                label=r"$\langle E_{S_1}\rangle$",
            )

            ax.axvline(
                cutoff,
                linestyle="--",
                linewidth=0.8,
                alpha=0.4,
            )

            ax.text(
                0.97,
                0.92,
                rf"$m={hydration}$",
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=16,
                fontweight="bold",
            )

            ax.set_xlim(0, XMAX)

            mask = (time <= XMAX) & np.isfinite(smooth)

            yvals = np.concatenate([
                smooth[mask],
                [E_S10, E_S1],
            ])

            ymin = yvals.min()
            ymax = yvals.max()
            padding = 0.07 * (ymax - ymin)

            ax.set_ylim(
                ymin - padding,
                ymax + padding,
            )

            format_y_ticks(ax, fig)

            ax.tick_params(
                axis="both",
                which="major",
                labelsize=14,
            )

            if col == 0:
                ax.set_ylabel(
                    "Average excitation energy (eV)",
                    fontsize=15,
                )

            if row == 4:
                ax.set_xlabel(
                    "Time (fs)",
                    fontsize=16,
                )

             Optional legend
            
             if row == 0:
                 ax.legend(
                     frameon=False,
                     fontsize=9,
                     loc="upper center",
                     bbox_to_anchor=(0.5, 0.99),
                     labelspacing=0.3,
                     handlelength=2.0,
                 )


    fig.subplots_adjust(
        left=0.10,
        right=0.98,
        bottom=0.06,
        top=0.96,
        hspace=0.18,
        wspace=0.24,
    )


    pdf_file = OUTPUT_DIR / f"PBEU_relaxation_{temperature}K_5x2.pdf"
    png_file = OUTPUT_DIR / f"PBEU_relaxation_{temperature}K_5x2.png"

    fig.savefig(
        pdf_file,
        bbox_inches="tight",
    )

    fig.savefig(
        png_file,
        dpi=400,
        bbox_inches="tight",
    )

    print(f"Saved: {pdf_file.resolve()}")
    print(f"Saved: {png_file.resolve()}")

    plt.show()


# ============================================================
# RUN
# ============================================================

make_temperature_figure(100)
make_temperature_figure(300)