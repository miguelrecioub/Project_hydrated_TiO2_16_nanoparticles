#!/usr/bin/env python3

from pathlib import Path
import re

import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d


# ============================================================
# SETTINGS
# ============================================================

BASE_DIR = Path(
    "/projects/academic/alexeyak/miguelrecio/TiO2/TiO2_16"
)

LOG_DIR = (
    BASE_DIR
    / "H2O_0"
    / "100K"
    / "all_logfiles"
)

POWER_FILE = (
    BASE_DIR
    / "tio216_00_100.spectrum.dat"
)

START_STEP = 500
END_STEP = 1000

N_STATES = 10

# 0 = S1-S0
# 1 = S2-S0
# ...
STATE = 0

DT_FS = 1.0
TEMPERATURE = 100.0

# ACF / spectral-density parameters
MAX_CORR_FS = 500.0
TAU_DAMP = 100.0

WMAX_CM = 5000.0
DW_CM = 1.0

SMOOTH_SIGMA = 8

SYSTEM_NAME = "H2O_0_100K"
SYSTEM_LABEL = r"(TiO$_2$)$_{16}$(H$_2$O)$_0$, 100 K"
STATE_LABEL = rf"S$_{{{STATE + 1}}}$"


# ============================================================
# READ FINAL TDDFPT EXCITATION ENERGIES
# ============================================================

def read_excitation_energies(logfile):
    """
    Read final R-TDDFPT excitation energies from a CP2K logfile.

    The energies are already reported by CP2K in eV.
    """

    text = logfile.read_text()

    marker = "R-TDDFPT states of multiplicity"

    if marker not in text:
        raise ValueError(
            f"Final TDDFPT section not found in {logfile}"
        )

    # Keep only the final TDDFPT-results section
    section = text.split(marker)[-1]

    pattern = re.compile(
        r"TDDFPT\|\s+"
        r"(\d+)\s+"
        r"([+-]?\d+(?:\.\d+)?)\s+"
    )

    matches = pattern.findall(section)

    energies = np.array([
        float(energy)
        for state, energy in matches
        if 1 <= int(state) <= N_STATES
    ])

    return energies[:N_STATES]


# ============================================================
# AUTOCORRELATION FUNCTION
# ============================================================

def compute_acf(energy_series):
    """
    Compute biased autocorrelation function of the excitation-energy
    fluctuations.
    """

    fluctuations = (
        energy_series
        - np.mean(energy_series)
    )

    n = len(fluctuations)

    acf = np.correlate(
        fluctuations,
        fluctuations,
        mode="full"
    )[n - 1:]

    # Biased normalization
    acf /= n

    time_fs = (
        np.arange(n)
        * DT_FS
    )

    return time_fs, acf


# ============================================================
# SPECTRAL DENSITY
# ============================================================

def compute_spectral_density(time_fs, acf):
    """
    Compute spectral density:

        J(w) ~ beta * w * integral C(t) cos(wt) dt
    """

    mask = (
        time_fs
        <= MAX_CORR_FS
    )

    time = time_fs[mask]
    acf = acf[mask]

    # Exponential damping of the ACF
    acf_damped = (
        acf
        * np.exp(
            -time / TAU_DAMP
        )
    )

    # Frequency grid in cm^-1
    freq_cm = np.arange(
        0.0,
        WMAX_CM + DW_CM,
        DW_CM
    )

    # cm^-1 -> angular frequency in rad/fs
    c_cm_per_fs = 2.99792458e-5

    omega = (
        2.0
        * np.pi
        * c_cm_per_fs
        * freq_cm
    )

    # beta in eV^-1
    kB_eV_K = 8.617333262145e-5

    beta = (
        1.0
        / (
            kB_eV_K
            * TEMPERATURE
        )
    )

    J = np.array([
        beta
        * w
        * np.trapz(
            acf_damped
            * np.cos(
                w * time
            ),
            time
        )
        for w in omega
    ])

    # Remove negative numerical noise
    J[J < 0.0] = 0.0

    # Normalize
    if J.max() > 0.0:
        J /= J.max()

    return freq_cm, J


# ============================================================
# READ TDDFPT TRAJECTORY
# ============================================================

all_energies = np.array([
    read_excitation_energies(
        LOG_DIR
        / f"step_{step}.log"
    )
    for step in range(
        START_STEP,
        END_STEP
    )
])


# Selected excitation-energy trajectory
# Energies are already in eV
energy_series = (
    all_energies[:, STATE]
)


print(
    f"Frames: {len(energy_series)}"
)

print(
    f"Mean {STATE_LABEL}: "
    f"{energy_series.mean():.4f} eV"
)

print(
    f"Std: "
    f"{energy_series.std():.4f} eV"
)


# ============================================================
# COMPUTE SPECTRAL DENSITY
# ============================================================

time_fs, acf = compute_acf(
    energy_series
)

freq_sd, J_raw = compute_spectral_density(
    time_fs,
    acf
)


# Smooth only for plotting
J_smooth = gaussian_filter1d(
    J_raw,
    sigma=SMOOTH_SIGMA
)

if J_smooth.max() > 0.0:
    J_smooth /= J_smooth.max()


# ============================================================
# LOAD POWER SPECTRUM
# ============================================================

power = np.loadtxt(
    POWER_FILE
)

freq_power = power[:, 0]
intensity = power[:, 1]

if intensity.max() > 0.0:
    intensity /= intensity.max()

# Same treatment as in the original script
power_norm = intensity**2

if power_norm.max() > 0.0:
    power_norm /= power_norm.max()


# ============================================================
# PLOT
# ============================================================

fig, ax = plt.subplots(
    figsize=(8, 5.5)
)

ax.plot(
    freq_sd,
    J_smooth,
    linewidth=2.5,
    label=rf"Spectral density, {STATE_LABEL}"
)

ax.plot(
    freq_power,
    power_norm,
    "k",
    linewidth=2.0,
    label="Power spectrum"
)

ax.set_xlim(
    0,
    WMAX_CM
)

ax.set_xlabel(
    "Frequency, cm$^{-1}$",
    fontsize=18
)

ax.set_ylabel(
    "Intensity, a.u.",
    fontsize=18
)

ax.tick_params(
    axis="x",
    labelsize=15
)

ax.set_yticks([])

ax.legend(
    loc="upper center",
    fontsize=14,
    frameon=False,
    ncol=2,
    bbox_to_anchor=(0.5, 1.02)
)

ax.set_title(
    SYSTEM_LABEL,
    fontsize=18
)

fig.tight_layout()


# ============================================================
# SAVE OUTPUTS
# ============================================================

pdf_file = Path(
    f"{SYSTEM_NAME}_S{STATE + 1}_spectral_density.pdf"
)

dat_file = Path(
    f"{SYSTEM_NAME}_S{STATE + 1}_spectral_density.dat"
)


fig.savefig(
    pdf_file,
    bbox_inches="tight"
)


np.savetxt(
    dat_file,
    np.column_stack([
        freq_sd,
        J_raw,
        J_smooth
    ]),
    header=(
        "freq_cm-1 "
        "J_unsmoothed "
        "J_smoothed"
    )
)


print(
    f"Saved: {pdf_file.resolve()}"
)

print(
    f"Saved: {dat_file.resolve()}"
)

