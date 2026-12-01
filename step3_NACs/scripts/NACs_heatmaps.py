import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

# ============================================================
# Parameters
# ============================================================
dt = 41.0
suffix = ".txt"

Ha_to_meV = 27.2114 * 1000.0

first_step = 0
last_step = 999

# Only show couplings close to the diagonal
band = 8


# ============================================================
# Systems: 300 K
# ============================================================

# CAM-B3LYP
systems_CAM = {
    r"(H$_2$O)$_0$":
        "../300K/step3/newprotocol/whole_results/st_adi_",

    r"(H$_2$O)$_2$":
        "../../H2O_2/300K/step3/newprotocol/whole_results/st_adi_",

    r"(H$_2$O)$_4$":
        "../../H2O_4/300K/step3/newprotocol/whole_results/st_adi_",

    r"(H$_2$O)$_6$":
        "../../H2O_6/300K/step3/newprotocol/whole_results/st_adi_",

    r"(H$_2$O)$_8$":
        "../../H2O_8/300K/step3/newprotocol/whole_results/st_adi_",
}


# PBE+U
systems_PBEU = {
    r"(H$_2$O)$_0$":
        "../pbeU/300K/step3/newprotocol/newresults/st_adi_",

    r"(H$_2$O)$_2$":
        "../../H2O_2/pbeU/300K/step3/newprotocol/newresults/st_adi_",

    r"(H$_2$O)$_4$":
        "../../H2O_4/pbeU/300K/step3/newprotocol/newresults/st_adi_",

    r"(H$_2$O)$_6$":
        "../../H2O_6/pbeU/300K/step3/newprotocol/newresults/st_adi_",

    r"(H$_2$O)$_8$":
        "../../H2O_8/pbeU/300K/step3/newprotocol/newresults/st_adi_",
}


# ============================================================
# Global plotting style
# ============================================================
plt.rcParams.update({
    "font.size": 20,
    "axes.titlesize": 25,
    "axes.labelsize": 23,
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "axes.linewidth": 1.5,
    "xtick.major.width": 1.4,
    "ytick.major.width": 1.4,
    "xtick.major.size": 5,
    "ytick.major.size": 5,
})


# ============================================================
# Load NAC matrix using all existing steps
# ============================================================
def load_avg_nacs(
    prefix,
    dt,
    band=None,
    first_step=0,
    last_step=999
):

    St = []

    existing_steps = []
    missing_steps = []

    for step in range(first_step, last_step + 1):

        filename = f"{prefix}{step}{suffix}"

        if os.path.exists(filename):

            matrix = np.loadtxt(filename)

            St.append(matrix)
            existing_steps.append(step)

        else:

            missing_steps.append(step)

    # --------------------------------------------------------
    # Safety check
    # --------------------------------------------------------
    if len(St) == 0:

        raise RuntimeError(
            f"No files found for prefix:\n{prefix}"
        )

    St = np.array(St)

    # --------------------------------------------------------
    # NAC_ij = (S_ij - S_ji) / (2 dt)
    # --------------------------------------------------------
    nacs = (
        St - np.transpose(St, (0, 2, 1))
    ) / (2.0 * dt)

    # --------------------------------------------------------
    # Mean absolute NAC
    # --------------------------------------------------------
    avg_coupling_meV = (
        np.mean(np.abs(nacs), axis=0)
        * Ha_to_meV
    )

    # Remove diagonal
    np.fill_diagonal(
        avg_coupling_meV,
        0.0
    )

    # --------------------------------------------------------
    # Band mask
    # --------------------------------------------------------
    if band is not None:

        nstates = avg_coupling_meV.shape[0]

        i_idx, j_idx = np.indices(
            (nstates, nstates)
        )

        avg_coupling_meV[
            np.abs(i_idx - j_idx) > band
        ] = 0.0

    return (
        avg_coupling_meV,
        existing_steps,
        missing_steps
    )


# ============================================================
# Load CAM-B3LYP
# ============================================================
data_CAM = {}
steps_CAM = {}
missing_CAM = {}

print("\n" + "=" * 70)
print("CAM-B3LYP — 300 K")
print("=" * 70)

for label, prefix in systems_CAM.items():

    print(f"\nLoading {label}")

    (
        data_CAM[label],
        steps_CAM[label],
        missing_CAM[label]
    ) = load_avg_nacs(
        prefix=prefix,
        dt=dt,
        band=band,
        first_step=first_step,
        last_step=last_step
    )

    print(
        f"Found {len(steps_CAM[label])} steps"
    )

    print(
        f"Missing {len(missing_CAM[label])} steps"
    )

    print(
        f"Max NAC = {np.max(data_CAM[label]):.3f} meV"
    )


# ============================================================
# Load PBE+U
# ============================================================
data_PBEU = {}
steps_PBEU = {}
missing_PBEU = {}

print("\n" + "=" * 70)
print("PBE+U — 300 K")
print("=" * 70)

for label, prefix in systems_PBEU.items():

    print(f"\nLoading {label}")

    (
        data_PBEU[label],
        steps_PBEU[label],
        missing_PBEU[label]
    ) = load_avg_nacs(
        prefix=prefix,
        dt=dt,
        band=band,
        first_step=first_step,
        last_step=last_step
    )

    print(
        f"Found {len(steps_PBEU[label])} steps"
    )

    print(
        f"Missing {len(missing_PBEU[label])} steps"
    )

    print(
        f"Max NAC = {np.max(data_PBEU[label]):.3f} meV"
    )


# ============================================================
# Missing steps summary
# ============================================================
print("\n")
print("=" * 70)
print("MISSING STEPS — 300 K")
print("=" * 70)

for label in systems_CAM:

    print("\n" + "-" * 70)
    print(label)
    print("-" * 70)

    print(
        f"CAM-B3LYP: {len(missing_CAM[label])} missing"
    )

    if missing_CAM[label]:
        print(missing_CAM[label])
    else:
        print("None")

    print(
        f"\nPBE+U: {len(missing_PBEU[label])} missing"
    )

    if missing_PBEU[label]:
        print(missing_PBEU[label])
    else:
        print("None")


# ============================================================
# Save missing-step report
# ============================================================
with open("missing_steps_300K.txt", "w") as f:

    f.write(
        "Missing st_adi files between steps 0 and 999 — 300 K\n"
    )

    f.write("=" * 70 + "\n")

    for label in systems_CAM:

        f.write(f"\n{label}\n")
        f.write("-" * 50 + "\n")

        f.write(
            f"CAM-B3LYP ({len(missing_CAM[label])} missing):\n"
        )

        if missing_CAM[label]:
            f.write(
                " ".join(
                    map(str, missing_CAM[label])
                )
                + "\n"
            )
        else:
            f.write("None\n")

        f.write(
            f"PBE+U ({len(missing_PBEU[label])} missing):\n"
        )

        if missing_PBEU[label]:
            f.write(
                " ".join(
                    map(str, missing_PBEU[label])
                )
                + "\n"
            )
        else:
            f.write("None\n")


# ============================================================
# Common color scale across BOTH methods
# ============================================================
all_matrices = (
    list(data_PBEU.values())
    + list(data_CAM.values())
)

vmin = 0.0

vmax = max(
    np.max(matrix)
    for matrix in all_matrices
)

print(
    f"\nCommon color scale: "
    f"{vmin:.1f} - {vmax:.3f} meV"
)


# ============================================================
# Plot: 2 rows x 5 columns
#
# row 0 = PBE+U
# row 1 = CAM-B3LYP
# ============================================================
labels = list(systems_CAM.keys())

fig, axes = plt.subplots(
    2,
    5,
    figsize=(24, 9.5),
    sharex=True,
    sharey=True
)

fig.subplots_adjust(
    left=0.09,
    right=0.91,
    bottom=0.11,
    top=0.90,
    wspace=0.10,
    hspace=0.13
)


# ============================================================
# Draw heatmaps
# ============================================================
im = None

for col, label in enumerate(labels):

    # --------------------------------------------------------
    # PBE+U
    # --------------------------------------------------------
    ax = axes[0, col]

    im = ax.imshow(
        data_PBEU[label],
        origin="lower",
        cmap="hot",
        interpolation="none",
        aspect="equal",
        vmin=vmin,
        vmax=vmax,
        rasterized=True
    )

    ax.set_title(
        label,
        fontsize=25,
        pad=12
    )

    # --------------------------------------------------------
    # CAM-B3LYP
    # --------------------------------------------------------
    ax = axes[1, col]

    ax.imshow(
        data_CAM[label],
        origin="lower",
        cmap="hot",
        interpolation="none",
        aspect="equal",
        vmin=vmin,
        vmax=vmax,
        rasterized=True
    )


# ============================================================
# Axis formatting
# ============================================================
for row in range(2):

    for col in range(5):

        ax = axes[row, col]

        ax.xaxis.set_major_locator(
            MaxNLocator(
                integer=True,
                nbins=5
            )
        )

        ax.yaxis.set_major_locator(
            MaxNLocator(
                integer=True,
                nbins=5
            )
        )

        ax.tick_params(
            axis="both",
            which="major",
            labelsize=18,
            width=1.4,
            length=5,
            direction="out"
        )

        for spine in ax.spines.values():
            spine.set_linewidth(1.5)

        # x-axis labels only on bottom row
        if row == 1:

            ax.set_xlabel(
                "State index",
                fontsize=22,
                labelpad=8
            )

        # y-axis labels only on first column
        if col == 0:

            ax.set_ylabel(
                "State index",
                fontsize=22,
                labelpad=8
            )

        else:

            ax.tick_params(
                axis="y",
                labelleft=False
            )


# ============================================================
# Method labels on left
# ============================================================
fig.text(
    0.035,
    0.68,
    "PBE+U",
    rotation=90,
    va="center",
    ha="center",
    fontsize=25,
    fontweight="bold"
)

fig.text(
    0.035,
    0.29,
    "CAM-B3LYP",
    rotation=90,
    va="center",
    ha="center",
    fontsize=25,
    fontweight="bold"
)


# ============================================================
# Shared colorbar
# ============================================================
cbar_ax = fig.add_axes(
    [0.925, 0.16, 0.018, 0.68]
)

cbar = fig.colorbar(
    im,
    cax=cbar_ax
)

cbar.set_label(
    r"Mean $|NAC_{ij}|$ (meV)",
    fontsize=22,
    labelpad=16
)

cbar.ax.tick_params(
    labelsize=17,
    width=1.4,
    length=5
)

cbar.outline.set_linewidth(1.5)


# ============================================================
# Save
# ============================================================
plt.savefig(
    "NAC_heatmaps_PBEU_CAM_300K.pdf",
    bbox_inches="tight"
)

plt.savefig(
    "NAC_heatmaps_PBEU_CAM_300K.png",
    dpi=600,
    bbox_inches="tight"
)

plt.show()