import os
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# Constants
# ============================================================

DT = 41.0
SUFFIX = ".txt"

HA_TO_MEV = 27.2114 * 1000.0

# Search all steps 0-999
STEP_RANGE = range(0, 1000)


# ============================================================
# CAM-B3LYP paths — 100 K
# ============================================================

systems_CAM = {
    r"(H$_2$O)$_0$":
        "../100K/step3/newprotocol/whole_results/st_adi_",

    r"(H$_2$O)$_2$":
        "../../H2O_2/100K/step3/newprotocol/whole_results/st_adi_",

    r"(H$_2$O)$_4$":
        "../../H2O_4/100K/step3/newprotocol/whole_results/st_adi_",

    r"(H$_2$O)$_6$":
        "../../H2O_6/100K/step3/newprotocol/whole_results/st_adi_",

    r"(H$_2$O)$_8$":
        "../../H2O_8/100K/step3/newprotocol/whole_results/st_adi_",
}


# ============================================================
# PBE+U paths — 100 K
# ============================================================

systems_PBEU = {
    r"(H$_2$O)$_0$":
        "../pbeU/100K/step3/newprotocol/newresults/st_adi_",

    r"(H$_2$O)$_2$":
        "../../H2O_2/pbeU/100K/step3/newprotocol/newresults/st_adi_",

    r"(H$_2$O)$_4$":
        "../../H2O_4/pbeU/100K/step3/newprotocol/newresults/st_adi_",

    r"(H$_2$O)$_6$":
        "../../H2O_6/pbeU/100K/step3/newprotocol/newresults/st_adi_",

    r"(H$_2$O)$_8$":
        "../../H2O_8/pbeU/100K/step3/newprotocol/newresults/st_adi_",
}


# ============================================================
# Helper functions
# ============================================================

def find_existing_steps(prefix, step_range, suffix=".txt"):

    existing = []
    missing = []

    for step in step_range:

        filename = f"{prefix}{step}{suffix}"

        if os.path.exists(filename):
            existing.append(step)
        else:
            missing.append(step)

    return existing, missing


def load_mean_nac_vs_separation(
    prefix,
    step_range,
    dt=41.0,
    suffix=".txt"
):

    existing_steps, missing_steps = find_existing_steps(
        prefix,
        step_range,
        suffix=suffix
    )

    if len(existing_steps) == 0:
        raise RuntimeError(
            f"No files found for prefix:\n{prefix}"
        )

    matrices = []

    for step in existing_steps:

        filename = f"{prefix}{step}{suffix}"

        S = np.loadtxt(filename)

        matrices.append(S)

    matrices = np.array(matrices)

    # --------------------------------------------------------
    # NAC_ij = (S_ij - S_ji) / (2 dt)
    # --------------------------------------------------------
    nacs = (
        matrices
        - np.transpose(matrices, (0, 2, 1))
    ) / (2.0 * dt)

    # --------------------------------------------------------
    # Mean absolute NAC over time
    # --------------------------------------------------------
    avg_abs_nac = (
        np.mean(np.abs(nacs), axis=0)
        * HA_TO_MEV
    )

    nstates = avg_abs_nac.shape[0]

    # --------------------------------------------------------
    # Group mean NACs by DeltaS = |j-i|
    # --------------------------------------------------------
    by_sep = {}

    for delta in range(1, nstates):

        values = []

        for i in range(nstates):

            j = i + delta

            if j < nstates:
                values.append(
                    avg_abs_nac[i, j]
                )

        by_sep[delta] = np.array(values)

    return (
        by_sep,
        existing_steps,
        missing_steps
    )


def collect_method_data(
    systems_dict,
    step_range,
    dt=41.0,
    suffix=".txt",
    method_name="METHOD"
):

    results = {}

    print("=" * 70)
    print(method_name)
    print("=" * 70)

    for label, prefix in systems_dict.items():

        print(f"\nLoading {label}")

        (
            by_sep,
            existing_steps,
            missing_steps
        ) = load_mean_nac_vs_separation(
            prefix=prefix,
            step_range=step_range,
            dt=dt,
            suffix=suffix
        )

        max_nac = max(
            np.max(values)
            for values in by_sep.values()
        )

        print(
            f"Found {len(existing_steps)} steps"
        )

        print(
            f"Missing {len(missing_steps)} steps"
        )

        print(
            f"Max NAC = {max_nac:.3f} meV"
        )

        results[label] = {
            "by_sep": by_sep,
            "existing_steps": existing_steps,
            "missing_steps": missing_steps
        }

    return results


# ============================================================
# Load data
# ============================================================

cam_results = collect_method_data(
    systems_CAM,
    STEP_RANGE,
    dt=DT,
    suffix=SUFFIX,
    method_name="CAM-B3LYP — 100 K"
)

pbeu_results = collect_method_data(
    systems_PBEU,
    STEP_RANGE,
    dt=DT,
    suffix=SUFFIX,
    method_name="PBE+U — 100 K"
)


# ============================================================
# Print missing steps
# ============================================================

print("\n" + "=" * 70)
print("MISSING STEPS — 100 K")
print("=" * 70)

for label in systems_CAM:

    print("\n" + "-" * 70)
    print(label)
    print("-" * 70)

    print(
        f"CAM-B3LYP: "
        f"{len(cam_results[label]['missing_steps'])} missing"
    )

    print(
        cam_results[label]["missing_steps"]
    )

    print(
        f"\nPBE+U: "
        f"{len(pbeu_results[label]['missing_steps'])} missing"
    )

    print(
        pbeu_results[label]["missing_steps"]
    )


# ============================================================
# Plot settings
# ============================================================

TITLE_SIZE = 24
LABEL_SIZE = 23
TICK_SIZE = 19
LEGEND_SIZE = 15

LINEWIDTH = 2.8
MARKERSIZE = 7


fig, axes = plt.subplots(
    1,
    2,
    figsize=(14.5, 5.8)
)

plt.subplots_adjust(
    left=0.08,
    right=0.98,
    bottom=0.18,
    top=0.87,
    wspace=0.28
)


# ============================================================
# Left panel — PBE+U
# ============================================================

ax = axes[0]

for label, data in pbeu_results.items():

    deltas = sorted(
        data["by_sep"].keys()
    )

    mean_values = [
        np.mean(
            data["by_sep"][delta]
        )
        for delta in deltas
    ]

    ax.plot(
        deltas,
        mean_values,
        marker="o",
        linewidth=LINEWIDTH,
        markersize=MARKERSIZE,
        label=label
    )

ax.set_title(
    "PBE+U, 100 K",
    fontsize=TITLE_SIZE,
    pad=10
)

ax.set_xlabel(
    r"State-index separation, $\Delta S=|j-i|$",
    fontsize=LABEL_SIZE,
    labelpad=8
)

ax.set_ylabel(
    r"Mean $|NAC_{ij}|$ (meV)",
    fontsize=LABEL_SIZE,
    labelpad=10
)

ax.set_xticks(deltas)

ax.tick_params(
    axis="both",
    which="major",
    labelsize=TICK_SIZE,
    width=1.4,
    length=5
)

for spine in ax.spines.values():
    spine.set_linewidth(1.4)

ax.legend(
    fontsize=LEGEND_SIZE,
    frameon=False,
    loc="upper right",
    handlelength=2.0,
    handletextpad=0.5
)


# ============================================================
# Right panel — CAM-B3LYP
# ============================================================

ax = axes[1]

for label, data in cam_results.items():

    deltas = sorted(
        data["by_sep"].keys()
    )

    mean_values = [
        np.mean(
            data["by_sep"][delta]
        )
        for delta in deltas
    ]

    ax.plot(
        deltas,
        mean_values,
        marker="o",
        linewidth=LINEWIDTH,
        markersize=MARKERSIZE,
        label=label
    )

ax.set_title(
    "CAM-B3LYP, 100 K",
    fontsize=TITLE_SIZE,
    pad=10
)

ax.set_xlabel(
    r"State-index separation, $\Delta S=|j-i|$",
    fontsize=LABEL_SIZE,
    labelpad=8
)

ax.set_ylabel(
    r"Mean $|NAC_{ij}|$ (meV)",
    fontsize=LABEL_SIZE,
    labelpad=10
)

ax.set_xticks(deltas)

ax.tick_params(
    axis="both",
    which="major",
    labelsize=TICK_SIZE,
    width=1.4,
    length=5
)

for spine in ax.spines.values():
    spine.set_linewidth(1.4)

# Same color order as PBE+U, so a second legend
# is not really necessary.
#
# Uncomment if desired:
#
# ax.legend(
#     fontsize=LEGEND_SIZE,
#     frameon=False,
#     loc="upper right",
#     handlelength=2.0,
#     handletextpad=0.5
# )


# ============================================================
# Save
# ============================================================

plt.savefig(
    "Mean_NAC_vs_state_separation_100K.pdf",
    bbox_inches="tight"
)

plt.savefig(
    "Mean_NAC_vs_state_separation_100K.png",
    dpi=600,
    bbox_inches="tight"
)

plt.show()