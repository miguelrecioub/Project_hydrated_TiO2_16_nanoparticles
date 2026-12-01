# Step 3 — Nonadiabatic Couplings

**Scripts and outputs for computing and analyzing the nonadiabatic couplings (NACs) between pairs of electronic states.**

## **scripts**

The inputs required for Step 3 are obtained directly from the Step 2 electronic-structure calculations. Therefore, there is no separate `inputs` directory for this step.

The `step3_NACs.py` script reads the electronic-structure data generated in Step 2, including the molecular orbital energies, overlaps, and time-overlaps, and uses them to construct the vibronic Hamiltonians and compute the nonadiabatic couplings between electronic states.

Before running the calculation, the paths to the corresponding Step 2 `res` directories and CP2K output files should be adapted to the hydration level, temperature, and electronic-structure method under study.

The `submit_template.slm` file is provided as a template for submitting the Step 3 calculation to an HPC system.

To run the NAC calculation, make sure that the required Step 2 files are available and that the paths defined in `step3_NACs.py` point to the correct system, and then submit the job with:

```bash
sbatch submit_template.slm
```

The `NACs_heatmaps.py` script is used to analyze and visualize the nonadiabatic couplings obtained for the different electronic-state pairs. It generates heatmaps that provide a compact representation of the magnitude and distribution of the NACs across the electronic-state manifold.

The `meanNAC_vs_state_separation.py` script analyzes the dependence of the average NAC magnitude on the separation between electronic states. This provides a complementary view of how the electronic-state coupling changes as a function of the distance between states in the excited-state manifold.

## **outputs**

The `outputs` directory contains the Step 3 results obtained for the hydrated $(TiO_2)_{16}(H_2O)_m$ nanoclusters using both **CAM-B3LYP** and **PBE+U**, for hydration levels $m = 0, 2, 4, 6, 8$ and temperatures of **100 K** and **300 K**.

The results are separated into two directories:

- `CAMB3LYP`
- `PBEU`

Each directory contains one compressed `.tar.xz` archive for every hydration level and temperature considered in the project.

For example:

```text
CAMB3LYP_100K_16_00_step3.tar.xz
CAMB3LYP_300K_16_04_step3.tar.xz
PBEU_100K_16_08_step3.tar.xz
PBEU_300K_16_02_step3.tar.xz
```

These archives contain the Step 3 vibronic-Hamiltonian data used to describe the electronic-state energies and nonadiabatic couplings along the nuclear trajectories.

The resulting nonadiabatic couplings are used as direct input for the nonadiabatic molecular dynamics simulations performed in Step 4.

Two representative figures obtained from the Step 3 analysis are also included:

- `NACs_output_100.png`
- `NACs_output_300K.png`

These figures summarize the NAC analysis at 100 and 300 K and compare the coupling patterns obtained for the different hydration levels and electronic-structure methods.

## **Unpacking the output files**

The compressed Step 3 archives can be extracted using:

```bash
tar -xJf CAMB3LYP_100K_16_00_step3.tar.xz
```

or, for example:

```bash
tar -xJf PBEU_300K_16_08_step3.tar.xz
```

The same command can be used for the remaining `.tar.xz` files.

