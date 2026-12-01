# Step 4 — Nonadiabatic Molecular Dynamics

**Scripts and outputs from the nonadiabatic molecular dynamics (NA-MD) simulations used to study excited-state relaxation and electron-hole recombination.**

## **scripts**

The inputs required for Step 4 are obtained directly from the vibronic Hamiltonians generated in Step 3. Therefore, there is no separate `inputs` directory for this step.

The `NAMD_FSSH.py` and `NAMD_MSDM.py` scripts are used to perform the NA-MD simulations with the **fewest switches surface hopping (FSSH)** and **modified simplified decay of mixing (mSDM)** approaches implemented in **Libra**.

Two types of excited-state dynamics are considered:

- **Relaxation dynamics**, starting from S10 and following the decay of the electronic excitation energy toward S1.
- **Recombination dynamics**, starting from S1 and following the population transfer toward the ground state S0.

Before running the calculations, the paths to the Step 3 vibronic-Hamiltonian files must be adapted to the hydration level, temperature, electronic-structure method, selected initial state, and type of dynamics under study.

The `recipes` directory contains the Libra NBRA recipes for several trajectory surface hopping and decoherence schemes. In this project, the relevant recipes are `fssh_nbra.py` and `msdm_nbra.py`, corresponding to the FSSH and mSDM dynamics used in the analysis. The remaining files are included as part of the Libra recipe set used by the workflow.

The `submit_FSSH.slm` and `submit_MSDM.slm` files are provided as templates for submitting the corresponding NA-MD calculations to an HPC system.

To run the FSSH simulations:

```bash
sbatch submit_FSSH.slm
```

or, for mSDM:

```bash
sbatch submit_MSDM.slm
```

The `GS_recombination.py` script is used to analyze the ground-state population growth associated with electron-hole recombination. The recombination dynamics are fitted using the time-dependent S0 population obtained from the NA-MD trajectories.

The `relaxation_towards_S1.py` script is used to analyze the electronic relaxation from S10 toward S1. The average electronic energy is reconstructed from the time-dependent state populations and adiabatic-state energies, and the resulting decay is fitted to obtain characteristic relaxation times.

The average S1 and S10 energies obtained in Step 2 are used as fixed reference energies in this relaxation analysis.

## **outputs**

The `outputs` directory contains the Step 4 NA-MD results for the hydrated $(TiO_2)_{16}(H_2O)_m$ nanoclusters using both **CAM-B3LYP** and **PBE+U**, for hydration levels $m = 0, 2, 4, 6, 8$ and temperatures of **100 K** and **300 K**.

The results are separated into two directories:

- `CAMB3LYP`
- `PBEU`

Each directory contains one compressed `.tar.xz` archive for every hydration level and temperature considered in the project.

For example:

```text
CAMB3LYP_100K_16_00_step4.tar.xz
CAMB3LYP_300K_16_04_step4.tar.xz
PBEU_100K_16_08_step4.tar.xz
PBEU_300K_16_02_step4.tar.xz
```

These archives contain the NA-MD trajectories generated with the Step 3 vibronic Hamiltonians and include the data required to analyze both the excited-state relaxation and recombination dynamics.

The simulations were performed using ensembles of initial conditions sampled along the nuclear trajectories and propagated using the FSSH and mSDM approaches.

## **Relaxation analysis**

The relaxation calculations start from **S10** and follow the decay of the average electronic excitation energy toward **S1**.

The following figures show the relaxation dynamics obtained for the different hydration levels:

- `relaxation_towards_S1_CAMB3LYP_100K.png`
- `relaxation_towards_S1_CAMB3LYP_300K.png`
- `relaxation_towards_S1_PBEU_100K.png`
- `relaxation_towards_S1_PBEU_300K.png`

The figure:

- `relaxation_times_PBEU_CAMB3LYP_updated.png`

summarizes the characteristic relaxation times obtained with both electronic-structure methods, temperatures, and surface-hopping approaches.

## **Recombination analysis**

The recombination calculations start from **S1** and follow the population transfer toward **S0**.

The ground-state population evolution for the different hydration levels is shown in:

- `GS_recombination_CAMB3LYP.png`
- `GS_recombination_PBEU.png`

The figure:

- `Fig_recombination_summary_final.png`

summarizes the recombination times obtained for the different hydration levels, temperatures, electronic-structure methods, and NA-MD approaches.

## **Unpacking the output files**

The compressed Step 4 archives can be extracted using:

```bash
tar -xJf CAMB3LYP_100K_16_00_step4.tar.xz
```

or, for example:

```bash
tar -xJf PBEU_300K_16_08_step4.tar.xz
```

The same command can be used for the remaining `.tar.xz` files.
