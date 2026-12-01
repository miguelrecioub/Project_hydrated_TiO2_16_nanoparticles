# Step 1 — Molecular Dynamics with GULP

**Inputs and scripts should be placed in the same directory to start the calculation.**

## **inputs**

Molecular dynamics simulations are performed with **GULP** for the hydrated $(TiO_2)_{16}(H_2O)_m$ nanoclusters.

This folder contains the initial geometries used for the different hydration levels, together with a representative GULP input file and the force-field library required for the simulations.

The `.xyz` files correspond to the starting structures of the hydrated nanoclusters. The file `GULP_input_example_16_02_100.gin` provides an example input for the $(TiO_2)_{16}(H_2O)_2$ system at **100 K**. The `fftioh_simple.lib` file contains the force-field parameters used in the GULP calculations.

## **scripts**

The `gulpscript100.sh` script is provided as an example for running the GULP molecular dynamics calculations.

The `script_velo_autocorr.sh` script is used to calculate the velocity–velocity autocorrelation function (VVACF) and the corresponding vibrational power spectrum from the molecular dynamics trajectory.

The analysis is performed with the Libra `velo_autocorr` utility using the general syntax:

```bash
velo_autocorr trajectory.xyz output_name start_step total_steps correlation_window timestep
```

For example:

```bash
velo_autocorr geo_end.xyz molec 1 20000 10000 0.0005
```

The `correlation_window` parameter defines the number of MD steps used to evaluate the autocorrelation function. When the trajectory is longer than this window, multiple trajectory segments are evaluated and averaged in order to reduce noise.

To run the provided example:

```bash
bash gulpscript100.sh
```

and, for the vibrational analysis:

```bash
bash script_velo_autocorr.sh
```

## **outputs**

This folder contains the molecular dynamics trajectories generated for the different hydration levels at **100 K** and **300 K**.

The `pos_velo_*.xyz` files contain the atomic positions and velocities along the trajectories. These trajectories provide the nuclear configurations used in the subsequent electronic-structure and nonadiabatic dynamics calculations.

Representative output files are provided for the five hydration levels $m = 0, 2, 4, 6, 8$ at both temperatures.

The velocity autocorrelation analysis produces two additional files:

- `*.vv.dat`: velocity–velocity autocorrelation function
- `*.spectrum.dat`: Fourier transform of the autocorrelation function, corresponding to the vibrational power spectrum

The vibrational frequencies in the power spectrum are reported in wavenumbers (cm$^{-1}$). The spectral region below approximately **4000 cm$^{-1}$** contains the vibrational modes relevant for the present analysis.

A representative vibrational spectrum, `tio216_00_100.spectrum.dat`, is included in the `outputs` directory and is used in Step 2 for comparison with the excited-state spectral density.