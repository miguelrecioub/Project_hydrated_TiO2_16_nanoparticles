\# \*\*Project\_hydrated\_TiO2\_16\_nanoclusters\*\*


This project investigates the nonadiabatic excited-state dynamics of hydrated $(TiO\_2)\_{16}(H\_2O)\_m$ nanoparticles, with hydration levels $m = 0, 2, 4, 6, 8$, at \*\*100 K\*\* and \*\*300 K\*\*.



The electronic-structure calculations are performed using \*\*PBE+U\*\* and \*\*CAM-B3LYP\*\*, while the nonadiabatic molecular dynamics simulations are carried out using the \*\*Libra\*\* package. Nuclear trajectories are generated with \*\*GULP\*\*, and the electronic-structure calculations are performed with \*\*CP2K\*\* interfaced with Libra.



The project methodology is composed of four sequential steps:



1\. Generation of the nuclear guiding trajectories using molecular dynamics with GULP.



2\. Electronic-structure calculations along the nuclear trajectories using CP2K and Libra, yielding excitation energies, molecular orbital energies, molecular orbital overlaps, and molecular orbital time-overlaps.



3\. Construction of the vibronic Hamiltonians and computation of the nonadiabatic couplings (NACs).



4\. Nonadiabatic molecular dynamics (NA-MD) simulations using the FSSH and mSDM approaches to investigate excited-state relaxation and electron-hole recombination.



Accordingly, the repository is organized into four main methodological directories:



\- `step1\_MD`

\- `step2\_TDDFT\_excitations`

\- `step3\_NACs`

\- `step4\_NAMD`



Each directory contains the scripts, input files, and outputs associated with the corresponding stage of the workflow. A dedicated `README.md` file in each directory provides additional information on the calculations and on how the supplied scripts can be used.



The workflow is applied to the five hydration levels, two temperatures, and two electronic-structure approaches considered in the study.



Additional analysis and visualization scripts used to generate results reported in the manuscript and Supporting Information are included within the corresponding methodological directories. These include:



\- velocity–velocity autocorrelation functions and vibrational power spectra;

\- excited-state spectral densities;

\- average S1 and S10 excitation energies;

\- nonadiabatic coupling analyses;

\- excited-state relaxation from S10 toward S1;

\- electron-hole recombination from S1 toward S0;

\- comparisons between PBE+U and CAM-B3LYP results.



The analysis scripts are provided as reproducibility templates and may require adaptation of file paths, computational settings, or system-specific parameters when applied in a different computational environment.



The output data provided with the repository reflect the different storage requirements of each methodological step. Molecular dynamics trajectories and the Step 3 and Step 4 results are provided for all hydration levels, temperatures, and electronic-structure methods considered. For Step 2, the CP2K log files are provided for all systems, while the substantially larger molecular orbital overlap and time-overlap data are included for one representative testcase.



The Step 2 molecular orbital data are used to construct the nonadiabatic couplings in Step 3, which in turn provide the input for the NA-MD simulations performed in Step 4.



For additional information on the electronic-structure and nonadiabatic dynamics workflow, we recommend consulting the corresponding \*\*Libra documentation and tutorials\*\*.

