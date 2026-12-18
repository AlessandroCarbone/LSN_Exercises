# Exercises 04 - Molecular Dynamics

Simulation of 108 particles interacting through a Lennard-Jones potential in the microcanonical (NVE) ensemble. The equations of motion are integrated with the Verlet algorithm.

- **04.1 - Restart.** Extend the provided code so that a run can start from the last two configurations of the previous one, rescaling the velocities to match a target temperature. This is used to equilibrate the system.
- **04.2 - Block averages.** Compute averages and uncertainties of total, potential and kinetic energy per particle and of the temperature.
- **04.3 - Pressure.** Add the measurement of the pressure through the virial theorem.
- **04.4 - Argon and Krypton.** Simulate the three phases below and convert the results to SI units for the two elements.

| Phase | Density $\rho^\star$ | Temperature $T^\star$ | Cut-off radius $r_c$ |
| --- | --- | --- | --- |
| Solid | 1.1 | 0.8 | 2.2 |
| Liquid | 0.8 | 1.1 | 2.5 |
| Gas | 0.05 | 1.2 | 5.0 |

**Run:** in each subfolder, `make` and then `./MolDyn_NVE.exe`. The parameters are read from the `input.*` files. Results are written to `Results/` (04.1-04.3) or to `gas/`, `liquid/` and `solid/` (04.4).
