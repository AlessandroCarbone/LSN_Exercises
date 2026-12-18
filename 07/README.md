# Exercises 07 - Monte Carlo NVT and radial distribution function

The Lennard-Jones system of [Exercises 04](../04) is studied again, this time with the Metropolis algorithm in the canonical (NVT) ensemble, in the same solid, liquid and gas conditions.

- **07.1 - Autocorrelation.** From the instantaneous values of potential energy and pressure, compute the autocorrelation functions and extract the correlation time with an exponential fit. Then study how the statistical uncertainty depends on the block size, to understand how long the blocks must be.
- **07.2 - $g(r)$ in Monte Carlo.** Add to the NVT code the radial distribution function $g(r)$, which describes how the particle density varies with the distance from a given particle.
- **07.3 - $g(r)$ in Molecular Dynamics.** Add the same measurement to the NVE code of Exercises 04.
- **07.4 - Argon and Krypton.** Compute potential energy, pressure and $g(r)$ in the three phases, and compare the Monte Carlo and Molecular Dynamics results.

**Run:** `make`, then `./Monte_Carlo_NVT.exe` (07.1-07.2-07.4) or `./MolDyn_NVE.exe` (07.3-07.4).
