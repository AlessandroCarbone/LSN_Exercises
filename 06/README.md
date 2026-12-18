# Exercise 06 - 1D Ising model

**06.1** Simulate a chain of 50 spins with nearest-neighbour ferromagnetic interaction ($J=1$) and periodic boundary conditions, comparing two ways of sampling the Boltzmann weight: the **Metropolis** algorithm and **Gibbs** sampling.

The following quantities are computed as a function of the temperature and compared with the exact solution of the model:

- internal energy, heat capacity and magnetic susceptibility, without external field ($h=0$);
- magnetization, with a small external field ($h=0.02$).

The code covers 10 temperatures, from $T=2.0$ down to $T=0.65$, with 20 blocks of $10^5$ steps each.

**Files**

- `MCIsing_T1`, ..., `MCIsing_T10`: results for each temperature, from the highest to the lowest.
- Files ending in `.0` refer to Gibbs sampling, those ending in `.1` to Metropolis; `.mag` marks the runs with $h=0.02$.
- `input0.dat` and `input1.dat`: Gibbs and Metropolis with $h=0$. `input_mag0.dat` and `input_mag1.dat`: the same with $h=0.02$.

**Run:** `make` and then `./Monte_Carlo_ISING_1D.exe`.
