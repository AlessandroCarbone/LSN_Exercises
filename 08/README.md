# Exercises 08 - Quantum Monte Carlo in one dimension

Study the ground state of a quantum particle in the double-well potential $V(x) = x^4 - \frac{5}{2}x^2$, which has no analytic solution. The trial wave function is the sum of two Gaussians of width $\sigma$ centred at $\pm\mu$.

- **08.1 - Variational Monte Carlo.** Write a code that samples $|\Psi_T(x)|^2$ with the Metropolis algorithm and computes the expectation value of the Hamiltonian with data blocking.
- **08.2 - Optimization.** Find the values of $\mu$ and $\sigma$ that minimise the energy, here with a random search. The energy and the sampled density are compared with the numerical solution of the Schrödinger equation written in matrix form.
- **08.3 - PIGS and PIMC.** Use the provided path integral code on the same system. At $T=0$ (PIGS), project a constant and the optimised trial wave function onto the ground state; at $T>0$ (PIMC), observe how the density changes with the temperature.

**Files in `Esercizio 08.3`**

- `_1`: constant trial wave function; `_2`: optimised trial wave function.
- `_T1`, `_T2`, `_T3`, `_T4`: finite temperature, $T = 1.25, 3, 5, 10$.

The output files were renamed by hand after each run.

**Run:** `make` and then `./main.exe` (08.1-08.2) or `./qmc1d` (08.3, which requires [ROOT](https://root.cern)).
