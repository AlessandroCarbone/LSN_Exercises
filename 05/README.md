# Exercise 05 - Hydrogen atom with the Metropolis algorithm

**05.1** Sample the probability density $|\Psi(x,y,z)|^2$ of the electron in a hydrogen atom with the Metropolis algorithm, and use the sampled positions to estimate the mean radius $\langle r \rangle$. Two states are considered, with lengths in units of the Bohr radius $a_0$:

| State | Exact $\langle r \rangle$ |
| --- | --- |
| Ground state $\Psi_{1,0,0}$ | $3/2$ |
| $2p$ excited state $\Psi_{2,1,0}$ | $5$ |

Moves are proposed uniformly in a cube around the current position, with the step size chosen to accept about 50% of them. Each state is sampled with $10^6$ steps, and uncertainties come from data blocking. The notebook also shows the 3D shape of the orbitals and discusses the effect of the starting point and of a Gaussian transition probability.

**Run:** `make` and then `./main.exe`. `average.txt` contains the estimates of $\langle r \rangle$, `points.txt` the sampled positions.
