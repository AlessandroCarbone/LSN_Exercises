# Exercises 02 - Monte Carlo integration and random walks

- **02.1 - Importance sampling.** Compute $\int_0^1 \frac{\pi}{2}\cos(\frac{\pi x}{2}) dx = 1$ by sampling first a uniform distribution and then a normalised exponential, $p(x) \propto e^{-\pi x/2}$, which resembles the integrand more closely. With the same number of throws, the second choice gives a smaller statistical uncertainty. The variance calculation is in the Mathematica file `Integrale da valutare.nb`.
- **02.2 - 3D random walks.** Simulate $10^4$ random walks of 100 unit steps starting from the origin, on a cubic lattice and in the continuum (random direction). The aim is to study the root mean square distance from the origin as a function of the number of steps $N$ and compare it with the diffusive law $k\sqrt{N}$.

**Run:** in each subfolder, `make` and then `./main.exe`. Results are written to `output.txt` and plotted in the notebook.
