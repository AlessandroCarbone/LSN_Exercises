# Exercises 01 - Random numbers and statistical uncertainties

These exercises test the pseudo-random number generator used throughout the course and introduce **data blocking**: the throws are divided into blocks, and the uncertainty is the standard deviation of the mean of the block averages.

- **01.1 - Testing the generator.** Estimate the mean (expected value $1/2$) and the variance ($1/12$) of uniform random numbers in $[0,1)$ as a function of the number of blocks, then check their uniformity with a $\chi^2$ test on 100 sub-intervals.
- **01.2 - Central Limit Theorem.** Sample exponential and Cauchy-Lorentz distributions by inverting their cumulative function, then histogram the average of $N = 1, 2, 10, 100$ variables. Uniform and exponential variables tend to a Gaussian; the Lorentzian does not, because its variance is not finite.
- **01.3 - Buffon's experiment.** Estimate $\pi$ by simulating the throw of a needle of length $L$ on a plane ruled with lines at distance $d > L$: the probability of crossing a line is $2L/\pi d$.

**Run:** in each subfolder, `make` and then `./main.exe`. Results are written to `output.txt` and plotted in the notebook.
