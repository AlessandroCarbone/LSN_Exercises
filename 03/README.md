# Exercise 03 - Option pricing

**03.1 - Plain vanilla options.** Estimate by Monte Carlo the price at time $t=0$ of a European call and put option. In the Black-Scholes model the asset price follows a geometric Brownian motion with constant interest rate and volatility, so the results can be compared with the analytic solution.

The final asset price $S(T)$ is sampled in two ways:

1. **directly**, with a single step from $0$ to $T$;
2. **along a discretized path**, dividing $[0,T]$ into 100 time intervals.

The option price is the average of the discounted payoff, with uncertainties from data blocking.

Parameters: $S(0)=100$, strike price $K=100$, delivery time $T=1$, interest rate $r=0.1$, volatility $\sigma=0.25$.

**Run:** `make` and then `./main.exe`. Results are written to `output.txt` and plotted in the notebook.
