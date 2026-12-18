# Exercise 09 - Traveling Salesman Problem: Genetic Algorithm

**09.1** Find the shortest closed path that visits 30 cities exactly once. Two cases are considered: cities placed at random on a circumference and inside a square.

Each individual of the population is a possible path, i.e. a permutation of the cities, and its fitness is the total length $L^{(1)}$. At each generation the population evolves through:

- **selection**, which favours the shortest paths;
- **crossover** (probability 70%), where two paths are cut at the same point and completed with the missing cities in the order of the other parent;
- **mutations** (5% each): swap of two cities, shift, inversion of a segment, shuffling of two groups of cities.

All the operators preserve the constraint that each city is visited only once. The code evolves 20 individuals for $10^4$ generations; the notebook shows the length averaged over the best half of the population and the best path.

**Run:** `make` and then `./main.exe`. City positions, best path and lengths are written to `Results/`.
