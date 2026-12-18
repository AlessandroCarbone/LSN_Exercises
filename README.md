## NSL - Exercises Delivery

This directory contains the exercises of the course of the Numerical Simulation Laboratory. The course is taught by Professor D. E. Galli of University of Milan.

## About the course

The Numerical Simulation Laboratory (*Laboratorio di Simulazione Numerica*, LSN) is a hands-on computational physics course; these exercises were done in the academic year 2018-2019. Its starting point is that simulation is a "third way" of doing physics, alongside theory and experiment: many complex systems cannot be solved analytically, but they can be studied by generating their configurations on a computer and measuring the quantities of interest.

The common thread is the Monte Carlo method, together with a careful estimate of its statistical uncertainty through data blocking. Starting from random number generation and integration, the course moves on to the Metropolis algorithm and to the simulation of classical and quantum systems, then uses the same stochastic ideas to solve optimization problems, and ends with neural networks. The simulations are written in C++, while the data analysis and the machine learning exercises are in Python (Jupyter, Keras/TensorFlow).

## Instructions
Each of the following folders refers to one of the 12 lessons composing the course. The directories corresponding to the lessons from 01 to 10 contain a Makefile and return the associated executable (.exe). In the folder "10.2" the executable must be run with the command "mpiexec". Each folder has a Jupyter Notebook file where the main results are visualised and briefly commented, and a `README.md` that explains the exercise.

## Topics of the course

- Probability theory, stochastic processes, mathematical statistics
- Sampling of random variables and Monte Carlo integration
- Markov Chains, Metropolis Algorithm
- Numerical simulations in classical and quantum statistical mechanics
- Stochastic calculus and stochastic differential equations with applications 
- Computational intelligence, optimization, stochastic optimization
- Introduction to Machine learning & Neural Networks
- Introduction to parallel programming (MPI, Open MP)

## Exercises

| Folder | Subject |
| --- | --- |
| [01](01) | Random number generator tests, Central Limit Theorem, Buffon's experiment |
| [02](02) | Monte Carlo integration with importance sampling, 3D random walks |
| [03](03) | European option pricing with the Black-Scholes model |
| [04](04) | Molecular Dynamics (NVE) of a Lennard-Jones system |
| [05](05) | Metropolis sampling of the hydrogen atom orbitals |
| [06](06) | 1D Ising model with Metropolis and Gibbs sampling |
| [07](07) | Monte Carlo (NVT) of a Lennard-Jones system, autocorrelation and radial distribution function |
| [08](08) | Variational Monte Carlo and Path Integral Monte Carlo for a 1D quantum particle |
| [09](09) | Traveling Salesman Problem with a Genetic Algorithm |
| [10](10) | Traveling Salesman Problem with Simulated Annealing, serial and parallel (MPI) |
| [11](11) | Neural network regression with Keras |
| [12](12) | Handwritten digit recognition with deep and convolutional neural networks |
