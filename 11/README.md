# Exercises 11 - Neural network regression

Use neural networks built with Keras to learn a function from noisy data, and see how the result depends on the model and on the training.

- **11.1 - Linear function.** Fit $f(x) = 2x + 1$ with a single neuron, varying the number of epochs, the number of training points and the noise $\sigma$.
- **11.2 - Cubic polynomial.** Fit $f(x) = 4 - 3x - 2x^2 + 3x^3$ for $x \in [-1,1]$, comparing networks with different layers, neurons, activation functions, optimizers and loss functions. The models are also tested outside the training range, where their predictions fail.
- **11.3 - Function of two variables.** Fit $f(x,y) = \sin(x^2+y^2)$ for $x, y \in [-3/2, 3/2]$ with a deeper network.

**Run:** open the notebooks with Jupyter (Python with NumPy, Matplotlib and TensorFlow/Keras). They were written in 2019 for TensorFlow 1.x.
