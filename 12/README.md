# Exercises 12 - Handwritten digit recognition

Classify the handwritten digits (0-9) of the MNIST dataset, made of $28 \times 28$ pixel greyscale images: 60000 for training and 10000 for testing.

- **12.1 - Deep neural network.** Train the same fully connected network with three optimizers (SGD, Adam and Adagrad) and compare accuracy and loss.
- **12.2 - Convolutional neural network.** Build a network with a convolutional layer, which exploits the two-dimensional structure of the images, and compare it with the previous one.
- **12.3 - My own digits.** Test the convolutional network on ten hand-drawn digits, stored in `Pictures/`.

Accuracy on the test set, after 5 epochs:

| Model | Accuracy |
| --- | --- |
| Deep network, SGD | 95.5% |
| Deep network, Adam | 97.7% |
| Deep network, Adagrad | 97.8% |
| Convolutional network, SGD | 97.2% |

**Run:** open the notebooks with Jupyter (Python with NumPy, Matplotlib, Pillow and TensorFlow/Keras). They were written in 2019 for TensorFlow 1.x.
