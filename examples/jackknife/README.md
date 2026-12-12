# A ratio of correlated measurements

Run `python example.py` or [compile the C++ version](../README.md).
Each row represents paired measurements from one independent bin.
The standard error of the mean of $G$ is $\sqrt{5/12}$.
Here $F=2G$ in every bin, so the ratio of means is exactly two and its statistical error vanishes.
Deleting the same bin from both series preserves this cancellation.
