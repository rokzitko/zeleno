# Off-diagonal violation of causality

Install with Eigen as described in the [build instructions](../../README.md), then run `python example.py`.
Both diagonal entries have imaginary part $-1$, but $-(G-G^\dagger)/(2i)$ has eigenvalues $-1,3$.
The smallest change in Frobenius norm that makes this damping matrix positive semidefinite has norm one.
The repaired eigenvalues are $0,3$. This test at one frequency cannot establish a dispersion relation across frequencies.
