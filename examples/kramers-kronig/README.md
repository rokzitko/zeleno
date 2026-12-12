# Kramers–Kronig at an interior knot

Run `python example.py` or [compile the C++ version](../README.md).
The input is the signed imaginary part of a retarded function, linear on $[-1,0]$ and $[0,2]$ and zero elsewhere.
The principal value at zero is $-\log 2$. The two slopes give cancelling constants; the unequal distances to the band edges leave the logarithm.
For a real spectral density use `imaginary = -np.pi * density`. A nonzero static term must be added explicitly.
