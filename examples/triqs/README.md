# Write a TRIQS Green function

With TRIQS 4 installed, run `python example.py`. A pole at zero evaluated at $\omega+0.1i$
gives $\mathrm{Im}\thinspace G(0+0.1i)=-10$. The script writes a native TRIQS `Gf` to a temporary HDF5 archive,
then verifies the samples on the same five-point mesh. Choose a new permanent filename instead of the temporary one to keep it.
