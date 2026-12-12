# A solver file with only positive frequencies

`generate.py` writes 64 rows of frequency, real and imaginary parts for one level at $\epsilon=1/2$, $\beta=8$. Check the coordinates before reflecting. Here the spectral weights are real, so $G(-i\omega)=\overline{G(i\omega)}$. This is an assumption about the measured operators; it fails for general mixed correlators.

The raw Fourier sum averages over the jump. Instead subtract $1/z+\epsilon/z^2$ on the supplied mesh and add its infinite transform:

$$
G_N(\tau)=\frac{2}{\beta}\mathrm{Re}\sum_{n=0}^{N-1}
e^{-i\omega_n\tau}\left[G(i\omega_n)-\frac{1}{i\omega_n}
-\frac{\epsilon}{(i\omega_n)^2}\right]-\frac12+
\frac{\epsilon}{2}(\tau-\beta/2).
$$

Columns: time, corrected sum, raw sum and corrected error against $-e^{-\epsilon\tau}/(1+e^{-\beta\epsilon})$. The reference pairs conjugates explicitly. The programs integrate the linear time interpolant back to the first eight positive frequencies, checking the maximum complex error against $5\times10^{-5}$.

![Endpoint error before and after restoring two moments](../../docs/figures/iw-roundtrip.png)

Double the number of time intervals to reduce the return error. Increase the input frequency cutoff separately to test the inverse transform. An endpoint check alone cannot detect an incorrect layout when the supplied zeroth moment imposes the jump.
