# Fourier transformation of positive Matsubara frequencies

For a single level at $\epsilon=1/2$ and $\beta=8$, `generate.py` tabulates 64 positive Matsubara frequencies and the real and imaginary parts of $G$. After verification of the frequency mesh, the negative-frequency values follow from $G(-i\omega)=\overline{G(i\omega)}$. This relation relies on the reality of the spectral weights and need not hold for mixed correlators.

At a discontinuity the Fourier series converges to the average of the two one-sided limits. The correct endpoint values can be recovered by subtracting $1/z+\epsilon/z^2$ on the finite mesh and adding its infinite Fourier transform analytically:

$$
G_N(\tau)=\frac{2}{\beta}\mathrm{Re}\sum_{n=0}^{N-1}
e^{-i\omega_n\tau}\left[G(i\omega_n)-\frac{1}{i\omega_n}
-\frac{\epsilon}{(i\omega_n)^2}\right]-\frac12+
\frac{\epsilon}{2}(\tau-\beta/2).
$$

Columns: time, corrected sum, raw sum and corrected error against $-e^{-\epsilon\tau}/(1+e^{-\beta\epsilon})$. The reference pairs conjugates explicitly. The programs integrate the linear time interpolant back to the first eight positive frequencies, checking the maximum complex error against $5\times10^{-5}$.

![Endpoint error before and after restoring two moments](../../docs/figures/iw-roundtrip.png)

The error in the transformation back to frequency space decreases on refining the time mesh. The error in the inverse transform can be assessed independently by increasing the input frequency cutoff. Since the supplied zeroth moment fixes the jump, the endpoint sum rule alone is insufficient to verify the frequency ordering.
