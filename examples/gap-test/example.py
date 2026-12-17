import numpy as np
import zeleno as z

x, hard, soft = np.loadtxt("input.dat").T
print("# integrated distance:", z.spectral_distance(x, hard, soft))
lost = z.negative_weight(x, hard-soft)
print("# weight lost near zero:", lost)
np.testing.assert_allclose(lost, 1/3, rtol=2e-15)
for level in [.2, .05, 0.]:
    a = z.suppression(x, hard, level)
    b = z.suppression(x, soft, level)
    print(level, a.left, a.right, b.left, b.right)

p = np.array([0., .125, .25, .125])[:, None]
bins = hard+p*(soft-hard)
g = z.propagate_transform(x, z.jackknife_mean(bins), [.5j])
print("# -Im G and error:", -g.value[0].imag, g.error[0])
np.testing.assert_allclose([-g.value[0].imag, g.error[0]],
                           [.577971709918655, .013224167952673], rtol=1e-12)
