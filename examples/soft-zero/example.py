import numpy as np
import zeleno as z

for r, eta in np.loadtxt("input.dat"):
    half = z.Spectrum.from_bands([z.Band([0,1],[(r+1)/2]*2,r)])
    s = half+half.reflected()
    root, = z.embedded_zeros(s)
    bath = z.GF.frequency()-z.GF(s).inverse()
    mass = bath.high_frequency(1)[2].real
    result = bath.decompose_adaptive().spectrum
    assert abs(result.pole_weight(-.1,.1)-root.weight) < 1e-14
    assert abs(result.moment(0)-mass) < 1e-5
    print(r,root.weight,mass,-eta*bath(1j*eta).imag)
