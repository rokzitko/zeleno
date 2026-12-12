import numpy as np
import pytest
import zeleno as z


def test_real_spectral_outputs_feed_real_diagnostics():
    x = np.linspace(-1,1,65)
    a = z.broaden([z.Pole(.5,1.)], x, .1)
    s = z.Spectrum.from_density(x,a)
    assert z.suppression(s.grid, s.density, .01).suppressed
    assert z.spectral_distance(x, a, s.density) == 0.
    for bad in (a+1j, list(a+1j)):
        with pytest.raises((ValueError,TypeError)):
            z.suppression(x,bad,.01)
        with pytest.raises((ValueError,TypeError)):
            z.kramers_kronig(x,bad,[0])
    with pytest.raises((ValueError,TypeError)):
        z.Spectrum(x+.1j,a)


def test_named_constructors_distinguish_masses_from_density_and_imaginary_part():
    x = [-1.,0.,1.]
    s = z.Spectrum.from_imaginary_part(x,[0.,-np.pi,0.])
    assert s.moment(0) == 1.
    assert s(0.) == -np.pi*1j
    assert z.Spectrum.from_poles([z.Pole(2,1j)])(3.) == 1j
    assert z.Spectrum.from_density(x,[0.,1j,0.]).moment(0) == 1j
