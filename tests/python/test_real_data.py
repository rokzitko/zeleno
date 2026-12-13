import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("scalar", [complex,np.complex64,np.complex128])
def test_real_only_scalars(scalar):
    s = z.Spectrum.from_poles([z.Pole(1,1)])
    for f in (lambda x:z.Pole(x,1).energy, lambda x:z.RealFrequencyGF([0,1],[1,1],eta=x).eta,
              lambda x:z.fermi(x,1.), lambda x:s.imaginary_time(x,4.),
              lambda x:z.AdaptivePole(1.,x,1.).sensitivity,
              lambda x:z.diagnose_fermion(s,temperature=x)[-1].value):
        assert f(scalar(.25)) == f(.25)
        with pytest.raises(TypeError):
            f(scalar(.25+.125j))
    if hasattr(z,"matrix_dyson"):
        with pytest.raises(TypeError):
            z.project_damping(np.eye(2),scalar(.25+.125j))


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
