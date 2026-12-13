"""Independent adaptive MP-RK reference and high-precision crossing checks."""
import mpmath as mp
import pytest
from tbr.atmosphere import Extinction
from tbr.model import make_model
from tbr.mp_rk_control import trace
from tbr.paths import ABS_FILE
from scripts.m4b2h_math import solve

@pytest.mark.parametrize('height,theta',[(2500.,90.6641604010025),(2900.,90.21303258145363)])
def test_mp_rk_against_independent_quadrature(height,theta):
    extinction=Extinction.from_file(ABS_FILE)
    model=make_model('primary',extinction,400.)
    control=trace(model,extinction,theta,height,rtol='1e-19',digits=50)
    reference=solve(height,theta=theta)
    error=mp.sqrt((control['x']-reference['x'])**2+(control['z']-reference['z'])**2)
    assert error < mp.mpf('1e-10')
    assert abs(control['Lopt']-reference['Lopt']) < mp.mpf('1e-10')
    assert abs(control['tau']-reference['tau']) < mp.mpf('1e-12')
    assert abs(control['crossing_radial_residual']) < mp.mpf('1e-20')
    assert control['steps'] > 0
