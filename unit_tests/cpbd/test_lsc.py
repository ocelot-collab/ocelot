import numpy as np
from scipy.integrate import quad
from scipy.special import k0

from ocelot.common.globals import Z0, speed_of_light
from ocelot.cpbd.sc import LSC


def test_uniform_disk_on_axis_impedance():
    """Compare the integrated impedance in ohms to free-space radial quadrature."""
    gamma = 100.0
    radius = 1e-3  # m
    length = 0.37  # m
    wavenumbers = np.array([0.1, 1.0, 10.0]) * gamma / radius

    # Average the K0 Green function seen by an on-axis witness over the
    # uniform source disk. Its normalized radial measure is 2*u*du, u=r/radius.
    expected = [0j]
    for k in wavenumbers:
        kernel, _ = quad(lambda u: 2 * u * k0(k * radius * u / gamma), 0, 1)
        expected.append(1j * Z0 * length * k * kernel / (2 * np.pi * gamma**2))

    angular_frequencies = np.r_[0, speed_of_light * wavenumbers]
    actual = LSC(step_profile=True).imp_step_lsc(
        gamma=gamma, rb=radius, w=angular_frequencies, dz=length
    )
    np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=0)
