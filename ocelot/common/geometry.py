import numpy as np


def get_tilt_matrix(psi):
    """
    Return the rotation matrix for a tilt of angle ``psi`` around the s-axis.

    MAD-8 Eq. 9.7.
    """
    c = np.cos(psi)
    s = np.sin(psi)
    return np.array([
        [c, -s, 0],
        [s,  c, 0],
        [0,  0, 1]
    ])


def get_bend_matrix(angle):
    """Local exit frame of a horizontal bend. Positive angles turn towards -x."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, 0., -s], [0., 1., 0.], [s, 0., c]])


def thin_rotation_geometry(rotation):
    """A zero-length turn applies its full rotation at both exit and midpoint."""
    return np.zeros(3), rotation, np.zeros(3), rotation.copy()
