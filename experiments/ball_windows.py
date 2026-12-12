"""Three-dimensional cosine averages for a ball of phase x = k*r."""

from math import sin

from scipy.special import spherical_jn


def ball_minus_surface(x):
    """Volume mean minus surface mean of cos(k z), including the zero mode."""
    # 3*j1(x)/x - j0(x) = j2(x). Direct subtraction loses the curvature signal.
    return float(spherical_jn(2, abs(x)))


def surface_minus_one(x):
    """Surface mean of cos(k z) - 1, even for very short radii."""
    # x*j1(x) = sinc(x) - cos(x). Both terms below scale as x squared.
    x = abs(x)
    return x * float(spherical_jn(1, x)) - 2 * sin(x / 2)**2


def ball_minus_one(x):
    """Volume mean of cos(k z) - 1."""
    return surface_minus_one(x) + ball_minus_surface(x)
