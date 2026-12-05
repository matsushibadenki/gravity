"""Momentum constraints and normalization for the interior master packet."""

import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline

from einstein_compatible_momentum_basis import R, amplitudes


def check():
    # The momentum representative u=a+2b=0 preserves compact support.
    master = sp.Function("P")(R)
    a, b, c, d = amplitudes(master, sp.S.Zero)
    assert sp.simplify(a.diff(R)+(2*a-2*c-6*b)/R) == 0
    assert sp.simplify(b.diff(R)+(3*b+c-2*d)/R) == 0
    coupling = (R**3*a).diff(R, 2)-(R**2*(a+2*c)).diff(R)+R*(-3*a+6*c)
    assert sp.simplify(coupling-master) == 0
    density = R**2*(a*a+12*b*b+2*c*c+12*d*d-(a+2*c)**2/2)
    primitive = -R*master**2/72
    assert sp.simplify(density-master**2/12-primitive.diff(R)) == 0

    x = 4*R-2
    displacement = R**3*sp.exp(1-1/(1-x*x))
    velocity = x*displacement
    # In the unit-speed master Hamiltonian with kinetic term P^2/12,
    # P=6*dot(Psi) and dot(P)=6*(Psi''-6*Psi/r^2).
    acceleration = displacement.diff(R, 2)-6*displacement/R**2
    nodes, weights = np.polynomial.legendre.leggauss(20)
    for label, profile in (("P", 6*velocity), ("dP/dt", 6*acceleration)):
        sample = sp.lambdify(R, tuple(item.subs(master, profile).doit()
                                     for item in (a, b, c, d)), "numpy", cse=True)
        for cells in (128, 256, 512, 1024):
            grid = np.linspace(0.25, 0.75, cells+1)
            values = np.zeros((4, cells+1))
            values[:, 1:-1] = sample(grid[1:-1])
            splines = [CubicSpline(grid**2, row, bc_type="clamped") for row in values]
            widths = np.diff(grid)[:, None]
            radius = (grid[1:, None]+grid[:-1, None])/2 + widths*nodes/2
            aa, bb, cc, dd = [spline(radius**2) for spline in splines]
            radial = 2*radius*splines[0](radius**2, 1)+(2*aa-2*cc-6*bb)/radius
            angular = 2*radius*splines[1](radius**2, 1)+(3*bb+cc-2*dd)/radius
            measure = widths*weights*radius**2/2
            scale = np.sqrt(np.sum(measure*(aa**2+12*bb**2+2*cc**2+12*dd**2)))
            errors = [np.sqrt(np.sum(measure*component**2))/scale
                      for component in (radial, angular)]
            print(f"{label:5s} cells={cells:4d} radial={errors[0]:.8g} angular={errors[1]:.8g}")


if __name__ == "__main__":
    check()


def compact_master_fields():
    """Return the displacement and its first two independent time jets."""
    x = 4*R-2
    displacement = R**3*sp.exp(1-1/(1-x*x))
    velocity = x*displacement
    acceleration = displacement.diff(R, 2)-6*displacement/R**2
    return displacement, velocity, acceleration


def compact_master_reference():
    import mpmath as mp

    function = sp.lambdify(R, compact_master_fields(), "mpmath", cse=True)

    def evaluate(r):
        return function(r) if mp.mpf(1)/4 < r < mp.mpf(3)/4 else (0, 0, 0)

    return evaluate


def compact_phase_profiles():
    """Return metric and momentum data in the production ADM time units."""
    import mpmath as mp

    displacement, velocity, acceleration = compact_master_fields()

    def metric(field):
        k = field.diff(R)+3*field/R
        return 6*field/R-2*k+R*k.diff(R), 0, k, 0

    canonical = sp.Function("P")(R)
    momentum_amplitudes = amplitudes(canonical, sp.S.Zero)

    def momentum(field):
        return tuple(component.subs(canonical, 3*field/8).doit()
                     for component in momentum_amplitudes)

    profiles = (metric(displacement), momentum(velocity),
                metric(velocity), momentum(acceleration))
    evaluators = [sp.lambdify(R, profile, "mpmath", cse=True) for profile in profiles]

    def evaluate(r):
        r = mp.mpf(r)
        if mp.mpf(1)/4 < r < mp.mpf(3)/4:
            return [function(r) for function in evaluators]
        return [(0, 0, 0, 0)]*4

    return evaluate
