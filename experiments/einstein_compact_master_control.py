"""Refine the ADM scalar constraint on an interior quadrupole packet."""

import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline


def check():
    r = sp.symbols("r", positive=True)
    left, right = sp.Rational(1, 4), sp.Rational(3, 4)
    x = (2*r-left-right)/(right-left)
    bump = sp.exp(1-1/(1-x*x))
    # Allow the initial velocity to vary independently of the displacement.
    displacement = r**3*bump
    velocity = x*displacement
    acceleration = displacement.diff(r, 2)-6*displacement/r**2
    nodes, weights = np.polynomial.legendre.leggauss(20)
    for name, field in (("metric", displacement), ("velocity", velocity),
                        ("acceleration", acceleration)):
        k = field.diff(r)+3*field/r
        h = 6*field/r-2*k+r*k.diff(r)
        amplitudes = sp.lambdify(r, (k/r**2, (h-k)/r**4), "numpy", cse=True)
        curvature_formula = -2*k.diff(r, 2)+(2*h.diff(r)-6*k.diff(r))/r+(8*h+4*k)/r**2
        assert sp.simplify(curvature_formula) == 0
        for cells in (64, 128, 256, 512, 1024):
            grid = np.linspace(float(left), float(right), cells+1)
            raw = np.zeros((2, cells+1))
            raw[:, 1:-1] = amplitudes(grid[1:-1])
            a, d = (CubicSpline(grid**2, values, bc_type="clamped") for values in raw)
            radius = (grid[1:, None]+grid[:-1, None])/2 + np.diff(grid)[:, None]*nodes/2
            s = radius**2
            # K=s A, H=K+s^2 D in the original spherical tensor chart.
            metric_k = s*a(s)
            kr = 2*radius*(a(s)+s*a(s, 1))
            krr = 2*(a(s)+s*a(s, 1))+4*s*(2*a(s, 1)+s*a(s, 2))
            metric_h = metric_k+s*s*d(s)
            hr = kr+2*radius*(2*s*d(s)+s*s*d(s, 1))
            curvature = -2*krr+(2*hr-6*kr)/radius+(8*metric_h+4*metric_k)/s
            measure = np.diff(grid)[:, None]*weights*s/2
            residual = np.sqrt(np.sum(measure*curvature**2))
            exact_a, exact_d = amplitudes(radius)
            exact_k = s*exact_a
            exact_h = exact_k+s*s*exact_d
            error = np.sqrt(np.sum(measure*((metric_h-exact_h)**2+2*(metric_k-exact_k)**2)))
            assert np.max(np.abs(a(grid[[0, -1]]**2, 1))) < 1e-9
            scale = np.sqrt(np.sum(measure*(exact_h**2+2*exact_k**2)))
            print(f"{name:12s} cells={cells:4d} "
                  f"scalar_per_metric={residual/scale:.8g} relative_metric={error/scale:.8g}")


if __name__ == "__main__":
    check()
