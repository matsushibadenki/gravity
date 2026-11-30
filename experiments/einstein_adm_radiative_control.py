"""Exact linear ADM evolution of a regular quadrupolar ball profile."""

import sympy as sp

from einstein_compatible_momentum_basis import R, amplitudes


def master_momentum(radial, angular_trace):
    return sp.expand(
        (R**3 * radial).diff(R, 2)
        - (R**2 * (radial + 2 * angular_trace)).diff(R)
        + R * (-3 * radial + 6 * angular_trace)
    )


def master_velocity(momentum, trace_coefficient):
    radial, mixed, angular_trace, shear = momentum
    trace = radial + 2 * angular_trace
    h = 2 * (radial - trace_coefficient * trace)
    b = 2 * mixed
    c = 2 * (angular_trace - trace_coefficient * trace)
    d = 2 * shear
    return sp.expand(R * (c + 3 * d + (h - R * c.diff(R)) / 2 - 3 * b) / 3)


def curvature_force(psi):
    """Evaluate minus the linear Einstein tensor in the flat ball."""
    k = sp.expand(psi.diff(R) + 3 * psi / R)
    h = sp.expand(6 * psi / R - 2 * k + R * k.diff(R))
    x, y, z = sp.symbols("x y z")
    coordinates = sp.Matrix([x, y, z])
    radius_squared = coordinates.dot(coordinates)
    quadrupole = (3 * z**2 - radius_squared) / 2
    metric = sp.expand(quadrupole * (
        sp.cancel(k / R**2).subs(R**2, radius_squared) * sp.eye(3)
        + sp.cancel((h - k) / R**4).subs(R**2, radius_squared)
        * (coordinates * coordinates.T)
    ))
    trace = sp.trace(metric)
    divergence = [
        sum(metric[i, j].diff(coordinates[i]) for i in range(3))
        for j in range(3)
    ]
    ricci = sp.Matrix(3, 3, lambda i, j: sp.expand((
        divergence[j].diff(coordinates[i]) + divergence[i].diff(coordinates[j])
        - sum(metric[i, j].diff(axis, 2) for axis in coordinates)
        - trace.diff(coordinates[i], coordinates[j])
    ) / 2))
    assert sp.expand(sp.trace(ricci)) == 0
    for j in range(3):
        assert sp.expand(sum(ricci[i,j].diff(coordinates[i]) for i in range(3))) == 0
    force = -ricci
    pole = force.subs({x: 0, y: 0, z: R})
    diagonal = force.subs({x: R/sp.sqrt(2), y: 0, z: R/sp.sqrt(2)})
    normal_flux = pole[2, 2]
    tangential_flux = -(diagonal[0, 0]-diagonal[2, 2])/3
    return (master_momentum(normal_flux, (pole[0, 0]+pole[1, 1])/2),
            sp.expand(normal_flux), sp.expand(tangential_flux))


def check():
    psi = R**3 * (1 - R**2)**3
    momentum = amplitudes(psi, sp.S.Zero)
    radial, mixed, angular_trace, shear = momentum
    assert sp.expand(radial.diff(R) + (2*radial - 2*angular_trace - 6*mixed)/R) == 0
    assert sp.expand(mixed.diff(R) + (3*mixed + angular_trace - 2*shear)/R) == 0
    assert radial.subs(R, 1) == mixed.subs(R, 1) == 0
    assert sp.expand(master_momentum(radial, angular_trace) - psi) == 0

    adm_velocity = master_velocity(momentum, sp.Rational(1, 2))
    reversed_legendre_velocity = master_velocity(momentum, 1)
    assert sp.expand(adm_velocity - psi / 6) == 0
    wave = sp.expand(psi.diff(R, 2) - 6 * psi / R**2)
    force, radial_flux_derivative, tangential_flux_derivative = curvature_force(psi)
    assert sp.expand(force - 6 * wave) == 0
    assert radial_flux_derivative.subs(R, 1) == tangential_flux_derivative.subs(R, 1) == 0
    print("Exact boundary control: radial and tangential flux derivatives vanish at the seam")
    # The piecewise polynomial control has finite regularity at the seam.
    # Its second and fourth time derivatives follow from the master equation.
    next_wave = sp.expand(wave.diff(R, 2) - 6 * wave / R**2)
    assert wave.subs(R, 1) == 0 and wave.diff(R).subs(R, 1) == -48
    assert next_wave.subs(R, 1) == -864
    assert sp.integrate(psi**2, (R, 0, 1)) == sp.Rational(1024, 969969)
    assert sp.integrate(psi * wave * sp.Rational(6, 16), (R, 0, 1)) == -sp.Rational(192, 12155)

    trace = radial + 2 * angular_trace
    trace_laplacian = sp.expand(trace.diff(R, 2) + 2*trace.diff(R)/R - 6*trace/R**2)
    velocity_error = sp.expand(reversed_legendre_velocity - adm_velocity)
    assert sp.expand(velocity_error - R*(R*trace.diff(R)-3*trace)/6) == 0
    assert trace_laplacian != 0
    print("Exact ADM: master velocity = P/6 and master force = 6*(Psi''-6*Psi/r^2)")
    print("Polynomial control at seam: second time derivative of Psi' = -48, fourth time derivative of Psi = -864")
    print("Reversed-Legendre control master velocity error:", sp.factor(velocity_error))
    print("Reversed-Legendre control scalar-constraint velocity:", sp.factor(2 * trace_laplacian))


if __name__ == "__main__":
    check()
