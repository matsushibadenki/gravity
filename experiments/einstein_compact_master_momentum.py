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


def compact_support(packet):
    return ((sp.S.Zero, sp.Rational(2, 3)) if packet == "spline"
            else (sp.Rational(1, 4), sp.Rational(3, 4)))


def compact_master_fields(packet="smooth"):
    """Return the displacement and its first two independent time jets."""
    if packet == "spline":
        cut = 1 - (3 * R / 2)**2
        displacement, velocity = R**3 * cut**4, R**3 * cut**3
    else:
        x = 4*R-2
        bump = R**3*sp.exp(1-1/(1-x*x))
        if packet == 'even':
            displacement = (1-x*x/2)*bump
            velocity = (1-x*x)*bump
        else:
            displacement, velocity = bump, x*bump
    acceleration = displacement.diff(R, 2)-6*displacement/R**2
    return displacement, velocity, acceleration


def compact_master_reference(packet="smooth"):
    import mpmath as mp

    function = sp.lambdify(R, compact_master_fields(packet), "mpmath", cse=True)
    lower, upper = map(mp.mpf, compact_support(packet))

    def evaluate(r):
        return function(r) if lower < r < upper else (0, 0, 0)

    return evaluate


def smooth_compact_jets(sample_floor=0, packet='smooth'):
    """Analytic radial jets in s=r^2 for the smooth displacement and momentum."""
    import mpmath as mp

    displacement, velocity, _ = compact_master_fields(packet)
    jets = []
    for value,count in ((displacement/R**3,5),(3*velocity/(8*R**3),3)):
        for _ in range(count):
            jets.append(value)
            value = value.diff(R)/(2*R)
    function = sp.lambdify(R,jets,'mpmath',cse=True)
    lower,upper = map(mp.mpf,compact_support('smooth'))

    def evaluate(s):
        r = mp.sqrt(s)
        values = function(r) if lower < r < upper else [mp.mpf(0)]*8
        return tuple(np.asarray([value if abs(value) >= sample_floor else mp.mpf(0)],dtype=object)
                     for value in values)

    return evaluate


def master_metric(field):
    trace = field.diff(R) + 3 * field / R
    return 6 * field / R - 2 * trace + R * trace.diff(R), 0, trace, 0


def master_velocity_shift(velocity):
    """Identify the shift in the continuum DeWitt velocity of a master momentum."""
    a, b, c, d = amplitudes(3 * velocity / 8, sp.S.Zero)
    trace = a + 2 * c
    dewitt = (32 * (a-trace/2), 32*b, 32 * (c-trace/2), 32*d)
    tangential = velocity / R
    radial = -(R * velocity.diff(R) + 3 * velocity) / (2 * R**3)
    shift = (2*tangential + 2*R*tangential.diff(R) + 6*R**2*radial + 2*R**3*radial.diff(R),
             tangential + R*tangential.diff(R)/2 + R**2*radial,
             -tangential + 2*R**2*radial, tangential)
    assert all(sp.simplify(full - master - gauge) == 0
               for full, master, gauge in zip(dewitt, master_metric(velocity), shift))
    return tangential, radial


def compact_spatial_reference(packet="smooth"):
    """Derive the strong Einstein spatial force on the exact compact metric."""
    import mpmath as mp

    metric = tuple(sp.Function(name)(R) for name in ("H", "B", "K", "D"))
    h, b, k, d = metric
    difference = R * k.diff(R) - h
    shear = R * d.diff(R)
    density = (difference**2 / 2 + 6 * difference * b - 3 * shear**2
               + 12 * shear * (b - d) + 2 * h * (k + 3 * d) + 6 * b**2 - 6 * d**2)
    master = sp.Function("Psi")(R)
    rw = dict(zip(metric, master_metric(master)))
    force = []
    for variation, weight in zip(metric, (1, 12, 2, 12)):
        euler = density.diff(variation) - density.diff(variation.diff(R)).diff(R)
        force.append(sp.simplify(euler.subs(rw).doit() / (16 * weight * R**2)))

    master_force = amplitudes(sp.Rational(3, 8) * (master.diff(R, 2) - 6 * master / R**2), sp.S.Zero)
    lapse = (master.diff(R) + 3 * master / R) / 32
    laplace = lapse.diff(R, 2) + 2 * lapse.diff(R) / R - 6 * lapse / R**2
    lapse_force = (lapse.diff(R, 2) - laplace, lapse.diff(R) / R - lapse / R**2,
                   lapse.diff(R) / R - 3 * lapse / R**2 - laplace, lapse / R**2)
    assert all(sp.simplify(left - right - gauge) == 0
               for left, right, gauge in zip(force, master_force, lapse_force))

    displacement, _, _ = compact_master_fields(packet)
    exact_metric = master_metric(displacement)
    fields = (exact_metric[0], exact_metric[2], R * exact_metric[2].diff(R),
              *(component.subs(master, displacement).doit() for component in force))
    evaluate = sp.lambdify(R, fields, "mpmath", cse=True)
    lower, upper = map(mp.mpf, compact_support(packet))

    def compact(r):
        return evaluate(r) if lower < r < upper else (0,) * 7

    return compact


def compact_phase_profiles(packet="smooth"):
    """Return metric and momentum data in the production ADM time units."""
    import mpmath as mp

    displacement, velocity, acceleration = compact_master_fields(packet)

    canonical = sp.Function("P")(R)
    momentum_amplitudes = amplitudes(canonical, sp.S.Zero)

    def momentum(field):
        return tuple(component.subs(canonical, 3*field/8).doit()
                     for component in momentum_amplitudes)

    profiles = (master_metric(displacement), momentum(velocity),
                master_metric(velocity), momentum(acceleration))
    evaluators = [sp.lambdify(R, profile, "mpmath", cse=True) for profile in profiles]
    lower, upper = map(mp.mpf, compact_support(packet))

    def evaluate(r):
        r = mp.mpf(r)
        if lower < r < upper:
            return [function(r) for function in evaluators]
        return [(0, 0, 0, 0)]*4

    return evaluate


def compact_spline_knots(edges, continuity):
    """Use the penultimate tensor knot as the end of the packet trial space."""
    squares = [r*r for r in edges[:-1]]
    return [squares[0]]*5 + [s for s in squares[1:-1] for _ in range(4-continuity)] + [squares[-1]]*5


def compact_spline_amplitudes(s, value, first, second=None):
    """Reconstruct the tensor amplitudes from a scalar r^3 f(r^2)."""
    if second is None:
        return s*value/6, -s*value/12, s*(2*s*first + 7*value)/12, s*value/12
    angular = 2*s*(s*first + 3*value)
    return angular + s*s*(14*first + 4*s*second), 0, angular, 0


def compact_spline_loads(edges, tensor_knots, transform, spline_values, nodes, weights):
    """Lift compact master splines through the production tensor Gram matrix."""
    import mpmath as mp

    displacement_knots = compact_spline_knots(edges, 3)
    momentum_knots = compact_spline_knots(edges, 1)
    # Drop the endpoint modes to make the zero extension C^3 and C^1.
    metric_count = len(displacement_knots)-5-4
    momentum_count = len(momentum_knots)-5-2
    metric_load = mp.zeros(transform.rows, metric_count)
    momentum_load = mp.zeros(transform.rows, momentum_count)
    master_gram, master_load = mp.zeros(momentum_count), mp.zeros(momentum_count, 1)
    target_squared = mp.mpf(0)
    reference = compact_master_reference()
    cuts = sorted({*edges, *(mp.mpf(i)/32 for i in range(1, 32))})
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        for node, weight in zip(nodes, weights):
            r = (lo+hi+(hi-lo)*node)/2
            s = r*r
            measure = (hi-lo)*weight/2
            target = 3*reference(r)[1]/8
            target_squared += measure*target**2
            if r >= edges[-2]:
                continue
            shape, _ = spline_values(tensor_knots, s)
            value, first, second = spline_values(displacement_knots, s, second=True)
            p_value, p_first = spline_values(momentum_knots, s)
            p_values = mp.matrix(p_value[:momentum_count])*r**3
            master_gram += measure*(p_values@p_values.T)
            master_load += (measure*target)*p_values
            q_tensors = [compact_spline_amplitudes(s, *jet)
                         for jet in zip(value[:metric_count], first[:metric_count], second[:metric_count])]
            p_tensors = [compact_spline_amplitudes(s, *jet)
                         for jet in zip(p_value[:momentum_count], p_first[:momentum_count])]
            for load, tensors in ((metric_load, q_tensors), (momentum_load, p_tensors)):
                for j, (a, b, c, d) in enumerate(tensors):
                    dual = (s*(a+2*c), a+6*b-c+6*d, s*(2*a+6*b), s*s*a)
                    for i, basis in enumerate(shape):
                        if basis:
                            factor = measure*s*mp.mpf(".8")*basis
                            for k, coefficient in enumerate(dual):
                                load[4*i+k, j] += factor*coefficient
    whitener = mp.cholesky(master_gram)**-1
    target_norm = mp.sqrt(target_squared)
    coefficients = whitener@master_load/target_norm
    error = mp.sqrt(max(0, 1 - (coefficients.T@coefficients)[0]))
    print(f"Compact spline lift: support=0..{mp.nstr(edges[-2], 9)}, metric modes={metric_count}, "
          f"momentum modes={momentum_count}, relative master momentum error={mp.nstr(error, 9)}", flush=True)
    return transform@metric_load, target_norm*transform@momentum_load@whitener.T, coefficients
