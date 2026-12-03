"""A causal Dirichlet-wave iteration for the local elastic curvature equations."""

import numpy as np
from scipy.linalg import block_diag

from tilted_adm_elastic_domain import spherical_dtn
from tilted_adm_elastic_walls import MATERIAL, ORIENTATION, WALLS, boundary_forms


def local_boundary_matrices():
    """Two local wall variables per side, u = 2 r^3 R_trtr and v = 2 r q sigma."""
    angular, spring = [], []
    for r, sign, (mass, gradient, k) in zip(WALLS, ORIENTATION, MATERIAL):
        inverse_mass = np.diag([sign, 1/(mass-sign)])
        principal = np.array([[sign/2, -sign/2], [-sign/2, gradient-1.5*sign]])
        lower = np.array([[0., sign], [0., k+2*sign]])
        angular.append(inverse_mass @ principal/r**2)
        spring.append(inverse_mass @ lower/r**2)
    send = np.eye(4)[[0, 2]]
    receive = send.T @ np.diag(ORIENTATION/WALLS)
    return block_diag(*angular), block_diag(*spring), send, receive


def master_dtn(ell, rate):
    """Convert the spherical orbital map for u/r to the map for u."""
    scalar = spherical_dtn(ell, -1j*rate)
    return WALLS[:, None]*scalar/WALLS[None, :]+np.diag(ORIENTATION/WALLS)


def causal_certificate(gamma):
    """Uniform bounds on the retarded Dirichlet and free wall resolvents."""
    principal, lower, _, receive = local_boundary_matrices()
    width = np.diff(WALLS)[0]
    # The multiplier X is -1/+1 at the walls and linear in between.
    # Its derivative and the relative derivative of q/r^2 bound the Rellich remainder.
    rellich = (2/width+2/WALLS[0])/gamma+2
    dirichlet_constant = (rellich+np.sqrt(rellich**2+4))/2
    eigenvalues, basis = np.linalg.eig(principal)
    assert np.all(eigenvalues > 0)
    decomposition = np.linalg.cond(basis)
    weighted_free_constant = decomposition*(1+1/(WALLS[0]*np.sqrt(eigenvalues.min())))
    iteration_bound = weighted_free_constant/gamma*(
        np.linalg.norm(receive, ord=2)*dirichlet_constant+np.linalg.norm(lower, ord=2)/gamma)
    speeds = np.reshape(eigenvalues, (2, 2))*WALLS[:, None]**2
    assert np.all(speeds < 1)
    return dirichlet_constant, iteration_bound


def check_local_rows():
    """Recover the symmetric massive wall form and test the two exceptional charge histories."""
    angular, lower, send, receive = local_boundary_matrices()
    rates = (.18+1.4j, 1.5+.93j)
    max_defect = 0.
    for ell in (2, 15, 512):
        q = ell*(ell+1)
        conversion = np.diag(np.tile([1., np.sqrt((q-2)/q)], 2))
        m, k = boundary_forms(WALLS, ell)
        mass = block_diag(*m)
        stiffness = block_diag(*k)
        for rate in rates:
            actual = conversion @ (rate**2*np.eye(4)+q*angular+lower)
            expected = np.linalg.solve(mass, rate**2*mass+stiffness) @ conversion
            error = np.linalg.norm(actual-expected)/np.linalg.norm(expected)
            max_defect = max(max_defect, error)
        np.testing.assert_allclose(conversion @ receive, np.linalg.solve(mass, send.T),
                                   atol=3e-15, rtol=0)
    assert max_defect < 1e-13

    for ell in (0, 1):
        q = ell*(ell+1)
        t = .21
        # Birkhoff mass and the affine, Lorenz-gauge electric dipole.
        mass_or_charge = .37+.19*t if ell == 1 else .37
        u = -(6 if ell == 1 else 4)*mass_or_charge/WALLS**ell
        du = -ell*u/WALLS
        ddu = ell*(ell+1)*u/WALLS**2
        np.testing.assert_allclose(ddu-q*u/WALLS**2, 0., atol=5e-16)
        size = np.array([.12, -.19])
        size_slots = np.eye(4)[[1, 3]].T
        mass, gradient, spring = MATERIAL.T
        size_stiffness = (gradient-1.5*ORIENTATION)*q+spring+2*ORIENTATION
        independent_sigma_acceleration = ((ORIENTATION*u/(4*WALLS)-size_stiffness*size)
                                          /(WALLS**2*(mass-ORIENTATION)))
        values = send.T @ u+q*size_slots @ (2*WALLS*size)
        acceleration = q*size_slots @ (2*WALLS*independent_sigma_acceleration)
        residual = acceleration+(q*angular+lower) @ values+receive @ (ORIENTATION*du)
        np.testing.assert_allclose(residual, 0., atol=1e-15)
        if ell == 0:
            # q=0 removes v, so the physical size is retained by its own forced row.
            np.testing.assert_allclose(independent_sigma_acceleration,
                                       (-ORIENTATION*.37/WALLS-(spring+2*ORIENTATION)*size)
                                       / (WALLS**2*(mass-ORIENTATION)), atol=1e-16)
    # The stationary magnetic spin has master profile J/r at ell=1.
    odd = .24/WALLS
    np.testing.assert_allclose(-.24/WALLS**2+odd/WALLS, 0., atol=1e-16)
    return max_defect


def check():
    gamma = 128.
    dirichlet_bound, contraction = causal_certificate(gamma)
    assert contraction < .5
    angular, lower, send, receive = local_boundary_matrices()
    largest_dtn, largest_iteration = 0., 0.
    for ell in (0, 1, 2, 16, 64, 256, 1024):
        q = ell*(ell+1)
        for factor in (.55, .81, 1., 1.2, 2.3):
            rate = gamma+1j*factor*(ell+.5)/WALLS[1]
            dtn = master_dtn(ell, rate)
            weight = abs(rate)+np.sqrt(q)/WALLS[0]
            dtn_norm = np.linalg.norm(dtn, ord=2)/weight
            free = rate**2*np.eye(4)+q*angular
            perturbation = lower+receive @ dtn @ send
            iteration = np.linalg.solve(free, perturbation)
            largest_dtn = max(largest_dtn, dtn_norm)
            largest_iteration = max(largest_iteration, np.linalg.norm(iteration, ord=2))
    assert largest_dtn < dirichlet_bound and largest_iteration < contraction
    return check_local_rows(), (dirichlet_bound, contraction), (largest_dtn, largest_iteration)


if __name__ == '__main__':
    print('Local-row error, certified DtN and contraction bounds, sampled norms:', check())
