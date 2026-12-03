"""Compare a moving interval in laboratory and measured-rod coordinates."""

import numpy as np
from scipy.linalg import eigh
from scipy.special import ndtr

from free_boson_clock_field import bump, joint_stiffness
from free_boson_moving_cut import entropy, ground_covariance


WIDTH = 1.
DISPLACEMENT = 0.5
CLOCK_VARIANCE = 0.1
ROD_NOISE = 0.06
PROBE_NOISE = 0.04


def marker_state(coupling):
    # The rod origin and the probe are trapped positions in length units.
    stiffness = np.array([[25.**2, coupling*25*16], [coupling*25*16, 16.**2]])
    position, momentum = ground_covariance(stiffness)
    return np.array([0.12, 0.35]), position, momentum


def marker_readouts(mean, position, momentum):
    """Return both descriptions of the noisy rod and relative probe outcomes."""
    ruler = np.array([[1., 0.], [-1., 1.]])
    dual = np.linalg.inv(ruler).T
    np.testing.assert_allclose(ruler @ dual.T, np.eye(2))
    transformed_p = dual @ momentum @ dual.T
    assert np.min(np.linalg.eigvalsh(transformed_p)) > 0

    noise = np.diag([ROD_NOISE**2, PROBE_NOISE**2])
    # In the lab the meter reads R and P-R. In the rod basis it reads R and u.
    rr, rp, pp = position[0, 0], position[0, 1], position[1, 1]
    lab = np.array([mean[0], mean[1]-mean[0]]), np.array([
        [rr, rp-rr], [rp-rr, pp+rr-2*rp],
    ]) + noise
    rod = ruler @ mean, ruler @ position @ ruler.T + noise
    return lab, rod


def probe_cdf(readouts, reading, points):
    mean, covariance = readouts
    gain = covariance[1, 0]/covariance[0, 0]
    conditional_mean = mean[1]+gain*(reading-mean[0])
    conditional_variance = covariance[1, 1]-gain*covariance[0, 1]
    return ndtr((points-conditional_mean)/np.sqrt(conditional_variance))


def record_cells(spacing, mean, deviation):
    """Integrate the continuous Gaussian record on cells with a fixed site mask."""
    lower = int(np.floor((mean-9*deviation)/spacing))
    upper = int(np.ceil((mean+9*deviation)/spacing))
    edges = spacing*np.arange(lower, upper+1)
    z = (edges-mean)/deviation
    weights = np.where(z[:-1] < 0, np.diff(ndtr(z)), -np.diff(ndtr(-z)))
    omitted = ndtr(z[0])+ndtr(-z[-1])
    np.testing.assert_allclose(weights.sum()+omitted, 1., atol=2e-15, rtol=0)
    return edges, weights/weights.sum(), omitted


def interval_indices(coordinates, start, length):
    distance = (coordinates-start) % length
    selected = np.flatnonzero(distance < WIDTH)
    return selected[np.argsort(distance[selected])]


def restrict(covariance, indices):
    return covariance[np.ix_(indices, indices)]


def clock_profile(coordinates, center, length):
    weights = bump((coordinates-center+length/2) % length-length/2, 0.25)
    return weights/np.linalg.norm(weights)


def condition_clock(probe, modes, position_weight):
    support = probe != 0
    observed = probe[support] @ modes[support]
    weighted = observed*position_weight
    return weighted, observed @ weighted + CLOCK_VARIANCE


def erased_renyi(weights, states):
    """Purity of the mixture on ordered canonical interval sites."""
    position, momentum = np.moveaxis(np.asarray(states), 1, 0)
    purity = 0.
    for i, weight in enumerate(weights):
        overlaps = np.ones(i+1)
        # The selected zero clock reading and the independent rod give zero means.
        # Factor the Gaussian overlap into its position and momentum blocks.
        for block in (position, momentum):
            roots = np.linalg.cholesky(block[:i+1]+block[i])
            overlaps /= np.prod(np.diagonal(roots, axis1=-2, axis2=-1), axis=-1)
        purity += weight*(2*(weights[:i] @ overlaps[:i])+weight*overlaps[i])
    return -np.log(purity)


def interval_response_data(spacing, length, epsilon, edges, weights, coupling=0.6,
                           source_phase=0, erase=False):
    """Evaluate the same vacuum and interval via two orders of reduction."""
    stiffness, signed_x = joint_stiffness(spacing, length, epsilon, source_phase, coupling)
    frequencies2, modes = eigh(stiffness, overwrite_a=True, check_finite=False, driver="evd")
    omega = np.sqrt(frequencies2)
    sites = len(signed_x)
    lab_x = spacing*np.arange(sites)
    matter, clock = modes[:sites], modes[sites:]
    x_weight = 0.5/omega
    x_matter = (matter*x_weight) @ matter.T
    p_matter = (matter*(0.5*omega)) @ matter.T
    lab_meter = clock_profile(lab_x, 0., length)
    lab_observed, lab_variance = condition_clock(lab_meter, clock, x_weight)
    lab_cross = matter @ lab_observed
    lab_conditioned = x_matter-np.outer(lab_cross, lab_cross)/lab_variance

    # The endpoints are grid-aligned relative to the origin, so site masks
    # are constant inside each open record cell for both intervals.
    records = (edges[:-1]+edges[1:])/2
    width_sites = round(WIDTH/spacing)
    entropies = np.empty((len(records), 2, 2))
    erased_states = [[[], []], [[], []]]
    meter_error = 0.
    for i, reading in enumerate(records):
        pivot = int(np.floor(reading/spacing))
        order = (np.arange(sites)+pivot) % sites
        rod_x = lab_x+(pivot*spacing-reading)
        rod_meter = clock_profile(rod_x, -reading, length)
        rod_observed, rod_variance = condition_clock(rod_meter, clock[order], x_weight)
        meter_error = max(meter_error, abs(rod_variance-lab_variance),
                          np.max(abs(rod_meter-lab_meter[order])))

        for j, displacement in enumerate((0., DISPLACEMENT)):
            lab_sites = interval_indices(lab_x, reading+displacement, length)
            rod_sites = order[interval_indices(rod_x, displacement, length)]
            np.testing.assert_array_equal(lab_sites, rod_sites)
            assert len(lab_sites) == width_sites
            lab = restrict(lab_conditioned, lab_sites), restrict(p_matter, lab_sites)
            rod_cross = matter[rod_sites] @ rod_observed
            rod = (restrict(x_matter, rod_sites)-np.outer(rod_cross, rod_cross)/rod_variance,
                   restrict(p_matter, rod_sites))
            for frame, state in enumerate((lab, rod)):
                entropies[i, frame, j] = entropy(state, 0, width_sites)
                if erase:
                    erased_states[frame][j].append(state)

    moving = entropies[:, :, 1]-entropies[:, :, 0]
    erased = None
    if erase:
        erased = np.array([erased_renyi(weights, states[1])-erased_renyi(weights, states[0])
                           for states in erased_states])
    fixed = entropy((lab_conditioned, p_matter), round(DISPLACEMENT/spacing), width_sites)
    fixed -= entropy((lab_conditioned, p_matter), 0, width_sites)
    return moving, erased, fixed, meter_error


def compare(spacing, length=8, amplitude=0.005, marker_coupling=-0.4, source_phase=0,
            erase=False, clock_coupling=0.6):
    mean, x, p = marker_state(marker_coupling)
    lab, rod = marker_readouts(mean, x, p)
    assert np.isclose(WIDTH/spacing, round(WIDTH/spacing))
    assert np.isclose(DISPLACEMENT/spacing, round(DISPLACEMENT/spacing))
    edges, weights, omitted = record_cells(spacing, lab[0][0], np.sqrt(lab[1][0, 0]))
    rod_edges, rod_weights, _ = record_cells(spacing, rod[0][0], np.sqrt(rod[1][0, 0]))
    np.testing.assert_array_equal(edges, rod_edges)
    points = np.linspace(-2., 2., 401)
    cdf_error = max(np.max(abs(probe_cdf(lab, y, points)-probe_cdf(rod, y, points)))
                    for y in (edges[:-1]+edges[1:])/2)
    if marker_coupling == 0:
        # Independent R and P can still have a correlated record and separation.
        y = 0.25
        posterior_rod = x[0, 0]*ROD_NOISE**2/(x[0, 0]+ROD_NOISE**2)
        posterior_mean = mean[0]+x[0, 0]*(y-mean[0])/(x[0, 0]+ROD_NOISE**2)
        expected = ndtr((points-mean[1]+posterior_mean)
                        / np.sqrt(x[1, 1]+posterior_rod+PROBE_NOISE**2))
        np.testing.assert_allclose(probe_cdf(rod, y, points), expected, atol=1e-14, rtol=0)

    minus, plus = [interval_response_data(spacing, length, sign*amplitude, edges, weights,
                                         clock_coupling, source_phase, erase)
                   for sign in (-1, 1)]
    branch_derivatives = (plus[0]-minus[0])/(2*amplitude)
    # Each frame supplies its own record density and regional covariance.
    response = np.array([weights @ branch_derivatives[:, 0], rod_weights @ branch_derivatives[:, 1]])
    erased = (plus[1]-minus[1])/(2*amplitude) if erase else None
    return {
        "response": response,
        "erased": erased,
        "fixed": (plus[2]-minus[2])/(2*amplitude),
        "record_error": np.max(abs(weights-rod_weights)),
        "cdf_error": cdf_error,
        "branch_error": np.max(abs(np.diff(branch_derivatives, axis=1))),
        "clock_error": max(minus[3], plus[3]),
        "boundary_bias": weights @ edges[1:]-lab[0][0],
        "boundary_cdf_error": max(weights),
        "omitted_probability": omitted,
    }


def check():
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    results = []
    for spacing in spacings:
        result = compare(spacing, erase=True)
        results.append(result)
        print(f"a={spacing:g} L=8 {result}", flush=True)
        assert max(result[key] for key in ("record_error", "cdf_error", "clock_error")) < 2e-13
        assert result["branch_error"] < 2e-9
        assert abs(result["erased"][0]-result["erased"][1]) < 2e-9
        assert abs(result["response"][0]-result["fixed"]) > 1e-3
        assert abs(result["boundary_bias"]-spacing/2) < 1e-12
    assert np.all(np.diff([result["boundary_cdf_error"] for result in results]) < 0)
    for key in ("response", "erased"):
        data = np.array([r[key] for r in results])
        linear = np.polynomial.polynomial.polyfit(spacings[-3:], data[-3:], 1)[0]
        quadratic = np.polynomial.polynomial.polyfit(spacings, data, 2)[0]
        print(f"{key} continuum fits, linear={linear}, quadratic={quadratic}", flush=True)
    for label, options in (
        ("half source step", {"amplitude": 0.0025}),
        ("larger box", {"length": 12}),
        ("half-cell source placement", {"source_phase": 0.5}),
        ("independent marker state", {"marker_coupling": 0}),
        ("decoupled clock", {"clock_coupling": 0}),
    ):
        result = compare(1/64, erase=True, **options)
        print(f"{label}, a=1/64 {result}", flush=True)
        assert result["branch_error"] < 2e-9
        assert result["cdf_error"] < 2e-13


if __name__ == "__main__":
    np.set_printoptions(precision=11)
    check()
