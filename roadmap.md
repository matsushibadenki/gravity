# Quantum Information Emergent Gravity (QIEG) Research Roadmap

Updated 1 December 2026

## Research objective and current scope

QIEG studies whether entropy and spacetime geometry emerge from the same quantum information structure. The microscopic inputs are a subsystem structure, a quantum state, and a self-adjoint Hamiltonian or constraint. The goal is to derive spatial geometry, causal dynamics, and a gravitational response with the same independently calculated coupling in one model.

At low energies, a smooth Lorentzian metric, a local conformal vacuum, an orientation-independent area coefficient, and fixed-volume entanglement equilibrium give the linearized semiclassical Einstein equation. In natural units, the matching is $G_{\mathrm N}=1/(4\eta)$. Its covariant two-derivative completion is $G_{\mu\nu}+\Lambda g_{\mu\nu}=8\pi G_{\mathrm N}\langle T_{\mu\nu}\rangle$. The completion uses the additional assumption of a two-derivative metric effective theory. Microscopic equilibrium and the values of $\eta$ and $\Lambda$ remain open. [Jacobson, *Entanglement Equilibrium and the Einstein Equation*](https://arxiv.org/abs/1505.04753) · [Casini, Huerta, and Myers, spherical modular flow](https://arxiv.org/abs/1102.0440)

## Status

- 🟢 [Done] Implemented in the current workspace
- 🟠 [Next] High-priority unfinished work
- 🔴 [Later] Planned work after the nearest milestones
- ⭕️ [Pending] On hold because it cannot be tested in the development environment

## Current research decision

Retain the microscopic emergence objective. Give the source-free vacuum Einstein benchmark the next calculation. Its reference dynamics are independently available in master variables, so it can distinguish a discretization error from a restriction imposed by the continuum junction or boundary state.

- 🟢 [Done] On two four-cell subdivisions the exactly represented regular $p=3$ lift passes the primary junction conditions and fails a stage 6 preservation row through the bulk spatial Hamiltonian. The sampled field is still reachable through stage 49 with coarse lapse tests. The first loss of master rank occurs at stage 50, or at stage 42 on imposing the four additional lapse moments. These are two knot placements at the same resolution. The continuum origin of the loss remains open. [Preservation results](#preservation-of-seam-matched-master-initial-data)
- 🟠 [Next] Start with the exact $p=3$ profile, its independent conjugate momentum, and the same collar, wall and seam data in both formulations. Compare master evolution lifted into ADM variables against the ADM Hamiltonian flow after solving for allowed multipliers. Test both the derivative of the scalar and momentum constraints and the induced master velocity. Trace the first discrepancy to its bulk or surface term. Repeat on a genuinely finer nested tensor mesh with the lapse and shift test spaces held fixed, then vary the test space separately. Report normalized residuals and profile reachability against the independent reference. Use $p=8$ as a second control and track its reconstruction error separately.
- 🟠 [Next] Use the result to choose the formulation. If the continuum junction admits the wave and the discrete discrepancy persists under refinement, revise the implicated tensor or constraint discretization and repeat the benchmark. If the continuum junction excludes it, identify the responsible boundary condition and select common admissible data. Resume the sourced comparison when both independent metric and momentum data give converging physical evolution. Require the fixed geometric source to satisfy its own terminal compatibility condition before using a sourced amplitude.
- 🔴 [Later] With the vacuum and source checks passed, compare the cut and uncut measures and amplitudes on the same physical state. Then return to the clock-defined sphere at fixed generalized volume, including the constraint and state variations in the $r^4$ entropy response. The independent microscopic match of the area coefficient to the static gravitational coupling remains the project-level test.

🟢 [Done] Check the continuum seam compatibility of the proposed vacuum controls with `python3 -B experiments/einstein_master_seam_jets.py`. For the flat quadrupole, let $D=\partial_r^2-6/r^2$. With zero exterior data and $u=r^3(1-r^2)^3$ on the inside, both $u$ and $u'$ match across the seam, but $(Du)'(1)=-48$ on the inside. This is a mismatch in the second time derivative of the radial master trace when $u$ is the displacement and in the third time derivative when $u$ is the independent initial velocity. The angular ADM metric trace $K=u'+3u/r$ also has second time derivative $-48$ on the inside in the time-symmetric test. The $p=8$ datum postpones the first master trace mismatch to derivative order eight for the displacement and nine for the velocity. These are smooth compatibility tests. A piecewise smooth wave with finite regularity can still transmit across the seam.

🟠 [Next] Use an interior smooth packet with a positive support gap to the seam as the primary refinement control. Finite propagation gives an interval with vanishing continuum seam traces and embedding charges before the wave arrives. Compare the lifted master and ADM flows in that interval. Retain the polynomial profiles to measure sensitivity to finite seam regularity. The continuum trace mismatch and the finite-grid stage 6 and 50 rows require an explicit comparison before attributing the discrete rank losses.

🟢 [Done] Establish a local refinement control with a smooth quadrupole packet supported in $[1/4,3/4]$ and an independent initial velocity supported on the same interval. The flat master propagation speed is one, so the packet has zero seam data for $|t|<1/4$ at the unit seam. The curvature-source collar retains half-width $1/8$. In the source-free control, reconstruct the ADM metric from the displacement, velocity, and master acceleration. The strong linearized scalar constraint vanishes identically for all three exact reconstructions. Interpolate the two tensor amplitudes independently with clamped cubic splines in $s=r^2$ on the support and extend them by zero. From 512 to 1024 radial cells the scalar residual per exact metric norm drops from $0.3531$ to $0.08547$ for the displacement, from $0.3960$ to $0.09578$ for the velocity reconstruction, and from $8.007$ to $1.779$ for the acceleration reconstruction. This gives a spatial resolution benchmark for the time derivatives. The constrained ADM Hamiltonian flow and the momentum constraint remain to be checked with the production tensor and multiplier spaces. Run `python3 -B experiments/einstein_compact_master_control.py`.

🟢 [Done] Reconstruct the canonical momentum and its time derivative for the interior packet using the compact representative $a+2b=0$. Both strong momentum constraints and the master symplectic pairing hold symbolically. The radial kinetic density differs from $P^2/12$ by the derivative of $-rP^2/72$, which integrates to zero on the packet. This fixes $P=6\dot\Psi$ in the unit-speed master normalization. The seam fluxes vanish by support. From 512 to 1024 local cubic-spline cells the normalized radial constraint residual drops from $4.58\times10^{-6}$ to $5.58\times10^{-7}$ for $P$ and from $2.22\times10^{-4}$ to $2.47\times10^{-5}$ for $\dot P$. The angular residual decreases by the same factors. These calculations give the reference phase-space data for comparing the ADM Hamiltonian vector field in the production trial and multiplier spaces. Run `python3 -B experiments/einstein_compact_master_momentum.py`.

🟢 [Done] Add `--compact-master-control` to the full-lapse bulk-master audit. Project the four continuum reference fields into the production ADM tensor Gram chart and use the same coarse lapse pullback for the state and its derivative. In the production normalization the kinetic and spatial Hamiltonians carry reciprocal factors 16 and $1/16$, so the reference canonical momentum is $3\dot\Psi/8$. Subdivide only the compact reference integrals at the packet endpoints, the tensor knots, and intervals of length at most $1/32$. In both production tensor meshes the raw load vectors change by less than $9\times10^{-9}$ in relative norm from 24 to 48 Gauss nodes per integration interval. Resolve the primary multiplier image by least squares and compare its tangency defect and sampled master velocity with the independently projected time derivatives.

🟢 [Done] Compare three tensor cells with four nested tensor cells per face in the average frame, keeping the three-cell lapse and shift spaces fixed. Use 35 assembly digits and the homogeneous equations. The table reports Euclidean residuals in the production coordinates and relative flow errors against the projected master reference.

| Tensor cells per face | Initial primary residual | Reference primary tangency residual | ADM primary tangency residual after the multiplier solve | Relative phase velocity error | Relative sampled master velocity error |
|---|---:|---:|---:|---:|---:|
| 3 | 0.399442 | 1.21513 | 1.61248 | 22.0651 | 1.00166 |
| 4 | 0.0253738 | 0.469047 | 0.634717 | 10.7589 | 1.00345 |

The projected states have nonzero initial primary residuals, so their flow comparison is off the primary constraint surface. The measured master velocity error stays near one even as the primary residual decreases. These runs use a primary-only comparison with `--max-stage 0`. Reproduce with `--compact-master-control --rational-mesh --full-lapse --common-chart --homogeneous-audit --packet-observable bulk-master --radial-profiles --profile-weights 1 0 0 0 --audit-frame average --uniform-multiplier-cutoff 1e-8 --exact-products --digits 35 --quadrature-order 24 --max-stage 0 --save-homogeneous-history ARCHIVE`. Use `--cells 3` or `--cells 4 --nested-four --test-cells 3`.

🟢 [Done] Fit the projected compact reference in the null space of the primary matrix. Minimize the sampled master-field error first and then the Euclidean correction to each projected ADM vector among fits with the same error. Apply the construction independently to the metric, momentum, and both reference derivatives. The master-field sampling map tests the configuration. Record the correction to the canonical momentum separately.

| Tensor cells per face | Initial primary residual after fitting | Relative metric correction | Relative momentum correction | Primary tangency residual after multiplier solve | Relative sampled master velocity error |
|---|---:|---:|---:|---:|---:|
| 3 | $2.44\times10^{-15}$ | 1.364 | 0.07086 | 13.205 | 0.99882 |
| 4 | $2.50\times10^{-15}$ | 0.09624 | 0.01635 | 2.0533 | 1.00374 |

The sampled field and its reference time derivative are preserved to relative error below $2.7\times10^{-15}$ by the primary fit. The initial metric correction falls under refinement, while a nonzero tangency residual remains after solving for the multipliers. The velocity comparison uses the minimum-norm resolved multipliers. The unresolved multiplier directions can change the sampled velocity, so the relative velocity error is tied to that choice. The tangency residual measures the part that no primary multiplier can remove at the chosen rank cutoff.

🟢 [Done] Run the fitted compact state through eight preservation stages on both meshes. Stage 1 first rejects the specified states, with new-row norms $3.708$ and $0.3660$. Stage 6 adds residuals of $0.06645$ and $0.02859$. Another state can reproduce the same sampled master field through stage 8 on both meshes. Fitting stage 1 at fixed sampled field requires a relative state correction of $10.25$ and $1.542$, respectively, and reduces primary tangency below $2.3\times10^{-13}$. The correction uses the Euclidean norm in the production chart.

🟢 [Done] Replay the fitted four-cell state on the closed homogeneous history. The replay requires identical exported drift and Poisson matrices, and the two initial constraint and multiplier spans agree to $2.25\times10^{-15}$. The projected sample target remains reachable through stage 49 to $2.4\times10^{-12}$. Its relative error rises to $0.1163$ at stage 50 and $0.9996$ at stage 136. Use `--max-stage 8` for the compact control archive and run `einstein_terminal_sector_projection.py TERMINAL --compact-control CONTROL` for the longer replay.

🟢 [Done] Compare the projected sample target with direct continuum master samples at the same weighted radial nodes. The initial projected target has a relative error of $52.30$ and $28.61$ on the two meshes. Direct fitting to the analytic samples on the stage 1 tangent gives relative errors $0.03578$ and $0.01601$ and primary tangency below $1.6\times10^{-14}$. The same direct sample errors hold through stage 8. The closed four-cell history at 20 nodes gives a direct analytic displacement fitting error of $0.01603$ at stage 49, $0.01731$ at stage 50, and $0.9800$ at stage 136. This locates a loss of analytic packet reachability at the same stage as the first coarse master-rank loss. The direct fit controls only the sampled configuration. A separate continuum comparison of the momentum and full ADM time evolution remains open.

🟠 [Next] Use the direct analytic displacement samples and an independent canonical momentum target in a joint constrained fit. Compare its time derivative and phase-space pairing to the continuum reference on the stage 1 and later tangents. Track the effect of tensor refinement on the stage 50 loss using the same lapse and shift trial spaces.

### Companion lattice benchmarks from the research review

🟢 [Done] Add a Gaussian moving-interval control in a periodic free-fermion chain. Compare neighboring intervals of the same 12-site width in the clean ground state and in a Gibbs state at inverse temperature 8, with hopping set to one. Clean translations change the entropy by less than $1.5\times 10^{-14}$ for 66, 130 and 258 sites. Weakening one bond gives a nonzero derivative of the displacement response. At 258 sites the results are $-0.623934$ in the ground state and $-0.610702$ at inverse temperature 8, using a centered perturbation of $0.005$. The thermal result stabilizes between 130 and 258 sites at the reported precision. The ground-state result still varies with system size. Reproduce with `python3 -B experiments/free_fermion_moving_cut.py`.

🟢 [Done] Run a periodic massive free-boson vacuum control at mass one, retaining the spatial zero mode at frequency one. The interval width is 1, the displacement is $1/2$, and the perturbation is a smooth mass-squared profile supported in $|x|<3/4$. At fixed physical geometry vary $a=1/8,1/16,1/32,1/64$ and independently vary $L=4,8,12$. The clean translation residual is below $1.7\times10^{-12}$. At $a=1/64$, increasing $L$ from 8 to 12 changes the fixed-cut derivative from $-0.05615194$ to $-0.05610040$ and the moving-minus-fixed derivative from $0.02237160$ to $0.02236882$. At $L=12$ the latter increases from $0.01911310$ to $0.02236882$ across the four spacings. The final amplitude halving changes either derivative by less than $2.4\times10^{-7}$. The spacing dependence remains resolved at the finest spacing. Reproduce with `python3 -B experiments/free_boson_moving_cut.py`.

🟢 [Done] Cross the interval start offsets $-a/4$ and $a/4$ with source centers $0$ and $a/2$. Select sites in the half-open physical interval of width 1 and translate by $1/2$. In both $L=8$ and $L=12$ the four-placement response spread falls from $4.38\times10^{-3}$ at $a=1/16$ to $5.47\times10^{-4}$ at $a=1/128$, approximately halving at each refinement. At $L=12$, linear fits to the three finest points give intercepts $0.0227746$ to $0.0227837$. Quadratic fits to all four points give $0.0227584$ to $0.0227654$. Increasing $L$ from 8 to 12 changes each intercept by about $2.8\times10^{-6}$. These fit comparisons support a common continuum value of about $0.02277$ at the resolution of the extrapolation. Run `python3 -B experiments/free_boson_moving_cut.py --placements`.

🟢 [Done] Compare two preparations of the same coupled Gaussian ground state. Use a single position-clock oscillator of frequency $1.3$ with a smooth coupling of strength $0.6$, discretized as $0.6\sqrt a$ times the compact profile. Trace the oscillator in one preparation and condition on a sharp clock-position measurement in the other. The position covariance in the conditioned state is the Schur complement, and the field momentum covariance is unchanged. At $L=8$, the conditioned-minus-traced moving response is $-0.00144355,-0.00145006,-0.00145350,-0.00145527$ at $a=1/16,1/32,1/64,1/128$. At $a=1/64$, increasing $L$ to 12 changes the gap by $4.0\times10^{-7}$. The uncoupled control gives identical responses. Each regional two-copy trace from the Gaussian overlap determinant agrees with the covariance-spectrum trace within $10^{-9}$, and the spectrum-derived $n=1$ derivative reproduces the direct moving entropy response within $1.1\times10^{-9}$. This is a Gaussian conditional-state diagnostic with an oscillator as the clock pointer. Run `python3 -B experiments/free_boson_clock_conditioning.py`.

🟢 [Done] Condition on a Gaussian clock-position measurement with independent readout variance $v$. Replace the Schur denominator $X_{cc}$ by $X_{cc}+v$. Test $v=0,10^{-4},10^{-2},0.1,1,10$ at couplings $0.3,0.6$ for two bump profiles with center and radius $(0,0.75)$ and $(0.25,0.5)$. Keep the clock coupling profile fixed in physical coordinates while crossing the endpoint offsets $\pm a/4$ with independent mass-source offsets $0,a/2$. Use width 1, displacement $1/2$, and four spacings from $1/16$ to $1/128$ in $L=8$, with an $L=12$ comparison at $a=1/64$. The $v=10^{-4}$ gap agrees with the sharp limit within $3.75\times10^{-7}$ across the tested cases. Increasing variance reduces the gap magnitude in each finite-grid control. All four placement and two fit choices give nonzero sharp-gap intercepts. The approximate values for centered coupling are $-3.474\times10^{-4}$ and $-1.457\times10^{-3}$, and for shifted-narrow coupling they are $-1.425\times10^{-4}$ and $-5.856\times10^{-4}$, in order of coupling strength. For the centered strength $0.6$ case the extrapolated gap is about $-1.1612\times10^{-3}$ at $v=0.1$ and $-5.498\times10^{-5}$ at $v=10$. These spatial continuum estimates use linear fits to the three finest points and quadratic fits to all four. Run `python3 -B experiments/free_boson_clock_conditioning.py --resolution`.

🟢 [Done] Couple the matter chain to a propagating massive Gaussian clock field with speed $0.8$ and mass $1.3$. Use the local stiffness mixing $0.6f(x_i)$ with the centered smooth bump $f$ of support $|x|<0.75$. The free clock dispersion is $\omega_c^2=1.3^2+4(0.8)^2\sin^2(ka/2)/a^2$. Measure the clock position smeared with an $L^2$-normalized smooth bump of support $|x|<0.25$ with additive readout variance $0.1$. For the covariance $X$ of the joint vacuum and the normalized clock weights $w$, the conditional field position covariance is $X_{ff}-X_{fc}ww^TX_{cf}/(w^TX_{cc}w+0.1)$. The field momentum covariance is the same in both preparations. These are equal-time conditional Gaussian states.

🟢 [Done] Hold the readout support width $0.5$, noise variance $0.1$, interval width $1$, and displacement $0.5$ fixed. Use four spacings from $1/16$ to $1/128$ at both $L=8$ and $L=12$ and cross endpoint offsets $\pm a/4$ with mass-source offsets $0,a/2$. The four-placement spread in the conditioned-minus-traced derivative falls from $5.67\times10^{-6}$ to $6.30\times10^{-7}$ at $L=12$. The two boxes differ by at most $7.62\times10^{-8}$ at matched spacing and placement. Halving the source step changes the gap by less than $3.9\times10^{-10}$ at $a=1/64$, $L=8$. The uncoupled control has zero gap.

| Periodic length | Linear extrapolation over three fine spacings | Quadratic extrapolation over four spacings |
|---|---:|---:|
| 8 | $[-3.0232,-3.0225]\times10^{-4}$ | about $-3.0264\times10^{-4}$ |
| 12 | $[-3.0224,-3.0218]\times10^{-4}$ | about $-3.0257\times10^{-4}$ |

The finite-resolution readout leaves a nonzero spatial continuum response gap of about $-3.02\times10^{-4}$ in this model. At $L=12$ and $a=1/128$ the reference placement gives traced and conditioned derivatives $0.02357094$ and $0.02326905$. Run `python3 -B experiments/free_boson_clock_field.py`.

🟢 [Done] Probe a common clock reading at two locations in the propagating Gaussian clock model. At the same coordinate time, condition the two smeared clock-position outcomes on the specified common value zero. The conditional covariance is independent of the common value in this Gaussian model. Treat the readouts as simultaneous measurements of commuting clock positions, with independent additive noise variance $0.1$ per channel. The position covariance update is $X_{ff}-C M^{-1}C^T$, with $C=X_{fc}W^T$ and $M=WX_{cc}W^T+0.1 I$ for the matrix $W$ of normalized smearing profiles. Keep the clock covariance off-diagonal terms. On the coarse reference lattice, the two noisy outcomes have correlation $0.172$ and sequential conditioning gives the same covariance as the simultaneous update to $5.2\times10^{-16}$ in maximum entry error. The field momentum covariance is unchanged. This probes equal clock readings at finitely many places on a prescribed time slice.

🟢 [Done] Fix the physical support width and location of each readout while refining from $a=1/16$ to $1/128$ in both $L=8$ and $L=12$. The first channel is centered at zero with width $0.5$. The second is centered at $+0.5$ or $-0.5$ with width $0.5$, or at $+0.5$ with width $0.75$. Keep the matter interval width $1$, displacement $0.5$, and four independent endpoint and mass-source placements from the single-channel control. The table gives the range over placements and linear or quadratic fits at $L=12$. Both fits give negative gaps at each box size.

| Clock measurement | Spatial continuum response minus traced response | Spatial continuum response minus single-readout response |
|---|---:|---:|
| Single at zero | $[-3.026,-3.021]\times 10^{-4}$ | 0 |
| Pair with second at $+0.5$, width $0.5$ | $[-3.728,-3.723]\times10^{-4}$ | $[-7.018,-7.014]\times10^{-5}$ |
| Pair with second at $-0.5$, width $0.5$ | $[-3.739,-3.734]\times10^{-4}$ | $[-7.125,-7.123]\times10^{-5}$ |
| Pair with second at $+0.5$, width $0.75$ | $[-3.922,-3.917]\times10^{-4}$ | $[-8.963,-8.953]\times10^{-5}$ |

For the pair at $+0.5$ with equal support widths, the reference placement at $L=12$, $a=1/128$ gives traced, single, and paired responses of $0.02357094$, $0.02326905$, and $0.02319919$. The pair's placement spread drops from $9.50\times10^{-6}$ to $1.21\times10^{-6}$ over the refinement. Across the tested readouts, the matched finite-box difference in the gaps is below $9.86\times10^{-8}$. Halving the perturbation at $a=1/64$ changes the gaps by less than $5.2\times10^{-10}$. The uncoupled control gives zero gap. Reproduce with `python3 -B experiments/free_boson_clock_field.py --multiple-readouts`.

🟢 [Done] Increase the number of local clock readouts from 1 to 2, 3, 5, 9 and 17 on the same footprint. The centers are uniformly spaced from $0$ to $0.5$, with a single channel at zero as the control. Each channel uses the same $L^2$-normalized position smearing of support width $0.5$ and independent readout noise of variance $0.1$. The outcomes at coordinate time zero represent an offset of $-0.12$ in scalar field units. With clock reading $t+T(t,x)$ in the unit-rate background, solve $t_*(x)+\langle T(t_*(x),x)\rangle_y=0$ using the evolved posterior mean. Define the two matter regions on this slice by the same rod coordinates $[0,1)$ and $[0.5,1.5)$. Their widths and displacement are in the background spatial coordinate. The construction uses the conditional mean to choose a deterministic surface.

🟢 [Done] Transport the canonical field algebra to $t_s(x)=s t_*(x)$ for $0\leq s\leq1$. For a scalar of propagation speed $c$, the kinetic part of the deformation Hamiltonian is
$$
\frac12\int dx\, t_*\frac{(p-c^2s t_*'\partial_x q)^2}{1-c^2s^2(t_*')^2}.
$$
Include the weighted spatial gradient, masses, and local matter-clock coupling. Use sparse symplectic midpoint steps and the full position-momentum covariance for the regional entropy. Include the Gaussian measurement disturbance $W^TW/(4v)$ in the clock momentum block at preparation. Applying only the position Schur complement violated the uncertainty bound after propagation in a dense-readout control. The corrected evolution passes that bound. Compare the conditioned state on the inferred slice with both the unmeasured clock trace and the state prepared by measuring and discarding outcomes, evaluated on that same slice.

🟢 [Done] Refine the spatial grid from $a=1/16$ to $1/128$ in a periodic box of length 8. Linear fits to the three finest points and quadratic fits to all four give the following conditioned-minus-unmeasured-trace derivatives. Values are shown in units of $10^{-4}$.

| Readout count | Coordinate-time gap | Matched conditional-mean slice gap |
|---|---:|---:|
| 1 | $-3.02$ to $-3.03$ | $-3.06$ to $-3.07$ |
| 2 | $-3.72$ to $-3.73$ | $-3.77$ to $-3.78$ |
| 3 | $-4.25$ | $-4.33$ |
| 5 | $-4.59$ to $-4.60$ | $-4.69$ |
| 9 | $-4.87$ | $-4.99$ to $-5.00$ |
| 17 | $-5.09$ | $-5.24$ |

For 17 readouts the conditioned-minus-discarded gap is about $-5.22\times10^{-4}$. On the finest lattice the maximum time displacement and tilt are $0.119$ and $0.243$. Increasing the number of midpoint steps from 4 to 16 at the finest spacing changes the matched gap by less than $1.5\times10^{-8}$ for 1, 5 and 17 channels. The two individual slice responses can shift together by up to $7.1\times10^{-6}$ in this time integration check. At $a=1/64$, increasing $L$ from 8 to 12 changes the matched gap by less than $9.5\times10^{-8}$ in the same channels. Halving the perturbation at $a=1/32$ changes the matched gap by less than $10^{-9}$ for 5 and 17 channels. The zero-reading control returns the coordinate-time entropy response and the zero-coupling control has zero gap on a matched slice. A flat time displacement reproduces the oscillator evolution to $2.6\times10^{-14}$ on the coarse verification grid. Run `python3 -B experiments/free_boson_clock_slice.py`.

🟢 [Done] Compare readout density at a fixed information budget. Use 1, 5, or 17 primary readings with width $0.5$ across the same footprint, and one auxiliary width-$0.5$ readout centered at $0.25$. Set the auxiliary noise variance to $0.1$ and adjust a shared primary noise variance. For the vacuum covariance $K$ of the smeared clock positions and noise covariance $R$, hold the total information in the Gaussian record, $I=\tfrac12\log\det(I_d+R^{-1/2}KR^{-1/2})$, at one nat at zero perturbation for every spacing and density. The budget includes the auxiliary readout. Hold the calibrated instrument fixed when taking the mass-perturbation derivative.

🟢 [Done] Resolve a component of the residual clock fluctuation with the auxiliary Gaussian measurement. Keep the primary record fixed. Integrate over the auxiliary record in a common window of three conditional standard deviations on either side of its predictive mean. It has acceptance probability $0.9973$ for each configuration. At each accepted outcome evolve the posterior mean and solve $20t_*+\langle T(t_*,x)\rangle_y=3.6$. The fixed clock rate and future target select the near-future spacelike branch. Transport the matter algebra to each slice and include clock momentum backaction from both instruments. Average the two interval entropies conditional on the retained record and average the unmeasured trace control on the same surfaces. The mean-slice control uses the same joint instrument and fixes the auxiliary outcome at its predictive mean. This is a resolved fluctuation benchmark for one additional smeared clock mode. The average is over conditional entropies with a classical readout record.

🟢 [Done] At $L=8$, refine from $a=1/16$ to $1/128$. At the finest spacing the calibrated primary noise variances are $0.07103$, $0.38516$, and $1.20993$ for 1, 5, and 17 primary channels. The information drift when perturbing the state at fixed instrument is below $4.7\times10^{-6}$ nat. At $x=0.25$ the time standard deviations induced by the retained auxiliary record are $0.01626$, $0.01067$, and $0.00975$. The continuum intercepts below use linear fits to the three finest spacings. Quadratic fits to all four spacings likewise give negative gaps. The trace baseline uses the same surface in each record.

| Primary readout count | Fixed coordinate gap | Mean-slice gap | Outcome-averaged gap |
|---|---:|---:|---:|
| 1 | $-4.186\times10^{-4}$ | $-4.526\times10^{-4}$ | $-4.526\times10^{-4}$ |
| 5 | $-3.637\times10^{-4}$ | $-3.942\times10^{-4}$ | $-3.943\times10^{-4}$ |
| 17 | $-3.592\times10^{-4}$ | $-3.900\times10^{-4}$ | $-3.900\times10^{-4}$ |

The difference between the outcome average and the mean-slice gap is $-2.44$ to $-3.97$ in units of $10^{-8}$ across the extrapolations. At $a=1/64$, increasing the outcome quadrature from 7 to 11 points and the slice integrator from 4 to 8 steps changes the averaged gap by less than $9\times10^{-11}$ and $3.8\times10^{-9}$, respectively. Increasing the box from 8 to 12 changes the averaged gap by less than $8.5\times10^{-8}$. The finite-box shift in the fluctuation correction itself is below $1.6\times10^{-10}$. Halving the mass perturbation at $a=1/32$ changes the averaged gap by less than $4.8\times10^{-10}$. The uncoupled control has zero gap. The nonzero matched gap persists at each density, and its magnitude falls as the primary readouts are spread more densely at the same information budget. Run `python3 -B experiments/free_boson_clock_fluctuations.py`.

🟢 [Done] Extend the auxiliary clock readout to one, two, or three orthonormal spatial profiles. Use the bump of width $0.5$ centered at $0.25$ times polynomials of degrees zero, one, and two, orthonormalized in the lattice $L^2$ pairing. Keep five primary readouts, noise variance $0.1$ in each auxiliary instrument, and a one-nat total information budget at zero perturbation. At $a=1/128$ the auxiliary channels on their own use $0.48668$, $0.72672$, and $0.89822$ nat, respectively. The jointly calibrated primary variance rises from $0.38516$ to $0.72854$ and $2.01231$. These contributions use the full signal covariance. Orthogonal profile functions can have correlated clock outcomes.

🟢 [Done] Use Cholesky coordinates for the auxiliary outcomes conditional on a fixed primary record. Average over the product of three-standard-deviation windows in the standardized coordinates. Use a symmetric positive integration rule that matches the moments of total degree up to five, and compare it with the tensor product rule at $a=1/64$. Both averages evaluate the conditioned and unmeasured states on the same sampled slice with Gaussian momentum backaction in the conditioned preparation.

🟢 [Done] Estimate residual clock uncertainty after all readouts with width-$0.5$ witness probes centered at $0.25$, $0.75$, and $1.25$. Evaluate the exact evolved conditional clock covariance at the mean-slice time of each probe center, and divide the smeared scalar standard deviation by the corresponding mean clock rate to obtain a linearized timing standard deviation. Include propagated measurement backaction. At $a=1/128$ these residual values are $(0.03463,0.03088,0.03306)$ for one mode and $(0.03255,0.03167,0.03312)$ for three. These are finite-width estimates of fluctuations that remain in the clock after conditioning. Their effect on entropy through a fluctuating region is distinct from the outcome average over resolved modes.

🟢 [Done] Refine from $a=1/16$ to $1/128$ at $L=8$. Linear fits to the three finest spacings give the table below. A quadratic fit to all four spacings gives the same sign at every mode count. For three modes the outcome-averaged gap changes from $-3.1835\times10^{-4}$ in the linear fit to $-3.1813\times10^{-4}$ in the quadratic fit.

| Auxiliary modes | Fixed-coordinate gap | Outcome-averaged matched-slice gap | Resolved slice time SD at $x=0.25$ on the finest grid |
|---|---:|---:|---:|
| 1 | $-3.637\times10^{-4}$ | $-3.943\times10^{-4}$ | $0.01068$ |
| 2 | $-3.236\times10^{-4}$ | $-3.508\times10^{-4}$ | $0.01407$ |
| 3 | $-2.941\times10^{-4}$ | $-3.183\times10^{-4}$ | $0.02087$ |

At one nat the gap decreases in magnitude as the auxiliary profile set grows. The larger resolved timing variation accompanies a shift of the information budget from the primary positions to the auxiliary modes. The residual clock SD at the measurement center still exceeds the resolved time SD there. At $a=1/64$ the tensor quadrature, time-step doubling, and enlargement from $L=8$ to $L=12$ change the outcome-averaged gap by at most $8.4\times10^{-10}$, $4.8\times10^{-9}$, and $6.2\times10^{-8}$, respectively. The zero-coupling control has zero gap. Run `python3 -B experiments/free_boson_clock_modes.py`.

🟢 [Done] Estimate the spatial covariance of the remaining clock timing noise. At the predictive-mean auxiliary record, evaluate the smeared clock field at the mean-slice time of each anchor. Use symmetrized posterior cross covariances, including the propagated clock momentum disturbance. Divide the covariance by the two local mean clock rates after converting the normalized profiles to spatial averages. Hold the three auxiliary modes and five primary readouts at one nat total information.

🟢 [Done] Evaluate a semiclassical geometry sensitivity to this covariance. Use three or five uniformly spaced anchors in $[0.25,1.25]$ with width-$0.5$ witness smearings. Extend the timing displacements using compact interpolation profiles of width $0.9$ fitted at the anchors. For $m$ anchors and covariance eigenpairs $(\lambda_j,e_j)$, transport the canonical interval algebra to the surfaces displaced by the interpolants of $\pm\sqrt{m\lambda_j}\,e_j$. The equally weighted node displacements reproduce the anchor covariance. Compute the average of the entropy gaps for the conditioned and unmeasured states on matched surfaces, with the matter covariance fixed at each perturbation and mean record. This is a classical geometry perturbation driven by a symmetrized clock covariance. A quantum region prescription would also need the correlations between the unresolved clock and matter fluctuations.

🟢 [Done] Hold the information budget at one nat and refine the lattice from $a=1/16$ to $1/128$ at $L=8$. The linear continuum fit of the mean-slice gap is $-3.18354\times10^{-4}$. The three- and five-anchor corrections are $-1.925\times10^{-7}$ and $+1.648\times10^{-7}$, giving adjusted gaps $-3.18547\times10^{-4}$ and $-3.18190\times10^{-4}$. The quadratic fit gives corrections $-1.866\times10^{-7}$ and $+1.664\times10^{-7}$. The adjusted gap stays negative in both fits. At $a=1/64$, halving the surface displacement before dividing by its squared scale changes either correction by less than $6.4\times10^{-9}$. Doubling the time integration changes either correction by less than $4.4\times10^{-8}$. Widening the periodic box from $8$ to $12$ changes either correction by less than $7.8\times10^{-10}$. The decoupled matter and clock give zero gap and zero correction. Run `python3 -B experiments/free_boson_clock_residual.py`.

🟢 [Done] Test the compact geometry interpolation width at $a=1/64$. Increasing the width from $0.9$ to $1.1$ leaves the timing covariance at the anchors fixed. The five-anchor response correction changes from $+1.957\times10^{-7}$ to $-2.395\times10^{-7}$. The three-anchor estimates stay negative. The sign and value of the residual correction depend on how the noisy times at finitely many anchors are extended into a surface. The much larger matched gap remains negative across these controls.

🟢 [Done] Use a Gaussian clock instrument to retain clock-matter correlations rather than prescribing independent residual timing displacements. The clock observables are the commuting smeared positions $Wq_c$ at preparation. A record $y$ is implemented by the positive Kraus operator proportional to $\exp[-(y-Wq_c)^TR^{-1}(y-Wq_c)/4]$. Use five primary channels and one or three auxiliary modes under the same one-nat calibration. For each retained record define the region algebra by transport to the associated conditional-mean slice. Compare the full record with a counterfactual preparation that performs the same measurements and retains only the primary record. Evaluate both on the same slice for each outcome. The matched unmeasured clock trace provides a third comparison.

The two measured preparations have the same propagated momentum backaction. Let $C$ be the covariance of the transported matter variables with the noisy clock record and $M$ the covariance of that record, with blocks indexed by the primary record $p$ and auxiliary record $z$. After retaining the primary record alone, the auxiliary cross covariance is $D=C_z-C_pM_{pp}^{-1}M_{pz}$ and the auxiliary covariance is $V_z=M_{zz}-M_{zp}M_{pp}^{-1}M_{pz}$. Retaining the auxiliary record reduces the matter covariance by $D V_z^{-1}D^T$. The code verifies this identity for each transported covariance. It also verifies that discarding the auxiliary record increases the entropy of each interval on each matched surface. The difference can have either sign for the derivative of the displacement response.

On the reference slice set by the primary record and the predictive-mean auxiliary outcome, the region algebra is fixed within the auxiliary ensemble. The interval entropy increase from discarding the auxiliary result there is the conditional classical-quantum mutual information with that result. The outcome-dependent comparison uses the same externally specified surface for both preparations at each record and does not require defining the entropy of an operator-valued surface.

🟢 [Done] Refine the record-retention comparison from $a=1/16$ to $1/128$ at $L=8$. The table gives linear intercepts over the three finest spacings. Each quantity is an entropy difference between the shifted and original interval, differentiated with respect to the local matter mass-squared source, then compared between preparations.

| Auxiliary modes | Full record minus clock trace | Primary record minus clock trace | Full record minus primary record |
|---|---:|---:|---:|
| 1 | $-3.943\times10^{-4}$ | $-3.425\times10^{-4}$ | $-5.175\times10^{-5}$ |
| 3 | $-3.183\times10^{-4}$ | $-1.273\times10^{-4}$ | $-1.910\times10^{-4}$ |

A quadratic fit over all four spacings gives full-minus-primary intercepts $-5.184\times10^{-5}$ and $-1.939\times10^{-4}$. Using the predictive-mean slice instead of averaging the outcome-dependent slices changes the linear full-minus-primary intercepts by about $1.35\times10^{-9}$ and $2.18\times10^{-8}$, respectively. The additional information in the auxiliary record therefore leaves a resolved contribution to the response on both prescriptions. At $a=1/64$, changing the box from 8 to 12 and doubling the time steps change the full-minus-primary gap by at most $2.63\times10^{-8}$ and $2.57\times10^{-9}$, respectively. Halving the source amplitude at $a=1/32$ changes this contrast by less than $2.0\times10^{-10}$. The uncoupled control gives zero gap. Run `python3 -B experiments/free_boson_clock_modes.py --record-control`.

🟢 [Done] Specify a record-erasure protocol for an unlabelled region. Keep the primary clock record fixed. For each auxiliary outcome $y$, transport to its conditional-mean slice, restrict to the original or translated interval, and identify its canonical position and momentum algebra by the same rod-site labels. Erase the auxiliary record after this identification. The resulting matter state is the mixture $\sum_y p_y\rho_{A,y}$ on the common algebra. Use the existing one-nat calibration and the positive outcome rule, including both measurement backaction and the outcome-dependent matter means. Apply the same distribution of slice maps to the unmeasured clock trace for the matched control. The choice of reference-algebra identification is part of this operational protocol. Set the background clock rate to 48 and its target to 8.64, keeping the reference time at 0.18. The lower rate of 20 fails the branch check for some higher-order quadrature outcomes. At zero perturbation on the first and last spatial grids, spectral bounds over the vertices of the retained outcome window certify a positive crossing time and a spatial slope below 0.89 throughout the window.

🟢 [Done] Evaluate the second Rényi entropy by summing Gaussian Hilbert-Schmidt overlaps. For Gaussian components with covariances $V_i$ and means $d_i$ the overlap is
$$
\frac{\exp[-(d_i-d_j)^T(V_i+V_j)^{-1}(d_i-d_j)/2]}{\sqrt{\det(V_i+V_j)}}.
$$
The pair sum gives the mixture purity at each regulated quadrature. Compare it with the probability-weighted entropy when the outcome remains recorded. Bound the von Neumann entropy of each mixture below by concavity and its second Rényi entropy and above by the Gaussian state with identical total covariance. Propagate the bounds through both finite differences, using the lower and upper endpoints with their correct signs. The derivative of the Gaussian upper entropy alone is a proxy.

🟢 [Done] Refine the spatial lattice from $a=1/16$ to $1/128$ at $L=8$, with one or three auxiliary modes and five primary readouts. In the linear extrapolation over the three finest spacings the retained-record and erased-record second Rényi response gaps are as follows. Gaps compare the measured state with the unmeasured clock trace under the same algebra identification.

| Auxiliary modes | Retained-record mean of $S_2$ | Erased-record mixture $S_2$ |
|---|---:|---:|
| 1 | $-3.2411\times10^{-4}$ | $-2.8165\times10^{-4}$ |
| 3 | $-2.6282\times10^{-4}$ | $-1.0713\times10^{-4}$ |

A quadratic fit over all four spacings gives erased-record gaps of $-2.8177\times10^{-4}$ and $-1.0461\times10^{-4}$. The finite-grid von Neumann response bounds at $a=1/128$ are approximately $[-0.0866,0.0859]$ for one mode and $[-1.116,1.116]$ for three modes. They leave the sign unresolved, despite the negative Gaussian proxy extrapolations. The higher-order product rule changes the second Rényi response by less than $3.1\times10^{-10}$ at $a=1/16$. At $a=1/64$, enlarging the box from 8 to 12 changes that response by at most $1.28\times10^{-7}$ and the tensor outcome rule changes it by less than $4.0\times10^{-10}$. The uncoupled control has zero second Rényi gap. On a separate nonflat-slice test at $a=1/64$, the canonical commutators agree to $1.5\times10^{-13}$. Run `python3 -B experiments/free_boson_clock_ensemble.py`.

🟢 [Done] Compare the rod-label identification to a normalized proper-arclength identification of the same interval endpoints. For each sampled graph $t_*(x)$, integrate $\sqrt{1-(t_*')^2}\,dx$ in the unit-speed matter metric and map common labels to equal fractions of the outcome-specific proper length. On the spatial lattice use the slopes of the piecewise linear time graph and map cell centers. Approximate the scalar pullback by centered advection along the interpolating coordinate map. Use the inverse transpose of the position map for the conjugate momentum. This makes the finite-grid comparison canonical and gives the identity for flat slices. On a separate sinusoidal slice and field test, the relative position pullback error drops from $3.29\times10^{-5}$ to $4.63\times10^{-7}$ from 16 to 128 cells. Apply each identification to both measured and matched trace ensembles before erasing the record. The pure-state and mixed-state component entropies, and hence the retained-record mean, are invariant under the outcome-local canonical transformations.

🟢 [Done] Tighten the von Neumann entropy bracket using homodyne measurements on the interval. For each tested quadrature, integrate the physical outcome distribution into 128 bins with equal probability under the moment-matched Gaussian reference. If $Y$ labels the mixture component and $B$ the bin, the mixture entropy is bounded below by the mean component entropy plus $I(Y:B)$. The entropy deficit from the moment-matched Gaussian equals the quantum relative entropy to that Gaussian. Data processing bounds this deficit below by the measured relative entropy of the bin distributions, which tightens the Gaussian upper bound. Also impose the Shannon bound from the component probabilities and the second Rényi lower bound. Apply the bounds with signed interval, preparation and perturbation differences.

🟢 [Done] Compare the two identifications under the same one-nat instrument, retained outcome window and four lattice spacings from $1/16$ to $1/128$. The table gives linear continuum intercepts for the erased-record second Rényi response relative to the matched trace. The von Neumann brackets are for the centered difference at $a=1/128$. They do not include a continuum extrapolation of the entropy bounds.

| Auxiliary modes | Rod-label Rényi-2 gap | Proper-arclength Rényi-2 gap | Tightened rod-label von Neumann bracket | Tightened proper-arclength von Neumann bracket |
|---|---:|---:|---:|---:|
| 1 | $-2.816478\times10^{-4}$ | $-2.816470\times10^{-4}$ | $[-0.04632,0.04563]$ | $[-0.04703,0.04634]$ |
| 3 | $-1.071339\times10^{-4}$ | $-1.071324\times10^{-4}$ | $[-0.9760,0.9757]$ | $[-1.0371,1.0368]$ |

The two identifications differ by at most $1.6\times10^{-9}$ in either linear or quadratic extrapolation. The three-mode quadratic intercepts are about $-1.0461\times10^{-4}$ for both maps. At the finest spacing, bin information reduces the bracket widths by about 46 percent for one mode and 12 to 13 percent for three modes. Every bracket still contains zero. Increasing the number of bins from 128 to 256 at $a=1/16$ narrows the bounds further and leaves both signs admissible. On the rank-two mixture of two displaced pure Gaussians, the tightened bracket contains the known binary-spectrum entropy. At $a=1/64$, doubling the number of canonical remap steps changes the second Rényi response by less than $3.1\times10^{-13}$. Increasing the box size from 8 to 12 changes it by less than $1.28\times10^{-7}$ under both identifications. At $a=1/64$, doubling the slice steps and using the product outcome rule change the response by less than $4.4\times10^{-10}$ and $6.8\times10^{-10}$, respectively. Run `python3 -B experiments/free_boson_clock_ensemble.py --compare-identifications`.

🟢 [Done] Test a joint measurement of two commuting quadratures on each interval mixture. Use pairs of local or signal-adapted field positions and a signal-adapted pair that may mix positions and momenta. Impose a zero symplectic bracket on the latter pair. Whiten each pair with the Gaussian reference covariance before binning. A variational decoder bounds the accessible information from below, and a variational relative-entropy score bounds the entropy deficit of the mixture. Subtract a bound on the one-dimensional quadrature error given by its discrepancy times the variation of the conditional Gaussian CDF score. The independent Gaussian rectangle test factorizes exactly, and the correlated quadrant test agrees with the analytic quadrant probability to $2.7\times10^{-9}$ at 32 nodes. In the tested comparisons, the conservative joint-readout bounds give no resolved improvement over the best single quadrature.

🟢 [Done] Preserve quantum information after reducing to an effective single canonical mode. Choose its position along the largest whitened displacement signal and the minimum-reference-variance conjugate momentum. Squeeze the pair to equal reference variances. Build the Gaussian component density matrices in the span of a nine-point coherent-state grid by analytic continuation of the Gaussian Husimi function. Orthogonalize the grid with its Gram matrix. Retain the projected matrix and record the probability outside the span in a separate classical flag. This gives a trace-preserving quantum channel. Its output Holevo information tightens the full mixture entropy lower bound, and its output relative entropy to the filtered moment-matched Gaussian tightens the upper bound. On the analytic mixture of two displaced vacua, the bracket contains the exact von Neumann entropy and has width below $10^{-6}$.

🟢 [Done] At $a=1/64$, the proper-arclength response bracket narrows from $[-0.04806,0.04737]$ to $[-0.03464,0.03395]$ for one auxiliary clock mode and from $[-1.0197,1.0194]$ to $[-0.9738,0.9735]$ for three. The bounds remain finite-grid centered-difference brackets. The second Rényi calculation uses the original full mixture and is independent of the finite mode filter.

🟢 [Done] On the finest grid $a=1/128$, for proper-arclength identification the bracket improves from $[-0.04703,0.04634]$ to $[-0.03427,0.03358]$ for one auxiliary mode and from $[-1.0371,1.0368]$ to $[-0.9940,0.9937]$ for three. The additional width reductions are about 27 and 4 percent. Both signs are still admissible. A separate coarse-grid check increasing the coherent grid from nine to thirteen points changes bracket endpoints by less than $5.6\times10^{-6}$. The chosen finite one-mode filter measurably tightens the bounds, but the sign of the full von Neumann response remains unresolved. Run `python3 -B experiments/free_boson_clock_ensemble.py --joint-bounds`.

🟢 [Done] Extend the quantum filter to several canonical matter modes. Rank directions using the outcome variation of both the displacement and the covariance in reference-whitened coordinates. Choose a conjugate momentum of minimum reference variance in the remaining canonical subspace, and remove each pair's symplectic span before selecting the next. Build the density matrices on a total-occupation Fock subspace from the Gaussian analytic kernel using a normalized coefficient recurrence. Preserve the probability outside the subspace as a classical flag. This channel yields a lower bound on the mixture's Holevo information and a lower bound on its relative entropy to the moment-matched Gaussian. The first raises the entropy lower bound and the second lowers the entropy upper bound. The product coherent state and the two-mode squeezed vacuum reproduce their analytic projected density matrices within $10^{-13}$. A binary mixture of displaced two-mode vacua is bracketed within $5\times10^{-9}$ at occupation cutoff ten. See also the Gaussian Fock recurrence in [Yao, Miatto and Quesada](https://arxiv.org/abs/2209.06069).

🟢 [Done] At $a=1/32$ with the proper-arclength identification, increasing the retained matter modes from one to three at total occupation cutoff eight reduces the response bracket from $[-0.03283,0.03214]$ to $[-0.01807,0.01739]$ with one auxiliary clock mode, and from $[-0.86829,0.86779]$ to $[-0.58886,0.58850]$ with three auxiliary clock modes. Increasing the three-mode occupation cutoff from eight to ten changes either endpoint by less than $7.5\times10^{-6}$ across both identifications. Adding a fourth matter mode at fixed cutoff six reduces the widths by a further 17 and 24 percent, respectively, relative to three matter modes at cutoff six. The observed occupation convergence applies to a fixed set of modes. The bounds still change with the number of modes. Run `python3 -B experiments/free_boson_clock_ensemble.py --multimode-bounds`.

🟢 [Done] On the finest grid $a=1/128$, the four-matter-mode filter at total occupation cutoff six gives the proper-arclength brackets $[-0.01516,0.01448]$ and $[-0.47819,0.47794]$ with one and three auxiliary clock modes. Relative to the previous coherent-state one-mode bounds, their widths decrease by 56 and 52 percent. At fixed occupation cutoff six, adding the fourth matter mode reduces widths by 19 and 27 percent relative to three matter modes. At fixed three matter modes, raising the occupation cutoff from six to eight changes either endpoint by less than $7.52\times10^{-4}$ under both identifications. Both four-mode brackets contain zero. The second Rényi response still agrees with the original full-mixture calculation under both identifications. The von Neumann brackets are for the finite-grid centered difference in the same discretized outcome ensemble. Their widths at the tested mode counts do not establish a continuum sign.

🟢 [Done] Evaluate the signed von Neumann centered difference with the same canonical matter modes, displacement origin, and Fock basis at both amplitudes on each interval. Use the pooled moment covariance to put the retained modes in thermal coordinates before applying a total-occupation cutoff. For projected states $\rho_\pm$ and their midpoint $M$, the entropy difference is $-\operatorname{Tr}[(\rho_+-\rho_-)\log M]+D(\rho_-\Vert M)-D(\rho_+\Vert M)$. The first term is the direct entropy response on the secant tangent. Compute the relative-entropy correction separately. On the exact midpoint support, the diagonal weight of any eigenvector with midpoint eigenvalue $\lambda$ has magnitude at most $2\lambda$. Replacing any eigenvalue below $\eta$ by $\eta$ therefore changes the direct term by at most $2\eta/e$ per affected eigenvalue. The correction and the direct term reproduce the exact projected entropy difference in the tested matrices.

🟢 [Done] Bound the occupation and omitted-mode corrections. For retained-mode state $\rho_A$, let $p$ be the probability and $E$ the total occupation outside the Fock cutoff. The entropy of $\rho_A$ minus the flagged projection entropy belongs to $[-h_2(p),\,p\,m\,g(E/(mp))]$, where $m$ is the number of retained modes and $g$ is the one-mode thermal entropy. The lower bound follows from entropy increase under the binary pinching and the upper bound follows from the maximum entropy at given oscillator occupation. Thermal and coherent reference states verify the bounds. For the full state $\rho_{AB}$, the entropy conditional on $A$ equals the conditional entropy of its moment-matched Gaussian minus a nonnegative loss $L=D(\rho_{AB}\Vert G_{AB})-D(\rho_A\Vert G_A)$. Conditional entropy concavity bounds $L$ by the Gaussian conditional entropy minus the mean Gaussian-component conditional entropy. The conditional bound is verified on a thermal retained mode and a binary coherent mixture of the omitted mode.

🟢 [Done] Test a direct continuity bound on the signed omitted-mode loss. Write $L=U-I(Y:B\mid A)$, with $U$ the conditional Gaussian upper bound and $Y$ the sampled outcome register. Bound the change in each of $S(Y\mid A)$ and $S(Y\mid AB)$ by a conditional entropy continuity estimate for a classical register. Use overlaps of explicit Gaussian purifications to bound the trace distances between the paired source endpoints. This uses the number of outcomes in place of the dimension of the oscillator Hilbert space. At $a=1/32$ and $1/64$, the tested steps give no improvement over the pointwise loss bounds for either auxiliary mode count. [Conditional entropy continuity](https://arxiv.org/abs/1507.07775) and [Gaussian overlap conventions](https://arxiv.org/abs/1507.01941).

🟢 [Done] At $a=1/32$ and source half-step $0.005$, the proper-arclength entropy response of the retained three matter modes is $-3.43680\times10^{-4}$ and $-1.24278\times10^{-4}$ at occupation cutoff ten, for one and three auxiliary clock modes. The occupation error radii are $1.05\times10^{-4}$ and $3.49\times10^{-5}$, respectively, and the retained response is negative in both cases. Halving the source step changes the projected secants by less than $1.1\times10^{-9}$ for both identifications and auxiliary counts. At $a=1/64$, raising the cutoff from ten to fourteen yields negative retained response intervals $[-3.45923,-3.42068]\times10^{-4}$ and $[-1.27218,-1.25863]\times10^{-4}$ under proper-arclength identification. The occupation-error radii are below $2\times10^{-6}$ in both cases. The omitted-mode uncertainty keeps the full finite-grid sign unresolved. Run `python3 -B experiments/free_boson_clock_entropy_response.py`.

🟢 [Done] At $a=1/128$, the projected proper-arclength secants at occupation cutoff ten are $-3.43512\times10^{-4}$ and $-1.27689\times10^{-4}$ with one and three auxiliary clock modes. The occupation-error radii are $2.88\times10^{-3}$ and $1.35\times10^{-3}$, and both cutoff-ten intervals contain zero. Raising the cutoff to fourteen reduces the radii to $1.51\times10^{-5}$ and $6.31\times10^{-6}$ for proper arclength, giving retained response intervals $[-3.586,-3.284]\times10^{-4}$ and $[-1.340,-1.214]\times10^{-4}$. Both rod-label intervals also exclude zero on the negative side. The omitted-mode uncertainty remains about $\pm 0.020$ and $\pm 0.655$ under proper-arclength identification. It dominates the occupation uncertainty and leaves the full response sign unresolved. Each spacing can be reproduced separately with `--spacing`.

🟢 [Done] Evaluate the full matter-interval response with a joint Fock projection. At each interval, pool the two source endpoints and the two preparation branches to fix a common displacement origin and canonical thermal basis. Keep the Fock configurations with the lowest energies for the resulting positive quadratic Gibbs generator. Use the full Gaussian covariance when taking matrix elements with inactive occupations set to zero. The complement remains part of the original Hilbert space and supplies an explicit probability flag. Compute the signed projected entropy response with the common midpoint before adding the error intervals. The lower correction bound is $-\sum_i w_i h_2(p_i)$ by convexity of the relative entropy of coherence under binary pinching. The upper bound is $E_Q+p\log Z_Q$, with $E_Q$ the unnormalized quadratic energy of the complement, $p$ its probability, and $Z_Q$ its Gibbs partition function. A product thermal test and a squeezed pair independently validate the inactive vacuum projection. A factorized binary coherent mixture with an endpoint-independent thermal spectator reproduces the signed analytic response $0.0184420269$ within the computed interval of width below $10^{-7}$.

🟢 [Done] Intersect the joint Fock-tail bracket with bounds from the record information. The full-minus-projected mixture entropy is bounded below by the mean full-minus-projected component entropy. This follows from Holevo information data processing. For the upper bound, apply relative entropy data processing to the moment-matched Gaussian and evaluate the expectation of the logarithm of its projected reference. Subtracting the signed mean component correction from the signed total correction bounds the signed conditional information lost into the environment of the common projection. This formulation keeps all eight signs and the same sampled outcome labels. At $a=1/16$ and rank 384, the proper-arclength full response brackets narrow to $[-0.007527,0.006848]$ and $[-0.17457,0.17438]$ with one and three auxiliary clock modes, about five and eight percent below the corresponding widths from the joint Fock-tail bound alone. The signed record-information loss intervals are about $[-0.007188,0.007187]$ and $[-0.17447,0.17448]$. [Conditional information and Holevo bounds](https://arxiv.org/abs/1512.09047).

🟢 [Done] With $a=1/32$ and proper-arclength identification, increasing the joint rank from 64 to 192 to 512 decreases the maximum discarded probabilities from $7.09\times10^{-5}$ to $4.32\times10^{-6}$ to $1.97\times10^{-6}$ with one auxiliary clock mode, and from $3.02\times10^{-4}$ to $1.66\times10^{-4}$ to $8.46\times10^{-5}$ with three. At rank 512, the full response intervals are $[-0.01181,0.01113]$ and $[-0.34133,0.34108]$. Relative to the four-matter-mode intervals at this spacing, their widths decrease by 23 and 24 percent. Both include zero. The corresponding projected responses are $-3.40925\times10^{-4}$ and $-1.27588\times10^{-4}$. Run `python3 -B experiments/free_boson_clock_joint_loss.py --spacing 32`.

🟢 [Done] At $a=1/64$ and rank 512, the proper-arclength intervals are $[-0.01700,0.01631]$ and $[-0.57031,0.57005]$. They improve on the three-matter-mode occupation-controlled brackets at the same spacing by about 14 and 9 percent, respectively. Relative to $a=1/32$ at fixed rank 512, both widths increase and the maximum discarded probabilities reach $2.76\times10^{-6}$ and $1.43\times10^{-4}$. A fixed joint rank therefore does not yet give cutoff-independent uncertainty on the response.

🟢 [Done] At $a=1/128$ and rank 512, the proper-arclength joint brackets are $[-0.03342,0.03274]$ and $[-0.75891,0.75864]$. Their widths exceed the earlier four-matter-mode brackets at this spacing. The joint projected estimates are $-3.43901\times10^{-4}$ and $-1.30996\times10^{-4}$, with maximum omitted probabilities $5.07\times10^{-6}$ and $1.85\times10^{-4}$. Increasing the rank from 192 to 512 improves both brackets at this spacing. Across the tested spacings the rank-512 estimates are stable and negative, and the analytic tail intervals contain zero. The joint method has no resolved full-response sign in the continuum. Reproduce the finest-grid comparison with `--spacing 128 --ranks 192 512 --identification arclength`.

🟢 [Done] Screen spectral truncations of the individual Gaussian components at a fixed total rank. Combine identical components and select the largest thermal eigenweights after multiplying by the outcome probabilities. At $a=1/32$ and rank 512, the maximum omitted masses are $1.97\times10^{-6}$ and $3.12\times10^{-4}$ for one and three auxiliary clock modes. The single-mode case matches the pooled projection, while the three-mode case discards about 3.7 times as much probability as the pooled projection. The screen uses spectral weights alone. Run the joint-loss script with `--spacing 32 --ranks 192 512 --identification arclength --screen`.

🟢 [Done] Optimize a shared rank-$R$ subspace inside a larger joint energy basis $C$. At each interval, the largest eigenvectors of the equal-weight pool of the four projected density matrices maximize the average retained mass at rank $R$. Compute the maximum discarded probability across the eight signed terms separately. The compression of the reference Hamiltonian to the complement is the direct sum of its unchanged block outside $C$ and its compression to $C-P$. Calculate the omitted energy and partition function using these two blocks. The computed inner partition satisfies the Jensen upper bound from $\operatorname{Tr}[(C-P)e^{-H}]$. Keep the per-component pinching errors in both the adaptive and energy-ordered intervals. An analytic rotated thermal test has the same full entropy in all four terms and verifies the new entropy bounds. Retaining the full candidate basis also recovers the original result after rotation in an integration control. [Variational principle for the leading eigenspace](https://epubs.siam.org/doi/10.1137/0613006).

🟢 [Done] Use candidate dimension 768 and compare output ranks 192 and 512 at fixed physical parameters. At $a=1/32$ and rank 192, the adaptive interval width falls by 15 and 48 percent for one and three auxiliary clock modes, respectively. For three modes the adaptive rank-192 width is $0.67029$, compared with $0.68241$ for energy-ordered rank 512. At rank 512, the average discarded mass falls by 12 and 29 percent, while the interval widths fall by 3 and 13 percent. The adaptive rank-512 proper-arclength intervals are $[-0.01150,0.01082]$ and $[-0.29727,0.29701]$. Run `python3 -B experiments/free_boson_clock_joint_loss.py --spacing 32 --ranks 192 512 --candidate-rank 768 --identification arclength`.

🟢 [Done] Compare the rank-512 adaptive intervals at finer spacings under proper arclength identification. At $a=1/64$, the intervals become $[-0.01519,0.01450]$ and $[-0.50002,0.49976]$, width reductions of 11 and 12 percent relative to the energy ordering. At $a=1/128$, they become $[-0.03147,0.03079]$ and $[-0.70281,0.70255]$, reductions of 6 and 7 percent. The previous four-matter-mode intervals remain narrower at $a=1/128$. All full intervals contain zero.

🟢 [Done] Identify the two contributions to the interval width at $a=1/64$. With three auxiliary clock modes, adaptive rank 512 and candidate dimension 768, the pinching contribution is $0.4363$ and the Gibbs contribution is $0.5635$. The largest probability outside the candidate alone is $1.06452\times10^{-4}$. The largest probability outside the adapted rank-512 subspace is $1.06472\times10^{-4}$. Thus increasing the retained rank inside this candidate cannot substantially lower its worst discarded probability.

🟢 [Done] Enlarge the candidate basis from 768 to 1024 at fixed retained rank 512 on the $a=1/64$ grid. The full proper-arclength intervals become $[-0.01430,0.01362]$ and $[-0.39472,0.39446]$, additional width reductions of 6 and 21 percent for one and three auxiliary clock modes. With three auxiliary modes, the maximum discarded probability becomes $7.62986\times10^{-5}$ and the candidate floor is $7.60465\times10^{-5}$. The pinching and Gibbs widths decrease to $0.3315$ and $0.4577$. Both components still exceed the magnitude of the projected three-clock-mode response, about $1.30\times10^{-4}$. This motivates estimating the signed source-endpoint correction with a shared projector. Run the joint-loss script with `--spacing 64 --ranks 512 --candidate-rank 1024 --identification arclength`.

🟢 [Done] Pair source endpoints at a fixed adaptive projector $P$ inside the common energy candidate $C$. Resolve the complement entropy and binary pinching terms of the correction $S(\Phi_C\rho)-S(\Phi_P\rho)$ inside the computed matrices. For the remaining correction outside $C$, compare the subnormalized complementary states before taking the signed interval and preparation differences. Explicit Gaussian purifications bound the trace distance of each paired complementary state by the product of a projected vector distance and the sum of the square roots of its two probabilities. The diagonal variation inside $C$ gives a lower bound on the inside vector distance that can be subtracted in quadrature. Combine pairs with their original quadrature weights. On sorted complementary spectra, the classical positive and negative differences have energies no greater than the passive energies of the respective endpoint states. The two bounds on the homogeneous entropy difference use Gibbs bounds on those differences and binary mixing terms. Use 61 inverse temperatures from $2^{-12}$ to $2^3$ and compare to an independently evaluated bound using the same grid without pairing. The paired loss bound for pinching uses binary conditional entropy continuity. [Energy-constrained entropy continuity](https://arxiv.org/abs/2410.02686) · [Conditional entropy continuity](https://arxiv.org/abs/1507.07775).

🟢 [Done] Verify the paired formulas on analytic controls. Identical subnormalized complement states give exactly zero entropy difference. A block-unitary change to the head of a finite state with a shared tail preserves the resolved pinching loss and complement entropy to $2\times10^{-14}$. Random noncommuting finite tail pairs satisfy the two signed entropy bounds. A displaced-vacuum pair with a vacuum projection verifies the purification-based tail trace norm bound against its exact rank-two value.

🟢 [Done] Use retained rank 512, proper arclength, and source half-step $0.005$. With $a=1/32$ and candidate rank 768, pairing the outer entropy narrows the interval by about 21 and 37 percent relative to the independently optimized Gibbs bounds with one and three auxiliary clock modes. With the component pinching cap enabled, the paired intervals are $[-0.00727,0.00659]$ and $[-0.15143,0.15117]$. With $a=1/64$ and candidate rank 1024, the paired intervals are $[-0.00785,0.00716]$ and $[-0.19192,0.19166]$, reductions of 22 and 39 percent. The complement entropy improves for all four source pairs at each count and spacing. Binary conditional entropy continuity does not improve the pinching interval. The resolved finite candidate correction is less than $4\times10^{-7}$ in absolute response at both spacings. Run `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 64 --candidate-rank 1024`.

🟢 [Done] Test a component pinching cap using each Gaussian component's exact full entropy, its flagged projected entropy, and its Gibbs tail bound. The pinching loss is convex, so these component caps can be averaged. At $a=1/32$, the pinching contribution to the width decreases by $0.2$ percent with one auxiliary clock mode and is unchanged to the recorded precision with three. In the paired intervals it contributes about 76 and 88 percent of the remaining width. Enable this test with `--component-pinching`.

🟢 [Done] At $a=1/128$, with retained rank 512 and candidate rank 768, the proper-arclength paired intervals are $[-0.01395,0.01326]$ and $[-0.35893,0.35867]$ with one and three auxiliary clock modes. Their widths are about 21 and 42 percent smaller than the independently optimized Gibbs intervals at the same candidate rank, and about 8 and 25 percent smaller than the earlier four-matter-mode intervals. The pinching bound accounts for about 75 and 86 percent of the paired widths. Both intervals contain zero. These are finite-grid centered-difference bounds. Run `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 128`.

🟢 [Done] Align the source-endpoint pinching comparison by a single block-diagonal unitary that acts only inside the candidate projection $C$. Purify each paired Gaussian component using the same outcome label and choose its relative phase so its full overlap is positive. Integrate the two system position variables and their shared auxiliary position variables to obtain the Bargmann coefficients of the reduced cross operator $X=\operatorname{Tr}_{\rm aux}|\psi_+\rangle\langle\psi_-|$. The full overlap determines the complementary overlap $f_Q=f-\operatorname{Tr}(CXC)$. The maximum aligned overlap is $\|CXC\|_1+|f_Q|$. The singular-value optimization is applied to the weighted cross operator after summing over components. This preserves the mixture's pinching loss. The cross kernel reproduces coherent-state matrix elements, the ordinary mixed Gaussian kernel on identical input, and the full Gaussian overlap magnitude. A head-only rotation with nonzero off-diagonal coherence aligns exactly to overlap one in the analytic control.

🟢 [Done] Bound the change of pinching through the two aligned purification blocks. Write the loss as the homogeneous binary conditional entropy $F(A,B)=S(A)+S(B)-S(A+B)$ on the purifying environment, with $A=XX^\dagger$ and $B=YY^\dagger$ from the head and tail vectors. Along the linear interpolation, put $M=A+B$. In eigenbases of $A$ and $M$, the squared head derivative norm is $\operatorname{Tr}[A(\log M-\log A)^2]$. The scalar inequality $\log^2r\le r+r^{-1}-2$ and $\operatorname{Tr}A^2M^{-1}\le\operatorname{Tr}A$ bound it by $\operatorname{Tr}B$. For the tail derivative, apply concavity of $\log^2(e+r)$ on $r\ge0$ to the positive-log part and use $\log^2r\le 4/(e^2r)$ for $r<1$. Its squared norm is bounded by $q[\log^2(e+1/q)+4/e^2]$ at tail mass $q$ and total trace at most one. The expression increases with $q$, and the squared norm is also at most one. Use the maximum endpoint tail mass and the two vector distances to integrate these bounds. Prove the finite-rank result with a positive regularizer and pass to trace-class purifications by binary conditional entropy continuity. The radius vanishes on exact alignment of both blocks and bounds the changes for tested noncommuting controls. [Conditional entropy continuity](https://arxiv.org/abs/1507.07775).

🟢 [Done] Reuse each label's complementary cross overlap to tighten the outer entropy difference. For this separate trace-distance bound, align the auxiliary phases by the complementary overlaps independently for each label. Multiply the resulting complementary vector distance by the sum of the two square-root complementary probabilities and sum the product over the labels. Intersect with the previous purification bound. A coherent-state control checks the resulting bound against its exact complementary rank-two trace norm.

🟢 [Done] At $a=1/32$, use retained rank 512 and candidate rank 768 with proper-arclength identification. The aligned full-state distance bounds are about 84 to 90 percent of the original values for both auxiliary counts. The global continuity estimate alone leaves both pinching intervals unchanged. The two-block bound reduces the pinching width from $0.01059$ to $0.0008986$ with one auxiliary clock mode and from $0.26556$ to $0.004708$ with three. The complementary overlaps reduce the previously paired entropy widths from $0.003299$ to $0.0004465$ and from $0.037041$ to $0.004735$. The full intervals are $[-0.001014,0.000332]$ and $[-0.004850,0.004593]$, about 90 and 97 percent narrower than the prior paired intervals. Run `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 32 --align-pinching`.

🟢 [Done] At $a=1/64$, retained rank 512 and candidate rank 1024, the full proper-arclength intervals are $[-0.001155,0.000470]$ and $[-0.007785,0.007522]$ for one and three auxiliary clock modes. Compared with the previous paired intervals, their widths decrease by 89 and 96 percent. All four source pairs improve for both the complement entropy and the pinching correction. The global aligned continuity bound by itself still gives no pinching improvement. Run the paired-tail script with `--spacing 64 --candidate-rank 1024 --align-pinching`.

🟢 [Done] Screen the full-response sign on the coarse grid $a=1/16$ for one auxiliary clock mode. At proper arclength, retained rank 512 and source half-step $0.005$, enlarging the candidate from 768 to 1280 changes the interval from $[-7.61\times10^{-4},8.34\times10^{-5}]$ to $[-6.30\times10^{-4},-4.81\times10^{-5}]$. The maximum omitted probability falls from $9.75\times10^{-7}$ to $6.39\times10^{-7}$. The second interval determines a negative centered-difference response for this finite-grid protocol.

🟢 [Done] On the finest tested grid $a=1/128$, at retained rank 512, candidate rank 768 and half-step $0.005$, the aligned proper-arclength intervals are $[-0.001812,0.001121]$ and $[-0.019597,0.019323]$ with one and three auxiliary clock modes. These widths are 89 and 95 percent below the previous paired intervals at the same settings. The pinching and complement entropy widths are $0.001444$ and $0.001489$ for one mode, and $0.009196$ and $0.029724$ for three. Both signs remain admissible at this spacing. Run the paired-tail script with `--spacing 128 --align-pinching`.

🟢 [Done] Halve the source step on the coarse grid at candidate rank 1280. The projected candidate response changes by about $3.5\times10^{-10}$, while the bound widens to $[-7.11\times10^{-4},3.27\times10^{-5}]$. This run leaves the sign open at the smaller step.

🟢 [Done] At the smaller half-step $0.0025$, increase the coarse-grid candidate rank from 1280 to 1536 while holding retained rank 512 fixed. For one auxiliary clock mode the full interval becomes $[-5.7832\times10^{-4},-9.9490\times10^{-5}]$, and the maximum omitted probability decreases to $2.609\times10^{-7}$. The result is negative at both tested half-steps once the candidate space is large enough for each test. The lattice and infinitesimal-source limits remain open. Run the paired-tail script with `--spacing 16 --candidate-rank 1536 --auxiliaries 1 --amplitude 0.0025 --align-pinching`.

🟢 [Done] Evaluate the aligned overlap bounds at one, four, and sixteen times the baseline outward overlap margins from the same projected cross operators. Keep the Gaussian preparation, candidate space, and other numerical allowances fixed. Check that the intervals widen monotonically with the overlap margins. This measures sensitivity to the overlap allowance in double precision. A directed-rounding bound on the cross kernel and other floating-point operations remains open.

🟢 [Done] Build the joint Fock recurrence using the occupied-mode indices of each basis state. This avoids allocating a dense array of mode occupations for every pair of Fock states on each shell. The resulting recurrence arrays exactly match the previous construction on five controls, including the vacuum-only case and a 64-mode candidate of rank 768.

🟢 [Done] Refine the proper-arclength full von Neumann calculation at retained rank 512 and candidate rank 1536, with one auxiliary clock mode. Keep the physical source, measurement rule and regional algebra fixed. All four intervals below use the baseline overlap margin. Each row bounds the full centered difference on its finite lattice for the specified outcome quadrature.

| Spacing | Source half-step | Candidate response | Full response interval | Maximum outer probability |
| --- | ---: | ---: | ---: | ---: |
| $1/32$ | 0.005 | $-3.406041\times10^{-4}$ | $[-8.31634,1.50346]\times10^{-4}$ | $1.21337\times10^{-6}$ |
| $1/32$ | 0.0025 | $-3.406037\times10^{-4}$ | $[-9.87746,3.06449]\times10^{-4}$ | $1.21333\times10^{-6}$ |
| $1/64$ | 0.005 | $-3.419330\times10^{-4}$ | $[-10.0605,3.21710]\times10^{-4}$ | $1.49877\times10^{-6}$ |
| $1/128$ | 0.005 | $-3.426757\times10^{-4}$ | $[-12.5111,5.64392]\times10^{-4}$ | $1.80444\times10^{-6}$ |

At half-step $0.005$, the widths decrease by 27, 18, and 38 percent relative to the earlier candidate ranks 768, 1024, and 768, respectively. The full intervals all include zero. At $a=1/32$, halving the step changes the candidate response by $3.66\times10^{-10}$ and the outer probability by $4.61\times10^{-11}$, while the full interval widens by 32 percent. At the smaller step, multiplying the overlap margin by four and sixteen raises its upper endpoint to $5.39038\times10^{-4}$ and $9.69378\times10^{-4}$. These comparisons isolate the sensitivity to the numerical overlap allowance at fixed candidate rank. Run `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 32 --candidate-rank 1536 --auxiliaries 1 --amplitude 0.0025 --align-pinching` and substitute the other spacings and half-step from the table.

🟢 [Done] Sharpen the head derivative estimate analytically. Set $A=XX^\dagger$, $B=YY^\dagger$, $M=A+B$, and $P_A$ to the support projection of $A$. Sum $\log^2(m/a)\le m/a+a/m-2$ over positive $a$ and $m$ in the eigenbases of $A$ and $M$. The gradient norm squared is at most $\operatorname{Tr}(P_A M)+\operatorname{Tr}(A^2M^+)-2\operatorname{Tr}A\le\operatorname{Tr}(P_A B)$. Here $M^+$ is the inverse on its support. Along the aligned linear interpolation, the head support stays in the range of $J=[X_-,X_+]$. The tail mass projected onto that range is convex along the interpolation, so its endpoint maximum bounds the head coefficient throughout. Evaluate an endpoint mass as $\operatorname{Tr}[(J^\dagger J)^+(J^\dagger Y)(J^\dagger Y)^\dagger]$. A finite noncommuting control checks this Gram formula against an explicit projection and verifies the derivative bound at five points. The lattice intervals in the table use the original full tail mass in the head bound.

🟢 [Done] Use a regularized Gram matrix to bound the head gradient. For an eigenvalue $a\leq\eta$ of $A$, bound its contribution by $g(a)=a[\log^2(1/a)+4/e^2]$ using $M\leq 1$ and $a\langle i|M^+|i\rangle\leq1$. If $\lambda_j$ are the descending eigenvalues of $J^\dagger J$, then the low part of the squared gradient is at most $\sum_{j=1}^{C}g(\min(\eta,\lambda_j))$ for the small thresholds used here. This follows from $A(t)\leq JJ^\dagger$, since $X(t)=J[(1-t)I,tI]^\mathsf{T}$, and monotonicity of $g$ in the threshold range. On eigenvalues of $A$ above $\eta$, operator monotonicity gives $P_{A,>\eta}\leq(1+\gamma/\eta)J(G+\gamma I)^{-1}J^\dagger$, with $G=J^\dagger J$. Evaluate the trace against $B$ in a finite Fock band beyond the candidate and add the full probability outside the band, since the regularized projector is a contraction. The maximum over the two endpoints bounds the entire interpolation. Minimize over tested $\eta,\gamma$ and intersect with the original bound.

The implementation treats the Gram error in operator norm and the band's cross-matrix error in Frobenius norm. For allowances $\delta_G,\delta_Z$, it uses the smaller matrix $\tilde G+(\gamma-\delta_G)I$ for the inverse bound and a triangle inequality for $Z=J^\dagger Y$. The Gram spectrum enters the low-eigenvalue sum with an upper shift by $\delta_G$. The lattice diagnostic uses $2\times10^{-13}$ for both allowances and retains the previously used probability margin. These are numerical allowances. An independent roundoff enclosure for the physical Gaussian kernels remains open. Test rank deficiency, a perturbation producing a small negative Gram eigenvalue, the exact noncommuting gradient, and a Gaussian response with known sign.

🟢 [Done] Exercise the finite-band calculation on the $a=1/32$ lattice with one auxiliary clock mode and source half-step $0.005$. For retained rank 64, candidate rank 128, and audit rank 256, the response interval narrows from approximately $[-3.7343,3.0240]\times10^{-3}$ to $[-3.5534,2.8431]\times10^{-3}$. The squared head bounds are 40 to 71 percent of the original tail-mass bounds across the four endpoint pairs. The full interval still includes zero. Run `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 32 --retained-rank 64 --candidate-rank 128 --head-audit-rank 256 --auxiliaries 1 --align-pinching`.

🟢 [Done] At retained rank 512, candidate rank 768, and audit rank 1152, the original and audited response intervals agree to the reported precision. The bound counts 85 to 91 percent of the candidate's omitted probability wholly outside the audit band across the four endpoint pairs.

🟢 [Done] At retained rank 512, candidate rank 1536, and audit rank 2048, the original and audited intervals both give approximately $[-8.31630,1.50342]\times10^{-4}$. The probability beyond the audit band is 72.9 percent of the candidate tail in the first two endpoint pairs and 96.2 percent in the last two. In a best-case diagnostic for this bound, set the projected contribution inside the band and the small-eigenvalue cost to zero. The remaining probability alone permits at most $3.27\times10^{-5}$ improvement of the upper endpoint, which would leave it at $+1.18\times10^{-4}$. This quantifies the obstruction at this audit size and identifies the infinite complement as the priority for the next calculation. Reproduce with `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 32 --candidate-rank 1536 --head-audit-rank 2048 --auxiliaries 1 --align-pinching`.

🟢 [Done] Merge the coincident axis and corner outcomes in the one-auxiliary-mode quadrature. Their combined probabilities give the same three nodes as the one-dimensional product rule. This reduces sampled components from five to three and pairs of labels in a future product sum from 25 to nine. Repeating the rank-128 audit changes the candidate response by $3.42\times10^{-12}$ and the tested audit endpoints by at most $1.05\times10^{-8}$ in double precision.

🟢 [Done] Compute the full-complement product at fixed head rank. For the system cross operators $O_{st}$ of the aligned purifications, the $(s,u)$ block of $K_t=(J^\dagger Y_t)(J^\dagger Y_t)^\dagger$ is, up to conjugation, $P O_{st}Q O_{tu}P=P O_{st}O_{tu}P-(P O_{st}P)(P O_{tu}P)$, where $P$ projects onto the candidate and $Q=1-P$. Integrate the intermediate system position by a Gaussian Schur complement before projecting onto the Fock basis. Apply the phase for each outcome label before composing the mixtures. Coherent and thermal products match their analytic matrix elements. A two-label mixed Gaussian test matches the full complement product against a 48-state explicit complement sum to $3\times10^{-14}$. An independent analytic entropy response exercises the signed product interval.

🟢 [Done] Propagate a specified Frobenius error $\delta_K$ on the product residual. In the computed Gram eigenbasis use the denominators $d_j=\tilde\lambda_j+\gamma-\delta_G>0$ from the lower Gram estimate. For a selected set of stronger directions add the numerical allowance $\delta_K(\sum_{j\,\mathrm{strong}}d_j^{-2})^{1/2}$ to their inverse-weighted trace. For the remaining directions use $q\max_{j\,\mathrm{weak}}(\tilde\lambda_j+\delta_G)/d_j$, where $q$ bounds the endpoint tail mass. This follows from $G\leq\tilde G+\delta_G I$ compressed to those directions and the operator norm of the resulting regularized projection. Minimize over all splits of the ordered spectrum. A perturbed Gram control independently verifies the trace estimate using eigenvalues down to $10^{-15}$. The lattice results profile stipulated error allowances. A measured upper bound on the physical kernel and residual roundoff remains open.

🟢 [Done] Compare full products, finite bands, and the original bound at $a=1/32$, proper arclength, one auxiliary mode, and half-step $0.005$. At candidate rank 128 the full-product interval with zero residual allowance is approximately $[-3.621,2.911]\times10^{-3}$. An allowance of $10^{-17}$ gives $[-3.720,3.010]\times10^{-3}$, compared with $[-3.734,3.024]\times10^{-3}$ before the correction and $[-3.553,2.843]\times10^{-3}$ with the finite band. At candidate ranks 512 and 1536 the full product gives the same interval as the original bound, across tested residual allowances from zero to $2\times10^{-13}$. At rank 1536 the interval is approximately $[-8.31632,1.50344]\times10^{-4}$. The largest negative Rayleigh-diagonal norm in the rank-1536 product calculation is $1.17\times10^{-15}$, indicating cancellation in the residual. In the first rank-1536 endpoint pair, the support trace estimated using Gram eigenvalues above $10^{-6}$ accounts for 59.0 percent of the tail mass. The estimate rises to about 95 percent with threshold $10^{-8}$, and becomes numerically unstable at $10^{-12}$. These are double-precision support diagnostics for that pair. Reproduce the response with `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 32 --candidate-rank 1536 --auxiliaries 1 --align-pinching --head-product`.

🟢 [Done] Derive a spectral weight for the head log-gradient bound. For each positive head eigenvalue $a_i$ with eigenvector $v_i$, define $b_i=\langle v_i|B|v_i\rangle$. The bound $\log^2 r\leq4(r-1)^2/\sqrt r$ follows by applying the earlier scalar log inequality to $\sqrt r$. Since $(M-a_i)v_i=Bv_i$, its contribution to the squared gradient is at most $4\langle Bv_i|\sqrt{M^+}|Bv_i\rangle/\sqrt{a_i}\leq4\sqrt{\|B\|/a_i}\,b_i$. The last step uses Cauchy–Schwarz, $B^2\leq\|B\|B$, and $BM^+B\leq B$. Intersect this with the earlier bound $b_i$ and check the resulting weighted sum against the exact noncommuting gradient at five points. The lattice intervals above use the earlier gradient estimate.

🟢 [Done] Evaluate the full-complement endpoint purity using $\operatorname{Tr}[(Q\rho Q)^2]=\operatorname{Tr}\rho^2-2\operatorname{Tr}(P\rho^2P)+\operatorname{Tr}[(P\rho P)^2]$. Evaluate the three terms from Gaussian phase-space overlaps, the composed Gaussian kernels, and the candidate matrices. The resulting Hilbert–Schmidt norm bounds the operator norm of $B_t=Y_tY_t^\dagger$ along the aligned linear path by convexity of $\|Y_t\|$. Compare the exact identity against a 48-state mixed Gaussian control and report separately assumed purity and product error allowances for physical data. An audit band also supplies independent lower bounds on the exact tail purity and norm.

🟢 [Done] Refine the spectral weight with $\delta\in\{1/8,\ldots,7/8\}$. For each $\delta$, use $\log^2 r\leq C_\delta (r-1)^2/r^{1-\delta}$. With $r=e^{2u}$ the required maximum is bounded by $(v/\sinh v)^2e^{2\delta v}$ for $v=|u|$ and is enclosed by monotone factors on finite panels and an exponentially decaying tail bound. Concavity of $x^{1-\delta}$ in the spectral measure of $M^+$ and $BM^+B\leq B$ give the head eigenmode weight $C_\delta(\|B\|/a_i)^\delta$. The minimum over the exponents and the previous unit bound reduces the squared log-gradient estimate. Verify the scalar and matrix estimates on independent controls.

🟢 [Done] Enclose the weighted head estimate along the continuous interpolation. For $b\geq\max_t\|B_t\|$, let $h(a)=\max(0,1-\min_\delta C_\delta(b/a)^\delta)$ and $h(0)=0$. Bound $h(a)$ below by $\alpha a/(a+\gamma)-c$ using monotone endpoint estimates in $a$. Compress the aligned head to 192 midpoint-selected columns and use operator monotonicity of $R_\gamma(A)=A(A+\gamma I)^{-1}$ for a lower witness. Use the independently computed endpoint products and the identity $B_t=(1-t)B_0+tB_1-t(1-t)(Y_1-Y_0)(Y_1-Y_0)^\dagger$ to bound the trace of this witness with $B_t$ from below. Use the upper Gram allowance and a Frobenius residual penalty in the inverse-weighted trace. The witness trace has Lipschitz bound $q d_H/\sqrt\gamma+2\sqrt q\,d_T$, where $q$ is the maximum tail probability and $d_H,d_T$ are the aligned vector distances. Integrate this allowance on each midpoint panel and use concavity of the square root for the integrated gradient. Compare one, four, and sixteen panels. A noncommuting example with a separate head basis rotation verifies the enclosure against an explicit log-gradient evaluation along the path.

🟢 [Done] Check the purity and spectral path on the $a=1/32$ lattice with half-step $0.005$ and one auxiliary mode. At candidate rank 128 with audit rank 256, every audit-band purity is below the corresponding full-complement result. At candidate rank 512, the path upper response endpoint goes from $4.850971\times10^{-4}$ (one panel) to $4.845567\times10^{-4}$ (four) and $4.843084\times10^{-4}$ (sixteen), for assumed product and purity allowances $10^{-17}$ and $2\times10^{-15}$. At the larger allowances $2\times10^{-13}$ for both quantities, the sixteen-panel endpoint is $4.847605\times10^{-4}$. All modeled intervals include zero. The smaller allowance pairs are sensitivity diagnostics. An independent roundoff enclosure is open.

🟢 [Done] Repeat the continuous-path calculation at retained rank 512 and candidate rank 1536. The original upper endpoint is $1.5034615\times10^{-4}$. With the seven-exponent bound and sixteen panels, the upper endpoint is $1.4845411\times10^{-4}$ for assumed product and purity allowances $10^{-17}$ and $2\times10^{-15}$. With $2\times10^{-13}$ for both allowances, the one-, four-, and sixteen-panel upper endpoints are $1.5034615$, $1.5015573$, and $1.5004063$, all in units of $10^{-4}$. The last interval is approximately $[-8.31329,1.50041]\times10^{-4}$. The path's head correction shrinks mainly in the second endpoint pair. In the last two pairs, the tail probability itself supplies the tightest available norm cap. Raw endpoint purities differ by up to $3.29\times10^{-14}$ between runs with different BLAS thread counts. Some raw values exceed the probability-squared bound. The implementation retains the independent probability cap, and these differences limit the interpretation of the smaller numerical allowances. The physical and continuum signs remain open. Reproduce with `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 32 --candidate-rank 1536 --auxiliaries 1 --align-pinching --head-product --spectral-path`.

🟢 [Done] Evaluate the complementary tangent at derivative scale. Between each pair of Gaussian purifications interpolate the quadratic and linear wavefunction parameters, normalize at each interpolation point, and choose the horizontal phase with $\langle\psi_t|\dot\psi_t\rangle=0$. Keep the midpoint Fock projection $P$ fixed. For $Q=1-P$, compute $\|Q\dot\psi_t\|^2=\|\dot\psi_t\|^2-\operatorname{Tr}[P\operatorname{Tr}_{\rm aux}|\dot\psi_t\rangle\langle\dot\psi_t|P]$. The full norm is a centered Gaussian second moment. The projected norm is the mixed derivative of the Bargmann kernel, evaluated by propagating its value, left derivative, right derivative, and mixed derivative through the existing Fock recurrence. Restrict the recurrence to the ancestors of the requested diagonal. Coherent derivatives match exact Fock amplitudes. An independent 65-digit calculation differentiates Gaussian integrals in both source arguments and in the Bargmann variables through occupation two for a correlated complex Gaussian. The full, projected, and complementary values agree within $3\times10^{-16}$.

🟢 [Done] Bound the endpoint trace and vector distances using the continuous Gaussian path. Midpoint whitening gives a uniform horizontal speed-squared upper bound $s_*^2$. The derivative polynomial has centered Gaussian fourth moment bounded by 15 times its squared second moment, by Wick's formula. Differentiating the horizontal gauge condition bounds the constant term of the acceleration by $2s_*^2$. Thus $\|\ddot\psi_t\|\leq(\sqrt{15}+2)s_*^2$. On each midpoint panel use the mean distance to the midpoint to bound the integral of the complementary speed, and test one, four, and sixteen panels. Bound the complementary trace norm with the sum of endpoint tail amplitudes times the path length. For pinching, also bound the difference between the integrated horizontal phase and the full-overlap phase of each label. The phase integration allowance is $s_*^2/(2N)$ for $N$ panels. Choose the identity tail rotation for this path and combine the labelwise vector bounds in quadrature. An exact complex coherent state verifies the phase-pinned distance. Use the tighter of the new and original bounds for each term.

🟢 [Done] Recompute the centered response on the $a=1/32$ lattice at retained rank 512 and candidate rank 1536 with one auxiliary clock mode. Use sixteen midpoint panels and the largest tested relative allowance, $2\times10^{-8}s_*^2$, on the squared tangent norm. The compact trace recurrence visits 38,869 and 49,375 coefficients in the two intervals, compared with 2,359,296 entries of a dense projected matrix. The derivative-scale complement trace and vector bounds each decrease by approximately 50 percent in all four pairs when the half-step is halved. For the full response, the original interval width increases by 32 percent when the step is halved, while the derivative-scale width increases by 6.4 percent.

| Source half-step | Original response interval | Derivative-scale response interval |
| ---: | ---: | ---: |
| 0.005 | $[-8.31635,1.50347]\times10^{-4}$ | $[-7.56478,0.75180]\times10^{-4}$ |
| 0.0025 | $[-9.87746,3.06449]\times10^{-4}$ | $[-7.82920,1.01593]\times10^{-4}$ |

At the smaller step, the complement entropy width falls from $4.600\times10^{-4}$ to $2.437\times10^{-4}$, and the pinching width falls from $8.342\times10^{-4}$ to $6.408\times10^{-4}$. The tested tangent allowances are relative to the derivative scale. An independent lattice roundoff enclosure remains open. The centered response intervals contain zero. Run `python3 -B experiments/free_boson_clock_paired_tail.py --spacing 32 --candidate-rank 1536 --auxiliaries 1 --amplitude 0.0025 --align-pinching --tangent-tail`, substituting the larger half-step for the first row. Run the independent checks with `PYTHONPATH=experiments python3 -B -c 'from free_boson_clock_tangent import check_tangent_high_precision; check_tangent_high_precision()'` in an environment with `mpmath`.

🟢 [Done] Repeat the two half-steps at $a=1/64$ with the same ranks and physical preparation. The derivative-scale intervals at half-steps $0.005$ and $0.0025$ are approximately $[-9.25516,2.41141]\times10^{-4}$ and $[-10.00193,3.15552]\times10^{-4}$. Width growth under step halving decreases from 34 percent with the original bound to 13 percent. The complementary trace and phase-pinned vector bounds have small-step to large-step ratios from 0.499 to 0.519. At both spacings the derivative-scale pinching width changes by less than 0.03 percent under step halving. The residual width growth comes from the complementary entropy estimate, whose width increases by 28 and 36 percent at $a=1/32$ and $a=1/64$, respectively.

🟢 [Done] Enlarge the candidate to rank 2048 at $a=1/32$ and repeat both half-steps. The maximum outside probability is about $8.84\times10^{-7}$. At half-step $0.005$ the original interval is approximately $[-7.494,0.682]\times10^{-4}$ and the derivative-scale interval is $[-6.7492,-0.06291]\times10^{-4}$. The upper endpoint is negative with one, four, and sixteen panels for the tested allowances. At half-step $0.0025$ the derivative-scale interval is $[-6.9258,0.11350]\times10^{-4}$. This determines a negative centered response at the larger half-step, on this lattice and for the specified outcome quadrature, conditional on the numerical allowances. The smaller half-step remains open at this candidate rank.

🟢 [Done] Recheck the larger half-step at rank 2048 with one BLAS thread after the three-thread calculation. The upper endpoint changes by $2.8\times10^{-10}$. With the original overlap allowances multiplied by one, four, and sixteen, the upper endpoints at sixteen panels are $-6.292\times10^{-6}$, $-6.155\times10^{-6}$, and $-5.608\times10^{-6}$. At the smaller half-step, candidate rank 2304 lowers the maximum omitted probability to $7.89\times10^{-7}$ and gives an interval of approximately $[-6.6899,-0.12216]\times10^{-4}$. The sixteenfold overlap allowance still gives an upper endpoint of $-9.58\times10^{-6}$. Thus both centered responses at $a=1/32$ are negative under the tested numerical allowances once the candidate rank is sufficient. The $a=1/64$ intervals at rank 1536 still include zero. The infinitesimal-source and continuum signs remain open. Use `--tangent-tail --align-pinching --spacing 32 --candidate-rank 2304 --amplitude 0.0025 --auxiliaries 1` for the smaller half-step.

🟠 [Next] Reduce the remaining retained-block pinching contribution and obtain a source-step-uniform estimate of the complementary entropy. Compare the aligned head tangent using the freedom to rotate the retained system block and control its small eigenvalues. The current complementary-entropy estimate still widens as the source step shrinks. Test a signed entropy expansion around a common complementary reference and bound its logarithmic spectral weight and relative-entropy remainder along the source path. Then repeat the source-step and lattice sequences independently before drawing a continuum sign conclusion. Extend to more auxiliary clock modes after the one-mode test. A fully unresolved quantum clock still requires a relational algebra that specifies how its remaining clock-field correlations enter. Lower-dimensional intervals and disks require their own radius scaling. The $r^4$ Einstein-ball test uses three spatial dimensions.

🟠 [Next] Use Gaussian lattice states for the first geometry extraction comparison. Measure mutual information, diffusion, and retarded response in common lattice and clock units while changing the state and a local bond independently. Retain the triangle-inequality counterexample as a control. If a graph metric is introduced, specify its edge rule and report sensitivity to the rule and to any embedding. A quench can then test the time-resolved information response against the retarded propagation scale.

🔴 [Later] Extend the benchmarks to interacting spin chains and quantum circuits once the comparison observables are calibrated. Treat finite-temperature KMS response and open-system relaxation as separate dynamical probes. Reserve a horizon interpretation for a measured causal or operational criterion.

⭕️ [Pending] Hardware tomography requires a suitable device and a measurement protocol with a specified observable and error budget. Cold-atom correlation or Rényi measurements and superconducting code-subspace demonstrations can test their respective observables when those resources are available. Keep library extraction scoped to interfaces shared by validated controls.

## Research priority after comparison with null-cone quantization

Retain the microscopic emergence objective and the fixed-generalized-volume entropy test. Give the definition and gluing of the physical regional algebra priority over further smooth-background coefficient fits. Chandrasekaran starts from four-dimensional vacuum Einstein gravity with a specified Newton coupling. The paper's affine null clock, selected diamond states and corner trace supply a comparison for our vacuum Einstein limit. Our scalar clock carries stress and our ball moves at fixed generalized volume. Equivalence of the two region and state prescriptions would require a separate derivation. In particular, Eq. (5.50) includes a trace normalization in addition to the mean area term, and the horizon application imposes the null-expansion conditions of Eq. (5.51). [Chandrasekaran, Sections 3.6 and 5.3, v1](https://arxiv.org/html/2611.34924v1)

- 🟢 [Done] Reproduced the existing flat CFT control at four radii. The maximum absolute total entropy variation divided by the fourth power of the radius was below $5\times10^{-12}$ in the benchmark units. The physical clock calculation remains open. [Local sphere calculation](experiments/matched_pure_ball.py)

### Decision after the common-flux tests

Continue the vacuum Einstein benchmark. Its immediate question is whether the radial and angular fluxes define two independent observables of the smoothly sewn quadrupole. The current evidence comes from three calculations with different inputs.

| Calculation | Measured result | What the result establishes |
|---|---|---|
| Direct Dirac reduction of the four raw tensor trace jumps | The shared metric–flux bracket has rank two at polynomial orders two and three. The corresponding coordinate densities are 0.413159395 and 0.169181635. | The Dirac and symplectic pullback measures agree within each finite trace model. Comparing the two densities across orders requires a state and a coordinate map. [Trace reduction](experiments/einstein_trace_dirac_sewing.py) |
| Strong momentum constraints with matched spatial traces | At fixed master momentum the two pure common-flux variations pair to zero in the sewn bulk form. In the pure displacement sector the induced trace and shear fix both dressed relative displacements. | The spatial embedding sector tested so far supplies no independent conjugate coordinate after smooth matching. The radiative traces and time-dependent normal frame still enter the full junction. [Bulk pairing](experiments/einstein_strong_flux_pairing.py) · [Spatial junction](experiments/einstein_spatial_embedding_junction.py) |
| Endpoint packet transfer at half-width $1/8$ | With the same supplied flux map in both integrals, the largest log determinant and quadratic source gaps in the review run were $3.5\times10^{-12}$ and $3.5\times10^{-10}$ (rounded up). | This checks the transfer conditional on the packet identification. The small gaps give no independent determination of that identification or its absolute measure. [Transfer comparison](experiments/einstein_polynomial_packet_phase.py) |

1. 🟠 [Next] **Identify the observable on one regulated constraint surface.** Start from independent faces of the same Lorentzian ADM action and keep the radiative traces, temporal and tangential embeddings, and boost. Derive the dressed fluxes $F_1,F_2$ and the oriented junction rows before imposing a packet. Pull back the full symplectic form in both orders (bulk reduction first and junction reduction first), removing proper gauge and recording residual modes explicitly. On the same fixed boundary sector check whether $dF_i$ annihilates every null direction being quotiented. For surviving observables compare their independence and brackets in the two reductions under an explicit map, including a common change of frame. A null pairing in the spatial block alone cannot classify a gauge direction or a sector label.
2. 🔴 [Later] **Choose the endpoint state from that result.** If two independent commuting flux momenta survive, derive their measure and transport the normalized packet centered at $(2,-3)$ to the master variables. Keep the packet only at the endpoints and integrate the interior flux histories. If a component is fixed by radiative data, use its derived expression. If it varies on a gauge orbit, a packet in that component requires a different physical observable. If it labels separate sectors, specify the sector weighting independently. If the reductions still disagree, identify the first constraint or surface term that changes their rank before extending the transfer grid.
3. 🔴 [Later] **Test composition for the resulting physical state.** With the same outer preparation and moving proper-distance collar of half-width $1/8$, independently assemble the cut and uncut amplitudes. Test the absolute zero-source ratio and the linear and quadratic derivatives of their log ratio with respect to the same curvature source. Track the finite local source term separately. Repeat under frame changes and radial and time refinement with numerical error estimates. Only after vacuum composition passes, restore the physical clock and derive its regional trace. The fixed-generalized-volume $r^4$ test then uses the constraint and state response and an independently fixed subtraction.

### Implementation order and decision criteria

The first implementation is a vacuum Einstein cut-and-glue calculation on a round two-sphere in a flat reference geometry. Use one weak, nonconstant boundary source as well as the source-free amplitude. The outer preparation and regulator must agree on both sides of every comparison. The steps below set the project-wide priority for the clock–gravity candidate.

1. 🟠 [Next] **Derive the boundary data and test composition at one replica.** Obtain the corner symplectic potential from the regulated Einstein action. Identify the induced two-metric, the identification of points across the cut and the relative boost of the two normal frames. With the two faces given opposite orientations, the common frame shift must have zero total charge and the relative boost must be conjugate to the area density divided by $8\pi G_{\rm N}$. Use the Newton coupling from the action for this calibration. Integrate the shared data once with the induced measure and treat the common gauge freedom and its zero modes consistently. Compute the glued and uncut amplitudes independently. Compare their ratio at zero source and their logarithmic source derivatives for a nonzero probe with the same geometric support on both descriptions. Repeat after a common frame change and under refinement. Advance when the ratio approaches one and the source and frame differences approach zero within controlled errors. A persistent discrepancy reopens the measure, matching conditions and boundary action. [Chandrasekaran, Eqs. (3.60)–(3.66) and Sec. 4](https://arxiv.org/html/2611.34924v1#S3.SS6)
2. 🔴 [Later] **Construct the trace for the physical clock region.** Restore the dynamical scalar clock and the matched curvature terms, including $R(\nabla T)^2$. Derive which boundary data are held fixed, which are integrated, and which transformations are gauge. Compare sewing before constraint reduction with the transported sewing and Jacobian in reduced variables. Recheck one-sheet composition in this coupled model. For the same prepared state and region define $F(n)=\log Z_n-n\log Z_1$ and evaluate $S=-F'(1)$ from a physical density operator or a derived replica family. Determine finite surface terms independently of the sphere response. The identity $F(1)=0$ alone has no sensitivity to a surface insertion proportional to $n-1$. An unresolved surface coefficient or choice of trace leaves the physical entropy undetermined. [Reduced-clock seam](experiments/reduced_clock_ball_seam.py) · [Canonical transfer calculation](experiments/reduced_clock_transfer.py)
3. 🔴 [Later] **Decide the fixed-generalized-volume sphere response.** Derive the generalized volume $W$ from the same action and move the clock-defined boundary with $\delta W=0$. On independently prepared, constraint-satisfying perturbations, report the signed renormalized $\delta S_{\rm total}|_W$, including the state response and counting each local term once. Resolve the $r^2$ term before extracting the $r^4$ coefficient. Use multiple profiles, at least one nonzero geometric $r^4$ signal and the established order of limits. A controlled nonzero residual rejects the tested equilibrium prescription. A vanishing residual within a bound that resolves the signal supports the tested class. Insufficient resolution or an undetermined finite term leaves the question open. Record the microscopic entropy–geometry residual separately under the [Section 3 filter](#entropy-response-filter). [Order of limits](#order-of-limits-for-a-curvature-measurement)

Keep the completed bulk coefficient and flat-sphere calculations as controls. Resume bulk coefficient fits when a specific subtraction uncertainty limits the sphere measurement. The paper's finite-dimensional diamond Hilbert space and horizon trace are results for its own state selection. Establishing analogous results here would require a map of states, observables and boundary conditions between the two constructions. [Chandrasekaran, Sec. 5](https://arxiv.org/html/2611.34924v1#S5)

### Vacuum corner charge and radial composition control

- 🟢 [Done] Calibrated the classical corner charge by rounding the joint in the normal plane. For the Einstein boundary action with coefficient $1/(8\pi G_{\rm N})$, the singular part of the rounded cap's extrinsic curvature is the rate of rotation of its normal with respect to cap arc length. Integrating that part and continuing the normal-plane rotation to an oriented Lorentzian boost $\Gamma$ gives the joint action $\int_\Sigma \sqrt q\,\Gamma/(8\pi G_{\rm N})$. The angle–area symplectic pair is represented by $\sqrt q\,\delta\Gamma/(8\pi G_{\rm N})$, up to an exact variation for the alternative choice of corner polarization. For a matched two-metric, the oriented sum is $\sqrt q\,\delta(\Gamma_R-\Gamma_L)/(8\pi G_{\rm N})$. A common boost is therefore null in this corner sector. For smooth $X=(\nabla T)^2$ with a common limiting value at the cap, the $RX$ term with coefficient $\lambda$ adds $2\lambda\sqrt q$ times $X$ to the boost charge density via the $2\lambda X K$ boundary term in the metric variation at fixed $X$. This only calibrates the local angle term. The scalar variation and coupled sewing measure still require a derivation. [Null-cone comparison, Eqs. (3.63)–(3.66)](https://arxiv.org/html/2611.34924v1#S3.SS6)
- 🟢 [Done] Tested one-sheet amplitude composition of a canonically normalized static linearized Einstein master field in the $\ell=2$ sector. The source $j\,u(1)$ couples to the gauge-invariant master variable with quadrupolar angular dependence. Cut at radius one and fix regularity at zero and Dirichlet data at radius two. Independently assemble the full radial action and the two open interval actions. Integrate the latter using the Gaussian measure $du/\sqrt{2\pi}$ per node and one integral over the common seam variable. For $j=0,0.2$ the maximum absolute log amplitude mismatch was $5.69\times10^{-14}$ and the maximum absolute source-response mismatch was $2.09\times10^{-16}$. Doubling the cells per side from 16 to 128 reduced the error against the continuum seam Green function $31/160$ from $5.51\times10^{-4}$ to $8.65\times10^{-6}$, consistent with second-order convergence. [Reproduction script](experiments/einstein_radial_gluing.py) · [Kodama and Ishibashi, vacuum master equations](https://academic.oup.com/ptp/article/110/4/701/1875052)
- 🟠 [Next] Derive the induced seam measure in metric variables, including the relation between the master source and geometric boundary data, frame matching, the constraint determinant and residual gauge modes. The radial control assumes the canonical reduced measure. Its determinant equality follows from Gaussian composition and provides a reference for testing that independent metric calculation. The full vacuum gate remains open.

### Linearized ADM measure before spherical cutting

- 🟢 [Done] Calibrated the bulk constraint measure in the original canonical metric and momentum components. For a nonzero spatial Fourier mode the linearized lapse and shift impose $C_0=k^2\operatorname{tr}h-k_i k_j h_{ij}$ and $C_i=2k_j\pi^{ij}$, with Fourier phases absorbed into the shift multipliers. Integrating the multipliers with the Fourier delta normalization gives $\delta(C)$. A linear gauge $\chi$ supplies $\delta(\chi)|\det\{\chi,C\}|$. In canonical coordinates $x=(h,\pi)$ the change of variables to $(C,\chi,Px)$, where $P$ projects onto an orthonormal TT phase-space basis, has determinant magnitude $|\det\{\chi,C\}|$ for the checked gauges. The two factors cancel, leaving the canonical measure of two graviton pairs. Numerically the maximum absolute log measure error is $3.56\times10^{-15}$ across three wave vectors and two gauges, including a slice tilted by physical data. A TT source gives the same response on both gauge slices. The zero Fourier mode has rank zero and requires its own boundary or global treatment. [ADM measure check](experiments/einstein_adm_measure.py)

- 🟠 [Next] Extend this calculation to the spherical boundary. Integrations by parts in the lapse and shift constraints change the generator when smearing functions have nonzero boundary values. Derive those surface terms, evaluate the constraint and gauge Jacobians with the same allowed boundary data on each side, and compare the induced seam measure with the radial master-field control. The Fourier calculation fixes the bulk normalization. The boundary charge measure and the source map to the induced two-metric remain open.

### Surface terms of the linearized ADM generators

🟢 [Done] Derived the surface terms before eliminating lapse and shift. On a flat spatial slice, set $C_h=\partial_i\partial_j h_{ij}-\Delta h_{ii}$ and $C^i_\pi=2\partial_j\pi^{ij}$ in the flux sign convention. With outward normal $n$ and $\partial_n=n^i\partial_i$ the Green identities are
$$
\begin{aligned}
\int_D \big[N C_h-h_{ij}(\partial_i\partial_j N-\delta_{ij}\Delta N)\big]\,d^3x
&=\int_{\partial D}\big[Nn_i(\partial_jh_{ij}-\partial_i h_{jj})
-n_i h_{ij}\partial_j N+h_{jj}\partial_n N\big]\,dA,\\
\int_D (W_i C^i_\pi+2\pi^{ij}\partial_j W_i)\,d^3x
&=\int_{\partial D}2W_i n_j\pi^{ij}\,dA.
\end{aligned}
$$

For $N=0$ on the sphere the first flux reduces to $(\partial_n N)\operatorname{tr}_{\Sigma}h$. Multiplying the flux by the Einstein normalization $1/(16\pi G_{\rm N})$ gives $\int_\Sigma (\partial_n N)\delta(dA)/(8\pi G_{\rm N})$, since $\delta(dA)=\tfrac12\operatorname{tr}_{\Sigma}h\,dA$. Thus even lapse smearings vanishing on the seam can carry a boost charge. Pure gauge generators supported away from the seam have zero boundary flux. For a common smooth smearing across an artificial seam, the opposite oriented fluxes cancel when their geometric data agree. The shift tests the normal momentum flux, while a nonzero lapse value also probes first derivatives of the metric.

🟢 [Done] Tested both Green identities on the inner ball, outer shell, and their union using an axisymmetric quadrupole. The one-sided dimensionless lapse and shift fluxes at unit radius are $10.0530964915$ and $5.0265482457$. Both internal sums vanish and the lapse flux agrees with the independent area variation. The polynomial probe is an off-shell test of the identities. [Boundary calculation](experiments/einstein_adm_boundary.py)

🟠 [Next] Construct the spherical constraint and gauge matrices with these surface terms. Retain the nonvanishing boundary charges when defining the proper gauge subgroup and determine the residual mode and seam Jacobians. Compare the induced metric source with the radial master-field source. The boundary identities supply tests for this construction. The induced quantum seam measure remains open.

### Spherical lapse constraint and boundary trace matrix

🟢 [Done] Assembled the quadrupolar lapse matrix on the unit ball with conformal metric probes $h_{ij}=f\delta_{ij}$. Expand both $f$ and $N$ in $r^2P_2(\cos\theta)$ times Legendre polynomials in $2r^2-1$. The bulk matrix represents $\int N(-2\Delta f)\,d^3x$. Its antisymmetric part is exactly the Green flux $2\int_\Sigma(f\partial_n N-N\partial_n f)\,dA$. The code computes the volume and boundary matrices independently.

Let $T$ return the two radial boundary traces $(N(1),N'(1))$. For basis sizes 4, 6, 8, and 10, the boundary matrix has rank two and vanishes on $\ker T$. The restricted bulk constraint matrix has full row rank on $\ker T$, with dimensions 2, 4, 6, and 8 respectively. For this canonical lapse block, its singular vectors give gauge coordinates for the proper momentum shifts. The Faddeev–Popov determinant cancels the corresponding delta-function Jacobian to within $1.1\times10^{-14}$ in log measure. The two lapse traces remain available to probe the seam. This rank counts boundary data in the restricted ansatz. A count of physical gravitational edge modes requires the full gauge and constraint system. [Reproduction script](experiments/einstein_spherical_lapse.py)

🟠 [Next] Include the independent even-parity metric and momentum components and radial and angular shift constraints in the spherical matrix. Use the same angular and radial spaces on each face for the oriented charge match, then determine the induced interface measure and compare the geometric quadrupole source with the master-field source.

### Even-parity quadrupole boundary charge map

🟢 [Done] Extended the spherical calculation to independent even-parity boundary traces of the metric and momentum. On the unit sphere write $h_{rr}=aY$, $h_{rA}=bD_A Y$, and the tangential trace as $2cY$, in a frame with unit tangential normalization at each radius. Include the tangential trace-free component independently. Write the corresponding momentum amplitudes as $p$ and $s$ for the radial and mixed components. In a common radial orientation the four flux coefficients paired with the lapse value, lapse slope, radial shift, and gradient shift are
$$
\frac{4\pi}{5}(2a-12b-2c-2c',\ 2c,\ 2p,\ 12s).
$$
Here $Y=P_2(\cos\theta)$ and $c'$ is the radial derivative. The mixed metric term receives equal contributions from the tangential divergence and from the angular derivative of the lapse in the Green identity. All coefficients use the flux normalization of the preceding ADM calculation.

🟢 [Done] The boundary matrix computed by angular quadrature has rank four, with a five-dimensional kernel on the nine input trace amplitudes. The calculation verifies cancellation for opposite orientations when the four paired charges agree, including a test with different one-sided traces in the kernel of the charge map. Independent jumps in the four charges are detected by the four smearings. The common tangential trace-free metric remains part of induced metric matching even though this charge map is insensitive to it. Charge matching therefore supplies four linear tests alongside continuity of geometric data. [Boundary charge matrix](experiments/einstein_even_boundary.py)

🟠 [Next] Construct the radial bulk matrices for these even-parity components and test the first-class algebra for the zero-trace lapse and shift smearings. Use the charge map as a boundary test and derive the remaining seam Jacobian from the constrained canonical measure. The boundary matrix alone does not determine that Jacobian or the map from the induced metric source to the master variable.

### Even-parity radial constraint algebra

🟢 [Done] Constructed exact polynomial Galerkin matrices on the unit ball for the proper lapse and both even-parity shift components. The tensor basis consists of radial polynomials multiplying $YI$, $Q$, $x(Qx)^T+(Qx)x^T$, and $Yxx^T$, where $Y=x^TQx=r^2P_2$ and $Q=\operatorname{diag}(-1/2,-1/2,1)$. Lapses contain $(1-r^2)^2$ and shifts contain $(1-r^2)$, which kill their boundary fluxes. The rows are the integrated pairings with $\partial_i\partial_j N-\delta_{ij}\Delta N$ and $-(\partial_i W_j+\partial_j W_i)$, respectively. The inverse tensor Gram matrix enters the canonical contraction. The shift gradients are reconstructed exactly in the tensor basis before computing the mixed bracket. Consequently a projection of the gauge variations cannot be responsible for the zero bracket. Same-kind brackets vanish because their rows depend only on the metric or only on its canonical momentum. The test uses exact unit-ball polynomial moments. [Reproduction script](experiments/einstein_even_bulk.py)

🟠 [Next] Retain the charged smearings and construct a common inner-ball and outer-shell discretization. Determine the interface measure with the proper orbits removed on each side and independently compose the sourced amplitude. The proper-constraint algebra supplies a bulk consistency check. The residual boundary measure and geometric source map remain open.

### Charged lapse–shift pairing across the sphere

🟢 [Done] Used common Cartesian polynomial smearings on the inner ball and outer annulus with radii $1$ and $2$. For a shift-generated metric variation $h=\mathcal L_W\delta$, the scalar constraint $C_h$ vanishes identically. The bulk contraction $\int h_{ij}(\partial_i\partial_j N-\delta_{ij}\Delta N)$ must therefore equal minus the oriented lapse flux. The code computes the contraction by exact volume moments and the flux independently by exact surface moments. Subtract the known outer-sphere contribution when comparing the two sides at the seam. [Exact ball and annulus check](experiments/einstein_even_shell.py)

For charged lapse basis $(Y,r^2Y)$ and shift basis $(Qx,Yx)$, the inner contraction divided by $\pi$ is
$$
\begin{pmatrix}
8 &16/5\\
56/5 &-16/5
\end{pmatrix}.
$$
It has rank two and determinant $-1536/25$ in this convention. The charged block on the shell has the opposite oriented cut contribution. Adding lapse smearings with both seam traces zero and shifts with seam value zero leaves the cut contraction zero in every added row and column. This gives a boundary pairing to preserve during reduction. Its determinant depends on the smearing coordinates and on the action normalization. Computing the quantum seam measure still requires the canonical boundary variables and the treatment of diagonal and relative transformations.

🟠 [Next] Build the constrained interface phase space with this pairing and the induced metric matching conditions. Determine the Jacobian for integrating the shared geometric data and test it against the sourced radial composition control.

### Canonical measure of the charged interface block

🟢 [Done] Put the nondegenerate charged quadrupole pairing into geometric coordinates on both faces. In the shift basis $(Qx,Yx)$ the variations of the induced trace amplitude and trace-free Hessian amplitude are the columns of $U=\left(\begin{smallmatrix}-1&2\\1&0\end{smallmatrix}\right)$. If $D$ is the mixed pairing in the preceding section and $a,b$ are lapse and shift coefficients, the block has coordinates $h=Ub$ and $p=U^{-T}D^Ta$. Their oriented symplectic pairing reproduces $a^TDb$. An overall common action factor may be absorbed into $p$.

Impose the two induced metric matching conditions $h_+-h_-=0$ in this block. With opposite symplectic signs on the faces, these commute and generate a common shift of $p_+$ and $p_-$. Fix their average, leaving the common induced metric $h$ and relative momentum $p_+-p_-$ as canonical coordinates. The Faddeev–Popov determinant cancels the coordinate Jacobian exactly, including under a nondiagonal rescaling of the gauge conditions. The result is the canonical Liouville measure in these variables. This calculation fixes the normalization of the isolated charged block under metric matching. It leaves the embedding of the block into the bulk constraint surface and any further junction conditions to the full reduction. [Exact interface reduction](experiments/einstein_interface_measure.py)

🟠 [Next] Construct the projection from constrained ball and annulus data onto these interface variables and the radiative master field. Derive the residual measure after all junction conditions and use the same geometric source in independent glued and uncut amplitudes.

### Intrinsic-curvature source and the static radial response

🟢 [Done] Derived a geometric quadrupole source for a displaced unit sphere. Write the induced metric perturbation as $cY\gamma_{AB}+d(D_AD_BY)^{\rm TF}$ before accounting for a radial displacement $\zeta Y$. Its intrinsic scalar curvature perturbation is $4(c+3d+2\zeta)Y$. Under a spatial coordinate shift with normal and angular amplitudes $w$ and $v$, $(c,d,\zeta)$ change by $(2w-6v,2v,-w)$. The curvature source is invariant when the embedding transforms along with the metric.

For the static scalar-potential vacuum control choose $h_{ij}=-2\Phi\delta_{ij}$ with the relational embedding fixed in this gauge. Normalize the angular source by the harmonic norm so that it couples to the curvature coefficient. At radius one the source $j$ couples as $-8j\,u(1)$ with $u=r\Phi$ in unit radial action normalization. The regular and exterior Dirichlet solutions for the test box are proportional to $r^3$ and $r^{-2}-r^3/32$. Solving the sourced jump equation directly and composing the two interval actions give the same response $62j/5$. The radial lattice test uses the same mapped source against both amplitudes. This is the static potential control. The physical action normalization and the projection onto the dynamical Einstein master variable, including the junction conditions and determinant, remain to be derived. [Geometric source check](experiments/einstein_geometric_quadrupole.py)

### Dynamical master field and the curvature-source contact term

🟢 [Done] For vacuum even-parity perturbations in Regge–Wheeler gauge, take the flat limit of Zerilli–Moncrief reconstruction. In that convention the angular trace amplitude for $\ell=2$ is $K=\partial_r\Psi+3\Psi/r$. At the unit sphere with the embedding held fixed in this gauge the intrinsic-curvature coefficient is $4K$. The reconstruction is dynamical. The test below uses its zero-frequency susceptibility with unit master-action normalization and Dirichlet outer data at radius two. [Martel and Poisson, even-parity master field](https://arxiv.org/abs/gr-qc/0502028)

For $D=\partial_r+3/r$ the curvature susceptibility is $16D_rD_sG(r,s)$, with the derivatives interpreted distributionally. The radial Green function $G=f(r_<)g(r_>)/5$ uses $f=r^3$ and $g=r^{-2}-r^3/32$. Its derivative jump gives a positive $16\delta(r-s)$ contact term in the susceptibility. Smear the source on a symmetric collar of half-width $w$ with normalized weight $\rho_w=3[1-(r-1)^2/w^2]/(4w)$. The contact term contributes $16\int\rho_w^2\,dr=48/(5w)$. The smooth contribution tends to $16(Df)(1)(Dg)(1)/5=78/5$. Quadratures with 16 and 32 nodes agree across five widths, and the contact-subtracted values approach the analytic limit. This subtraction uses a prescribed unit-normalized master action and collar. The physical finite source counterterm depends on matching to the original regulated gravity action. [Reproduction script](experiments/einstein_master_collar.py)

🟠 [Next] Sew the collar-smeared master integral on the two intervals at fixed width with the same geometric source. Match its contact term and normalization in the original ADM variables before taking a sharp-cut limit. A regulator-dependent source contact must be tracked separately from the induced seam determinant.

### Fixed-collar amplitude and ADM radiative normalization

🟢 [Done] Compared the independently assembled full interval and the two Gaussian interval integrals at fixed collar half-width $w=1/8$. Integrate $4\rho_w(\partial_r+3/r)\Psi$ against the same piecewise-linear basis on both sides. The seam integral includes both source terms and the determinant with a single shared $d\Psi/\sqrt{2\pi}$. For 32–256 cells per side the maximum absolute log determinant gap is below $6\times10^{-13}$ and the susceptibility gap is below $1.3\times10^{-11}$. The amplitudes agree at zero and nonzero source. The continuum susceptibility error decreases from $3.39$ to $0.0537$, consistent with second-order convergence. [Fixed-collar composition](experiments/einstein_collar_gluing.py)

🟢 [Done] Matched the bulk master normalization using the radiative part of the quadratic ADM action. In a TT frame, $K_{ij}^{(1)}=\dot h_{ij}^{\rm TT}/2$ and the kinetic term is $(64\pi G_{\rm N})^{-1}\int\dot h_{ij}^{\rm TT}\dot h_{ij}^{\rm TT}\,d^3x$. In the asymptotic radiative region the even-parity shear is $\Psi(D_AD_BY)^{\rm TF}/r$ in the master convention above. For $Y=P_2$ its tensor harmonic norm is $48\pi/5$. The radial action written as $\kappa/2$ times the unit quadratic form therefore has $\kappa=3/(10G_{\rm N})$. In this bulk master prescription the differentiated Green kernel has contact coefficient $16/\kappa$ and the parabolic collar gives $32G_{\rm N}/w$. This fixes the kinetic normalization through the ADM radiative sector. A local source counterterm in the original finite-radius ADM functional requires its own matching. [Martel and Poisson, radiative reconstruction](https://arxiv.org/abs/gr-qc/0502028)

🟠 [Next] Compute the finite-radius ADM reduction with the collar source already coupled to the induced metric. Compare its source-local term and source-free determinant with the two-sided master result. The present amplitude check verifies the normalized radiative Gaussian seam measure. The finite-radius constraint and gauge determinants, including their charged boundary sector, remain open.

### Finite-radius spatial ADM source reduction

🟢 [Done] Kept the collar source coupled to the intrinsic curvature $4K/r^2$ in spatial Regge–Wheeler gauge with the relational embedding fixed in that gauge. For the radial and angular metric amplitudes $(H,K)$, define $\Psi=r[K+(H-rK')/2]/3$. Direct evaluation of the spatial ADM scalar constraint gives $C_h=-12(K-\Psi'-3\Psi/r)/r^2$. The lapse delta integral therefore maps the source to $4\rho_w(\Psi'+3\Psi/r)/r^2$ without generating a quadratic source term in that integration. In flat component coordinates the change $H\mapsto\Psi$ and integration over $K$ against $\delta(C_h)$ give a factor $r/2$ per coordinate sample, prior to multiplier and canonical momentum measure factors. The spatial gauge matrix for the tangential shear and mixed metric conditions is triangular with diagonal entries $2$ and $1$ in the chosen smearing coordinates. Its determinant cancels the gauge-orbit delta Jacobian where both gauge parameters are integrated. Boundary values corresponding to charged transformations must be treated in the junction integral. [Exact spatial ADM reduction](experiments/einstein_adm_collar_constraint.py)

🟢 [Done] Repeated the fixed-width composition with the exact intrinsic source at every collar radius, as distinct from smearing the unit-radius operator with its radial prefactor frozen. The contact term in master variables is $(16/\kappa)\int\rho_w^2/r^4\,dr$ for this source, with leading narrow-collar term $32G_{\rm N}/w$. At $w=1/8$ the log determinant and susceptibility gaps are at most $2.3\times10^{-13}$ and $9.3\times10^{-12}$, respectively. The continuum susceptibility is computed by differentiated Green functions with the same $r^{-2}$ source weight. [Fixed-width composition](experiments/einstein_collar_gluing.py)

🟠 [Next] Integrate the shift constraints, the momentum variables and temporal gauge sector with fixed outer data and explicit charged seam variables. Track the local $r/2$ factor in the canonical measure and derive the finite-radius Hamiltonian on the resulting phase space before comparing its determinant and any additional source-local term with the radiative Gaussian. The lapse and spatial gauge calculation determines the source map and their partial Jacobians. The full ADM sewing measure and independently normalized contact term remain open.

### Static ADM contact normalization and proper phase-space measure

🟢 [Done] Derived the zero-frequency bulk normalization independently of asymptotic radiation. The radial Gauss identity gives $\delta G_{rr}=K'/r-H/r^2-2K/r^2$. On the lapse constraint the spatial trace of $\delta G$ vanishes. Substituting $K=\Psi'+3\Psi/r$ and $H=6\Psi/r-2K+rK'$ yields
$$
r^2(H-K)\delta G_{rr}
=6\big[(\Psi')^2+6\Psi^2/r^2-(\Psi\Psi')'\big].
$$
The quadratic Euclidean ADM spatial action multiplies this contraction by $(4\pi/5)/(32\pi G_{\rm N})$ with the chosen harmonic norm. Thus the finite-radius bulk action has $\kappa=3/(10G_{\rm N})$, agreeing with the radiative normalization. Its principal Green contact contribution for the intrinsic curvature source is $(16/\kappa)\int \rho_w^2/r^4\,dr$, with leading term $32G_{\rm N}/w$. The calculation keeps the total derivative explicit. Cancellation at a smooth artificial seam follows for matching fields and derivatives. Its treatment in the action on independent fluctuating faces belongs to the boundary variational problem. [Static ADM normalization](experiments/einstein_adm_static_contact.py)

🟢 [Done] Integrated the proper shift and lapse constraint delta functions and their canonical gauge conditions in the inner-ball Galerkin model. The time gauge fixes the momentum coordinate conjugate to the lapse constraint. The spatial gauges fix the metric coordinates conjugate to the shifts. The Faddeev–Popov factor cancels the phase-space Jacobian for both tested gauge slices with maximum log error $7.5\times10^{-14}$. The generators are restricted to smearings of zero charge, leaving the charged transformations available for interface matching. This integrates the constrained momentum components. The Gaussian integral over the remaining physical momenta and the ball–annulus boundary determinant still require a two-sided reduction. [ADM phase-space Jacobian](experiments/einstein_adm_phase_measure.py)

🟠 [Next] Derive the two-sided boundary variational problem with the radial total derivative and the ADM boundary action kept together. Integrate the remaining momenta, implement the charged and diagonal seam conditions, and compare the residual determinant and possible finite source-local term at $w=1/8$ with the master calculation.

### Static radial boundary variational problem

🟢 [Done] Kept the total derivative of the constrained static ADM spatial action in the endpoint variation. At an outward-oriented endpoint with trace $h=\Psi$ and radial slope $s=\Psi'$, the bulk variation contributes $\kappa s\,\delta h$, while the total derivative contributes $-\kappa\delta(hs)/2$. A fixed-master-trace variational principle with independently varying slope therefore requires the slope-dependent boundary completion $+\kappa hs/2$ with the same orientation. Intrinsic functionals of the fixed trace remain free under this test. The resulting variation is $\kappa s\,\delta h$. At a shared seam it gives the slope jump with opposite signs on the two faces. The intrinsic collar source adds the same term $-4j\rho_w/r^2$ to both radial fluxes and drops out of their difference at a smooth internal cut. [Endpoint variation and fixed-collar check](experiments/einstein_static_boundary_action.py)

For this fixed-master-trace completion the two finite radial Gaussian integrals at $w=1/8$ reproduce the full determinant and source susceptibility. Across 32 to 256 cells per side the maximum gaps are $5.7\times10^{-13}$ in log determinant and $1.2\times10^{-11}$ in susceptibility. This verifies the fixed-master-trace polarization. The pullback of the geometric ADM boundary action and measure to this polarization still has to be computed, including any trace-local term and the charged degrees of freedom.

🟠 [Next] Pull back the geometric boundary action on the ball and annulus to matched induced metric data. Use the canonical transformation to compare that action and its momentum and boundary determinants with the fixed-master-trace completion. Retain the intrinsic trace terms when testing for a finite source-local difference.

### Reduced change to the induced-trace polarization

🟢 [Done] In the static constrained quadrupole block, write the induced trace amplitude as $K=s+3h/r$ with $h=\Psi$ and $s=\Psi'$. The oriented master flux in the collar is $(\kappa s-B)\delta h$, where $B=4j\rho_w/r^2$. Adding the oriented generating function $-\kappa hK+3\kappa h^2/(2r)+Bh$ turns this flux into $-\kappa h\,\delta K$. It fixes the slope-dependent completion for independently varied traces in this block, up to a function of the fixed geometric data.

Implemented the associated unitary change of boundary polarization on the reduced Gaussian wavefunctions. The real phase kernel in the canonical overlap is normalized by $\sqrt{\kappa}$ in Gaussian measure conventions. In the overlap one face is taken with its adjoint. Integration over the shared $K$ uses $t=\kappa K-B$, whose inverse Jacobian cancels the two prefactors. The shifted Fourier integration introduces no finite $j^2$ term in this reduced overlap. For $w=1/8$, $j=0,0.1$, and 32–256 cells per side, its log amplitude agrees with the master-trace overlap within $2.9\times10^{-14}$, including the Gaussian determinant. [Reduced boundary overlap](experiments/einstein_induced_trace_sewing.py)

🟠 [Next] Match this canonical transformation to the finite-radius ADM action with the full induced metric fixed, including its geometric boundary terms and charged sectors. The unitary overlap is a calculation in the reduced phase space. The Euclidean contour and determinant for the original ADM boundary integral, the remaining bulk physical momentum integral in those variables, and any independent finite source-local term from the geometric boundary action remain open.

### Geometric Dirichlet action in the static spatial sector

🟢 [Done] Expanded the Euclidean Einstein–Gibbons–Hawking–York action for a static product with unit temporal lapse and vanishing shift. The spatial radial lapse is $\sqrt{1+\epsilon H Y}$ and the induced two-metric is $r^2(1+\epsilon K Y)\gamma_{AB}$. The radial Gauss decomposition with the geometric boundary term included leaves the intrinsic scalar curvature and $k^2-k_{AB}k^{AB}$ in the radial integrand. After angular integration the quadratic integrand before the overall Euclidean minus sign is $(H-rK')^2/2+2HK$. Imposing the linear scalar constraint gives the unit master bulk integrand with the previously derived normalization and the oriented endpoint term
$$
\frac{\kappa}{6}\left(\frac{9\Psi^2}{r}-rK^2\right).
$$

The difference from the reduced fixed-$K$ generating function is $(\kappa K-B)\Psi-\kappa rK^2/6$. At fixed $K$, the first term still depends on the unfixed master trace. Thus the geometric spatial action contributes a boundary weight that the previous unitary overlap did not include. On a smooth internal cut with shared $\Psi$, $K$, and collar source, this weight cancels between opposite orientations. With independent one-sided ADM variables its cancellation depends on the seam conditions and integration measure. The calculation uses a static product ansatz and the linear constraint. It does not integrate the temporal lapse perturbation, shift, or charged boundary states. [Symbolic action expansion](experiments/einstein_geometric_boundary_action.py)

🟠 [Next] Derive the restriction of the full ADM boundary variational principle to this interface, including the temporal metric components. Determine which condition or integral enforces the shared master trace when the induced metric is matched. Then include the displayed boundary weight in the determinant and finite-source comparison.

### Static junction from the shared temporal lapse

🟢 [Done] Allowed the common temporal lapse on the internal worldtube to vary in the Hamiltonian boundary action. Its coefficient is the oriented sphere mean-curvature charge, with the area density included and the overall orientation convention shared by both faces. The shift couples to the oriented normal canonical momentum flux. That flux vanishes in the static time-symmetric sector used here. In spatial Regge–Wheeler gauge the mean-curvature perturbation is $K'-H/r=2K/r-6\Psi/r^2$. At equal induced metric the lapse equation sets the jump of this perturbation to zero. It therefore enforces $\Psi_+=\Psi_-$ independently of the radial master boundary prescription. A fixed rather than integrated common internal lapse would leave that equation unavailable. [Static junction calculation](experiments/einstein_lapse_seam.py)

For the $P_2$ lapse amplitude, the charge slope with respect to $\Psi$ has magnitude $3/(5G_{\rm N})$. A flat Fourier multiplier measure in that lapse amplitude gives a raw delta-function Jacobian $5G_{\rm N}/3$. In the conjugate charge-normalized multiplier coordinate its inverse cancels this factor. The source-dependent endpoint weight $(\kappa K-B)(\Psi_+-\Psi_-)$ vanishes on this junction, and the common $K^2$ terms cancel by orientation. There is thus no finite source-local term from these endpoint weights. With the charge-normalized multiplier and canonical master trace measure, the $w=1/8$ Gaussian check agrees with the uncut calculation within $5.7\times10^{-13}$ in log determinant and $1.2\times10^{-11}$ in susceptibility. The calculation identifies the lapse Jacobian required by this comparison. The original ADM multiplier and charged-sector measure, its Euclidean contour, and integration over nonzero shift and physical momenta remain to be matched independently.

### Multiplier contour and canonical interface normalization

🟢 [Done] Tested charge normalization in a finite canonical interface block with one lapse and two shift matching conditions. In local canonical coordinates assume three independent commuting charge differences and their common conjugate gauge directions. With opposite symplectic signs on the faces, the constraints are $A(q_+-q_-)$ and the gauge fixes the average conjugate momentum. The Faddeev–Popov determinant is $|\det A|$, canceling the Jacobian of the charge delta functions. This includes the lapse scale $3/(5G_{\rm N})$ and permits matching nonzero common shift flux. The cancellation is conditional on this canonical embedding of the charges, which has yet to be established for the full spherical ADM phase space.

The real Lorentzian multiplier Fourier integral gives $\delta(C)$. Its representation with Euclidean weight $\exp(-nC)$ uses $n$ on the imaginary axis and measure $dn/(2\pi i)$, oriented as $n=it$ with $t$ increasing. A Gaussian regulator of the real Fourier parameter recovers the delta in distribution. The Euclidean physical momentum contour for a positive reduced kinetic block remains real. Integrating $dp/(2\pi)\exp[-\Delta\tau\,p^2/(2m)+ip\Delta q]$ gives the transfer normalization $\sqrt{m/(2\pi\Delta\tau)}$ and the Gaussian kinetic action. Neither of these two Gaussian checks produces a finite source term without source coupling to the corresponding reduced momentum. [Canonical interface and contour check](experiments/einstein_seam_multiplier.py)

🟠 [Next] Compute the actual dynamical ADM charge Poisson matrix including the boundary embedding, and identify any second-class conditions before using the commuting-block result. Derive the physical momentum Hessian and its source coupling at finite radius in the same regulator. The fixed-$w=1/8$ static amplitude remains the benchmark. The full geometric measure and finite source-local comparison with nonzero dynamical flux remain unresolved.

### Oriented charged algebra and nonzero-flux momentum control

🟢 [Done] Used the charge pairing from the exact ball and annulus calculation to form the antisymmetric matrix of two lapse and two shift generators per face. In the established dimensionless polynomial coordinates its off-diagonal block is $D$. The single-face matrix has rank four. With opposite orientation the diagonal matching combinations commute in the paired block. The relative combinations also commute among themselves, and their bracket with the diagonal combinations is the single-face matrix. Imposing all eight conditions gives a second-class system with density $\sqrt{\det\{C,C\}}=(\det D)^2=2359296/625$ in these coordinates. The relative conditions in this calculation are candidate gauge conditions. Their physical admissibility depends on the full embedding and junction prescription. The code also verifies the spatial embedding compensation of the intrinsic curvature source. It does not include the temporal embedding momentum or derive its brackets. [Charge algebra and momentum control](experiments/einstein_seam_charge_algebra.py)

For a positive reduced momentum Hessian $M$ and an independent flux map $L$, the Gaussian covariance of the flux is $LM^{-1}L^T$. Integrating with fixed nonzero common flux $b$ gives a normalization proportional to $[\det M\,\det(LM^{-1}L^T)]^{-1/2}$ and the weight $\exp[-b^T(LM^{-1}L^T)^{-1}b/2]$. Direct integration verifies both factors in a coupled two-momentum control. A source that depends only on spatial data generates no local source term in this momentum integral with fixed $M$, $L$, and $b$. The actual dynamical ADM matrices and source coupling are needed to apply this result to the sphere. The $w=1/8$ static master comparison was reproduced as a check.

🟠 [Next] Derive the temporal embedding contribution to the seam symplectic potential and the finite-radius dynamical momentum Hessian and flux map. Test the physical junction rank and evaluate the above determinant and any momentum-source term for the same fixed-width collar, comparing both with the master calculation.

### Temporal deformation and a finite-radius TT momentum integral

On the flat time-symmetric reference slice a temporal embedding deformation $fY$ gives $\delta_f q_{AB}=2fY\,k^{(t)}_{AB}=0$. The ADM generator still shifts the momentum by the Hessian-minus-trace tensor $\partial_i\partial_j(fY)-\delta_{ij}\Delta(fY)$, with the overall sign and Einstein coefficient set by the generator convention. In the bulk canonical potential this shift pairs with the spatial embedding deformation $\mathcal L_W\delta$. The pairing is the lapse Green boundary flux derived above. Consequently the charged temporal–spatial block survives even when the temporal deformation of the induced metric vanishes. Reapplying the oriented charge calculation confirms the commuting diagonal conditions and the nondegenerate diagonal–relative bracket in this pulled-back block. It does not determine the independent corner embedding momentum or additional junction constraints. [Oriented charge algebra](experiments/einstein_seam_charge_algebra.py)

🟢 [Done] Integrated a nonzero normal momentum flux with the actual finite-radius ADM kinetic density restricted to two divergence-free, trace-free quadrupole profiles. The profiles are $Q$ and $-11r^2Q+6[x(Qx)^T+(Qx)x^T]-4YI$. The DeWitt trace term vanishes on these profiles. With Gaussian units $32\pi G_{\rm N}\Delta\tau=1$, and flux tested against $Y n$, the exact flux covariances are $32\pi/85$ in the ball and $656\pi/4795$ in the annulus. Fix the common flux to two in these coordinates and use opposite orientations for the outward charges. Direct integration and the conditional Gaussian determinant agree exactly on both sides. An instantaneous collar source coupled only to the spatial metric generates no quadratic source term in this restricted momentum integral at fixed spatial metric and flux. The previously selected collar half-width remains $1/8$. [Finite-radius momentum integral](experiments/einstein_adm_flux_kinetic.py)

🟠 [Next] Derive the independent temporal corner momentum and boundary symplectic potential, and extend the two-profile kinetic calculation to the complete constrained space. Match both independent shift fluxes and project the resulting action and measure onto the dynamical master field. The finite-radius momentum test fixes a nonzero-flux diagnostic. It leaves the full determinant and finite source-local comparison open.

### Boundary time in the orthogonal sector and two shift fluxes

For an orthogonal worldtube with fixed spatial embedding and vanishing boundary shift, write its proper-time lapse as $N_\Sigma\,dt=dT_\Sigma$. The lapse term in the canonical ADM action is $-\int dt\int_\Sigma N_\Sigma\,\mathcal E_\Sigma$, where $\mathcal E_\Sigma$ is the oriented mean-curvature energy density with coefficient $1/(8\pi G_{\rm N})$ in the earlier sign convention. Reparametrizing this term gives $P_T=-\mathcal E_\Sigma$ and the temporal potential $\int_\Sigma P_T\,\delta T_\Sigma$, with symplectic contribution $\int_\Sigma\delta P_T\wedge\delta T_\Sigma$. This derivation holds in the orthogonal sector and with a fixed subtraction for the energy. Angle-dependent time changes that tilt the worldtube require the normal-frame and shift terms as well. With matched spatial metric the unit-sphere quadrupole energy jump is proportional to the master trace jump with magnitude $3/(5G_{\rm N})$ per unit master trace. This agrees with the static lapse calculation.

🟢 [Done] Extended the finite-radius ADM kinetic integral to three polynomial TT profiles and both independent shift fluxes, tested against $Y n$ and $D_A Y$. Both fluxes are fixed to nonzero common values $(2,-3)$ in the normalized coordinates, with opposite outward signs. The flux map has rank two and one physical momentum is integrated on each side. Direct elimination of two coefficients gives the same determinant and exponent as the conditional Gaussian formula exactly. The determinants of the two-flux covariances are $192\pi^2/425$ and $29076672\pi^2/1928906225$ for the ball and annulus in Gaussian units $32\pi G_{\rm N}\Delta\tau=1$. At fixed spatial data the instantaneous intrinsic collar source has no linear momentum coupling in this test. Thus this momentum integration yields no source-local quadratic term. The specified collar half-width is $1/8$. [Two-flux calculation](experiments/einstein_adm_two_flux.py)

🟠 [Next] Derive the tilted worldtube symplectic potential from the original joint action, then compute the canonical map from the full constrained ADM kinetic block with both fluxes to the master momentum. The polynomial determinant tests the actual ADM kinetic density on a restricted subspace. It has yet to be compared with a master determinant on the same constrained space.

### Master momentum and the tilted corner pair

🟢 [Done] Pulled back the ADM bulk symplectic potential to the scalar-constraint surface in spatial Regge–Wheeler gauge. Let $aY$ and $bD_A Y$ be the radial and mixed momentum amplitudes, and let $2cY$ be the tangential trace. In the shared radial orientation, omitting the common harmonic norm, the coefficient of $\delta\Psi$ in the bulk is
$$
P_\Psi=(r^3a)''-[r^2(a+2c)]'+r(-3a+6c).
$$
The radial momentum constraint is $a'+(2a-2c-6b)/r=0$. With this constraint the endpoint potential is
$$
r^3a\,\delta K-r^2(3a+6b)\,\delta\Psi .
$$
Both nonzero shift fluxes therefore enter the symplectic transformation. The terms cancel at a smooth seam with common $K,\Psi,a,b$ after reversing the orientation. Exact integration by parts checks the bulk coefficient and both endpoint terms. [Master symplectic pullback](experiments/einstein_master_symplectic.py)

For a tilted joint, the Einstein–GHY normal-plane cap contributes the oriented boost-angle joint term $\int_\Sigma\sqrt q\,\eta/(8\pi G_{\rm N})$ as in the vacuum corner calibration. Its variation exchanges the angle and area polarizations, and the corner two-form is $\int_\Sigma\delta\sqrt q\wedge\delta\eta/(8\pi G_{\rm N})$ in the angle polarization. This supplies the local tilted corner pair. The tangential embedding and time-dependent normal frame still have to be combined with the radial endpoint potential to obtain the full boundary phase space.

The $w=1/8$ intrinsic collar prescription remains fixed. The two-flux kinetic calculation still reproduces the finite-dimensional ADM determinants. The symplectic pullback gives a momentum map to use for a comparison. It does not yet establish its invertibility modulo gauge with the full junction constraints or transform the ADM kinetic Hessian. Consequently the dynamical boundary determinant and finite source-local comparison remain open. [Two-flux kinetic control](experiments/einstein_adm_two_flux.py)

🟠 [Next] Solve the angular momentum constraint with the displayed momentum map, identify its kernel at fixed flux, and transform the ADM kinetic Hessian with the corner pair retained. Compare the resulting measure and collar source to the dynamical master action.

### Fixed-flux inverse of the even-parity momentum map

🟢 [Done] Solved both linear momentum constraints at finite radius. In the earlier amplitudes the radial and angular equations give $b=(ra'+2a-2c)/6$ and $d=(rb'+3b+c)/2$, where $d$ multiplies the trace-free sphere Hessian. Set $u=a+2b$. Then the inverse map for a specified $P_\Psi$ is
$$
b=\frac{ru'+u-P_\Psi/(3r)}4,\qquad
a=u-2b,\qquad
c=\frac{ra'+2a-6b}{2}.
$$
A lapse shift changes $u$ by $4N/r^2$ and leaves $P_\Psi$ invariant. Two preimages with the same $P_\Psi$ therefore differ by the lapse with $N=r^2\Delta u/4$. At each positive-radius endpoint the matrix from $(N,N')$ to the two flux shifts $(\Delta a,\Delta b)$ has determinant $4/r^3$. Fixed fluxes force both lapse traces to vanish. Conversely the prescribed fluxes fix $u,u'$ at the endpoints for a given master momentum. Smooth interpolation of those traces establishes invertibility modulo the proper lapse on an annulus. Extension to the centre requires the usual regular Cartesian class. These identities hold for arbitrary prescribed flux values, including nonzero ones. [Exact momentum map](experiments/einstein_master_momentum_kernel.py)

The intrinsic source prescription retains collar half-width $1/8$. The momentum map controls the bulk gauge kernel and the positive-radius flux traces. The tilted angle–area pair still enters the interface symplectic potential. The map alone does not fix its integration measure or the quadratic Hamiltonian after gauge fixing.

🟠 [Next] Substitute the inverse into the ADM kinetic action and retain its boundary terms. Include the tilted corner pair and the joint constraints before integrating the shared boundary data. Compare the resulting dynamical determinant and any finite source-local term with a master calculation at the same collar width.

### ADM kinetic pullback at nonzero fixed flux

🟢 [Done] Substituted the exact fixed-flux inverse into the ADM DeWitt kinetic density. After angular integration and omission of the common harmonic norm, the result is $P_\Psi^2/12+\partial_r F$, with endpoint value
$$
F=\frac{r^3}{4}(a^2+12ab+12b^2).
$$
The endpoint depends only on the two prescribed fluxes. It cancels on oppositely oriented faces with common $a,b$, including nonzero values. Restoring the harmonic norm $4\pi/5$ in the canonical master momentum gives the bulk Hamiltonian coefficient $1/(2\kappa)$ with $\kappa=3/(10G_{\rm N})$, in agreement with the independently obtained gradient term. The reduced bulk momentum integral thus has the usual master Gaussian determinant and introduces no source-local term for an instantaneous spatial curvature source. The half-width is kept at $1/8$. [Exact kinetic pullback](experiments/einstein_adm_kinetic_pullback.py)

🟢 [Done] Checked regular Cartesian representatives for centre behaviours $P_\Psi=r^3,r^5,r^7$ using $u=0$ near the origin. Their Cartesian tensor components are polynomials and the kinetic endpoint term vanishes there. The inverse is linear, and higher even radial powers preserve these properties. A smooth adjustment of $u$ away from the origin sets the two outer flux traces without changing $P_\Psi$.

🟠 [Next] Combine the reduced bulk Liouville measure with the tilted corner pair and the actual geometric junction conditions. The fixed-flux energy cancellation and the bulk determinant comparison leave the charged corner determinant and any source term introduced by its measure or action unresolved.

### Smooth shared-frame corner integral

🟢 [Done] Tested a smooth artificial seam in the fixed-flux quadrupole sector at collar half-width $1/8$. Use the area charge $p$ in canonical units and the boost $\eta$ with a common normal-frame sign on the two faces. With opposite face symplectic signs, the differences $p_--p_+$ and $\eta_--\eta_+$ commute in the isolated doubled corner block. For this reduction use the geometric area determined by the shared induced metric as the common area slice, and fix the common frame. The determinant of the brackets with those slices and the change of variables to differences and averages have equal absolute value one. The common area is specified once. The oriented $\int p\eta$ terms cancel on this smooth junction, as does the kinetic endpoint polynomial for common nonzero flux amplitudes $(a,b)=(2,-3)$. No source-local term arises from these two factors. [Smooth corner integral](experiments/einstein_smooth_corner_sewing.py)

With this unit corner factor the independently assembled static reduced Gaussian amplitudes at $w=1/8$ agree with the uncut master integral. For 32–256 cells per side the largest log determinant and susceptibility differences are $5.7\times10^{-13}$ and $1.2\times10^{-11}$. This result uses a specified smooth frame identification and the isolated corner bracket at fixed geometric trace. It does not establish that the geometric ADM measure induces this corner factor when the trace, temporal embedding and charged seam variables all fluctuate together. Nor does it integrate an independent relative boost at a physical cut.

🟠 [Next] Derive the joint constraint and gauge matrix with the shared geometric trace and temporal embedding retained as integration variables, including their mixed brackets with the corner pair. Test whether the unit determinant of the isolated block survives this coupled reduction before claiming the complete ADM sewing measure.

### Coupled geometric trace, boundary time and boost

🟢 [Done] Computed the mixed brackets in the linear boundary model from the derived area and energy. Write $A_c(K)=K/(10G_{\rm N})$ and $E(K,\Psi)=(4K-6\Psi)/(10G_{\rm N})$ for the projected unit-sphere quantities. In the extended canonical coordinates the conditions are $\chi_T=p_T+E$ and $\chi_\eta=p_\eta-A_c$. They commute in this model, but their brackets with spatial momenta are $-\partial E$ and $+\partial A_c$. The canonical transformation replaces the two frame momenta by $\chi_T,\chi_\eta$ and shifts the geometric momenta by $T\partial E-\eta\partial A_c$. This preserves the Poisson matrix and has unit determinant. On the smooth seam the opposite frames cancel the common oriented boundary action. The difference and average constraints in the dressed frame block give a unit determinant ratio, leaving the geometric variables for the collar integral. [Coupled corner calculation](experiments/einstein_coupled_corner.py)

At half-width $1/8$ with common nonzero flux amplitudes $(2,-3)$ the known flux and corner factors contribute no additional source term. With the specified smooth frame sewing the reduced Gaussian and uncut master calculation agree within $5.7\times10^{-13}$ in log determinant and $1.2\times10^{-11}$ in susceptibility. These bounds are for the linear boundary model with the displayed potentials and the static radial Gaussian. The remaining geometric ADM test must derive any tilted tangential embedding terms and charge contributions omitted by that boundary model, and evaluate the dynamical transfer kernel with the same conditions. A physical cut allowing an independent relative frame requires its own trace.

### Tangential embedding and nonzero-frequency collar transfer

For the tangential embedding $X^A$ the ADM shift boundary term pairs its velocity with the tangential momentum flux. In an orthonormal normal frame $(u,s)$ use the sign convention $\omega_A=s\cdot\nabla_Au$ and the associated oriented density $\sqrt q\,\omega_A/(8\pi G_{\rm N})$. On boosting both normals by $\eta$, differentiating $u'=\cosh\eta\,u+\sinh\eta\,s$ gives $\omega'_A=\omega_A+\partial_A\eta$. Thus the tangential embedding potential uses the momentum density in the worldtube frame, including the contribution proportional to $\sqrt q\,\partial_A\eta\,\delta X^A$. A smooth shared embedding, induced metric and normal frame cancel this oriented term across the two faces. The unboosted kinetic endpoint still cancels at common nonzero flux amplitudes $(2,-3)$. This derives the tangential term in the chosen frame convention. The full coupled constraint determinant has yet to be evaluated with independent time-dependent frame and embedding fluctuations. [Booth and Mann, nonorthogonal gravitational boundaries](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.59.064021)

🟢 [Done] Constructed the reduced Euclidean master transfer action with periodic time, a time-dependent curvature source, and intrinsic half-width $1/8$. A nearest-time-link kinetic term gives eigenvalues $4\sin^2(\pi k/N_t)/\Delta\tau^2$. Each interface time link receives one half of its spatial quadrature weight from each side. The full determinant and source quadratic form were computed independently of the products of inner and outer Gaussian kernels and the shared trace integral. At 32–128 cells per side and 8–32 time slices the maximum log amplitude difference was $2.9\times10^{-14}$. The maximum frequency-resolved susceptibility difference was $1.1\times10^{-13}$. There is no extra source term in this reduced smooth-seam composition. [Time-dependent collar transfer](experiments/einstein_dynamic_collar_sewing.py)

🟠 [Next] Insert the tangential embedding potential into the regulated ADM boundary phase space before fixing the shared frame. Compute its mixed constraints and determinant with the boost and time embeddings, and compare the resulting unreduced transfer integral with the master benchmark. The time-dependent calculation currently uses the reduced master measure. The dynamical ADM determinant and independent finite source-local comparison remain open.

### Mixed tilted-frame constraint integral

🟢 [Done] Included the tangential embedding $X$ along $D^AY$ in the linear canonical boundary model. With $\eta$ the boost amplitude, the tangential charge is $J_0+\beta\eta$ with $\beta=6\lVert Y\rVert^2/(8\pi G_{\rm N})=3/(5G_{\rm N})$. The single-face constraints are $p_T+E$, $p_X-J_0-\beta\eta$, and $p_\eta-A_c$. Their bracket matrix has rank two from $\{\chi_X,\chi_\eta\}=-\beta$. In the doubled model the diagonal differences commute and their brackets with relative combinations retain the single-face block. With the geometric variables held as parameters during the frame integration, impose both momentum definitions, identify the three embedding and boost coordinates, and fix their three averages. The full conditional delta-coordinate matrix has absolute determinant one, and the corresponding second-class bracket matrix has determinant one. Equivalently, the diagonal charge and average-frame FP block is the identity. The affine background charges may be nonzero. [Mixed tilted-frame calculation](experiments/einstein_tangential_seam.py)

With smooth shared frames and common nonzero fluxes, the oriented phase terms cancel and the conditional frame factor has no source dependence. Reproduced the independent cut and uncut reduced transfer integrals at half-width $1/8$. The log amplitude and frequency-resolved susceptibility differences were at most $2.9\times10^{-14}$ and $1.1\times10^{-13}$. This comparison attaches the conditional factor to the reduced master integral. It leaves the integration of the complete dynamical ADM action and any additional mixed terms from a fluctuating tilted embedding to an independent derivation.

🟠 [Next] Construct the regulated two-face phase-space integral directly from the geometric ADM boundary action, including the spatial momenta and time-link terms before integration. Compare its determinant and source-local kernel without using the reduced master Gaussian as input.

### Time-domain constrained ADM phase-space transfer

🟢 [Done] Assembled both interval integrals and the uncut interval directly in discrete time from the derived constrained ADM symplectic and Hamiltonian terms. The integration variables are the reconstructed spatial metric coordinate and its canonical physical momentum. Each real momentum has quadratic coefficient $\Delta\tau/(\kappa\,\Delta r\,w_i)$ and the imaginary canonical coupling $-ip_i(\Psi_{i,t+1}-\Psi_{i,t})$ in the Euclidean action. The cell weight $w_i$ is halved on each face. Integrate each momentum with its normalized Gaussian phase-space measure and integrate the shared trace once. The source is the same intrinsic collar of half-width $1/8$ and has nonzero time frequencies. Retain the oriented kinetic action of the common nonzero fluxes $(2,-3)$ on the two faces. Its contributions cancel. [Time-domain phase-space implementation](experiments/einstein_phase_transfer.py)

The phase-space block is assembled without the frequency-space transfer kernel and integrated by complex Gaussian elimination. The log determinant difference between glued and uncut phase-space calculations is at most $2.1\times10^{-11}$, and the difference of source quadratic forms is at most $1.2\times10^{-13}$ across three grids. The independent frequency-domain master calculation agrees within the test tolerance $10^{-9}$ for both the log amplitude and source quadratic form. This time-domain check includes the regulated collar contact response. No extra finite source-local term is required in the constrained phase-space calculation.

🟠 [Next] Repeat the time-link calculation with the unconstrained ADM metric tensor and its conjugate momentum, multiplier and gauge determinant blocks, and charged boundary embedding variables in one finite regulator. The present phase-space calculation starts after the analytic solution of the bulk constraints and uses the canonical physical measure. The joint ADM measure before that solution, including the independent coupled boundary integral, remains to be compared.

### Time-link integration before the proper ADM constraints are solved

🟢 [Done] Assembled a time-domain bordered Gaussian on the original even-parity ADM metric and momentum tensor coefficients on the ball. The proper lapse and both shift rows are included as Fourier multipliers at every time slice, together with spatial and temporal gauge rows and the Faddeev–Popov factor. The momentum block uses the finite-radius DeWitt tensor pairing. Its canonical time-link is retained before the constraint integration. The source is the induced intrinsic curvature integrated over the inner half of the collar of half-width $1/8$, with a nonconstant time profile. A positive auxiliary quadratic term makes this a convergent measure control on the truncated tensor space. In particular the spatial Hessian in this implementation is auxiliary.

Compared the bordered determinant and source response to an independent direct projection onto the proper constraint and gauge slice, with the same auxiliary action. For 3, 5, and 8 time slices the maximum discrepancies are $5.4\times10^{-15}$ in log determinant and $4.4\times10^{-14}$ in the source quadratic form. Thus proper constraint integration on this regulator contributes no additional source quadratic term beyond the projected action. [ADM time-link constraint integral](experiments/einstein_adm_time_constraints.py)

🟠 [Next] Assemble the geometric spatial Hessian and a constraint-compatible annulus basis on the same regulator, then include the nonzero two-flux conditions and charged embedding variables simultaneously with the multiplier and time-link matrix. The present calculation verifies the proper bulk delta and gauge determinant mechanism with a collar source. The full two-sided ADM amplitude and independent master determinant and finite-source comparison remain open.

### Physical spatial Hessian on the ball and annulus

🟢 [Done] Replaced the auxiliary spatial Hessian in the action comparison by the finite-radius Einstein–GHY quadratic form. Use a common polynomial Galerkin regulator $r^3(1-r^2/4)(r^2/4)^n$, restricted to the ball and annulus, with the same radial quadrature on each. Assemble the geometric Hessian independently from $(H-rK')^2/2+2HK$ after solving the linear lapse constraint. Retain the geometric endpoint term separately and check its value against the master Hessian on each side. Shared traces cancel the internal endpoint contribution by orientation. The external endpoint term is removed for comparison with the selected master Dirichlet completion. This external choice is explicit in the code.

For the intrinsic curvature source of half-width $1/8$, sum the two one-sided collar integrals and compare with the full interval source. Add the constrained bulk momentum term in the same regulator and compare the static and two nonzero time modes of an eight-slice time lattice. Across basis sizes three to five the maximum log determinant and susceptibility differences are $1.8\times10^{-10}$ and $7.5\times10^{-9}$. No additional finite source-local term is needed in this constrained action comparison. Its shared global basis tests the physical Hessian on the two regions. It is not an independent integration over separate geometric boundary traces. [Geometric ball and annulus Hessians](experiments/einstein_geometric_shell_transfer.py)

🟠 [Next] Use independent one-sided degrees of freedom in the same polynomial regulator, with the admissible annular multiplier and gauge subspaces. Include both fixed nonzero fluxes and the fluctuating embedding in the bordered time-link integral before the scalar constraint is solved. The earlier multiplier control still uses an auxiliary spatial Hessian. The full gauge-fixed ADM determinant and finite source-local comparison with fluctuating interface data remain open.

### Independent one-sided geometric Hessian sewing

🟢 [Done] Replaced the shared global polynomial trial space by independent ball and annulus polynomial coefficients. The ball functions are regular at the centre and the annulus functions vanish at the outer boundary. Only the master trace is shared at the interface, and the radial slopes can fluctuate independently. On each side assemble the physical constrained Einstein–GHY Hessian separately and add its oriented fixed-master-trace completion. Integrate each set of interior coefficients and then integrate the common trace once. The comparison calculation assembles the uncut weak master action in the same continuous, piecewise-polynomial space and integrates all coefficients at once. [Independent one-sided sewing](experiments/einstein_independent_shell_sewing.py)

At half-width $1/8$, for three Galerkin orders and static plus two nonzero time modes, the maximum gaps are $7.0\times10^{-13}$ in log determinant and $2.4\times10^{-11}$ in curvature susceptibility. These checks constrain any additional source term in this regulated reduced integral. Common nonzero fluxes are compatible with the reduced calculation through the previously derived cancellation of the oriented kinetic endpoint. The numerical integral uses the fixed-master-trace completion and the canonical reduced measure.

🟠 [Next] Use the independent one-sided trial spaces for the geometric ADM constraint and gauge matrices before imposing the master trace. In particular the numerical equality here does not integrate the tilted embedding and multiplier blocks together with the physical Hessian. The complete geometric boundary determinant and finite source-local comparison remain open.

### Geometric junction with independent master traces

🟢 [Done] Gave the inner ball and annulus independent boundary values of both the master trace and induced metric amplitude $K$. In the bordered integral impose $\Delta K=0$ and the vanishing temporal-lapse charge jump $\Delta E=(4\Delta K-6\Delta\Psi)/(10G_{\rm N})=0$. These equations imply master trace continuity, with derivative continuity following from continuity of $K$. Neither master trace is identified before the constraints are inserted. The logarithmic determinant uses the absolute real bordered determinant, equivalent to the Fourier multiplier determinant in magnitude. Its trace-coordinate normalization explicitly includes the Jacobian $|\partial(\Delta K,\Delta E)/\partial(\Delta\Psi,\Delta K)|=3/(5G_{\rm N})$. [Geometric junction integral](experiments/einstein_geometric_junction.py)

At half-width $1/8$ and three frequencies the reduced geometric calculation agrees with the independently assembled master reference on the same value-and-derivative matching space. Over three basis sizes the maximum log determinant and susceptibility gaps are $1.3\times10^{-11}$ and $3.8\times10^{-11}$. No extra finite source term is needed in this reduced comparison. This reference has stronger discrete trace regularity than the earlier value-only weak form. The comparison uses the analytically reduced bulk Hessian, an explicit trace normalization, and a chosen endpoint completion. The independent multiplier normalization, the tilted embedding, and integration of nonzero fluxes in the same unreduced ADM matrix remain open.

### Lapse normalization from the ADM endpoint potential

🟢 [Done] Derived the conditional junction normalization from the constrained ADM endpoint symplectic potential. At the unit sphere it is $I_Y[a\,\delta K-(3a+6b)\delta\Psi]$, with $I_Y=4\pi/5$. In coordinates $(\Psi,K,a,b)$ its flux-to-canonical-momentum matrix is $M=I_Y\left(\begin{smallmatrix}-3&-6\\1&0\end{smallmatrix}\right)$. The charge map $L$ sends $(\Psi,K)$ to $(K,E)$ and has absolute determinant $3/(5G_{\rm N})$.

For two oppositely oriented faces, the differences of $(K,E)$ commute in this block. Use fixed common flux coordinates as complementary conditions. The bracket determinant is $|\det L/\det M|$. Changing from two face coordinate systems to the charge differences, common flux, shared metric and relative flux contributes $1/|\det L|$. The two Liouville densities contribute $|\det M|^2$, and converting the remaining relative flux to canonical units contributes $1/|\det M|$. Their product is one. This derives the charge-coordinate compensation from the reduced endpoint form for this conditional prescription. It works at the nonzero common values $(2,-3)$. Whether these complementary conditions implement the desired physical flux projection in the full ADM phase space is a separate question. [Exact endpoint bracket](experiments/einstein_junction_adm_fp.py)

Reproduced the tilted frame bracket check and the half-width-$1/8$ two-sided trace comparison. The maximum log determinant and susceptibility gaps were $1.3\times10^{-11}$ and $3.8\times10^{-11}$. The exact endpoint factor is source independent and the reduced comparison requires no finite source-local term. These checks evaluate the endpoint and embedding blocks separately. They do not derive the full mixed Poisson matrix with bulk lapse, shift, geometric flux projection and fluctuating embedding on the same time lattice.

### Joint endpoint and tilted-frame Poisson matrix

🟢 [Done] Combined the known constrained ADM endpoint potential and tilted-frame charge definitions in a single doubled symplectic matrix. Include the two geometric charge differences, two common flux conditions, six frame momentum definitions, three shared-frame conditions and three average-frame conditions. The mixed bracket between the frame definitions and the common flux has rank two. The full sixteen-condition matrix has rank sixteen. Its second-class density in the stated coordinates is $5/(32\pi^2G_{\rm N})$. This is the absolute coordinate Jacobian when the retained variables are the shared $(\Psi,K)$ and the relative canonical momenta. Their Dirac bracket is canonical. The ratio is therefore exactly one even with the mixed entries and common flux values $(2,-3)$. [Joint Poisson matrix](experiments/einstein_joint_boundary_matrix.py)

The linear constraints are source independent, so the resulting determinant contributes no finite source-local quadratic term in the conditional boundary model. Reproduced the independent time-domain reduced phase-space and master comparison at half-width $1/8$. This is a benchmark for the bulk transfer. The joint matrix derives from the endpoint potential after solving the linear bulk constraints and has no time-link coupling to independent ADM tensor coefficients. A single unreduced time-lattice integral with the geometric spatial Hessian and these boundary data has yet to be assembled. Only that comparison can determine whether additional mixed bulk-boundary terms modify the full determinant or finite source response.

### Poisson brackets pulled back to unreduced ADM tensor coefficients

🟢 [Done] In the exact polynomial ball regulator, evaluated the fixed relational sphere curvature trace $c+3d$, the Regge–Wheeler master trace reconstructed from the original metric tensor, and both momentum flux amplitudes directly on the tensor basis. The spatial gauge conversion includes the derivative of the tangential shear in the radial displacement. The Poisson matrix is formed with the inverse bulk tensor Gram matrix, so the trace brackets are computed from the same canonical fields as the bulk constraint rows. For two basis orders the proper shift brackets with the metric traces and the proper lapse brackets with the momentum fluxes vanish exactly. The trace–flux matrix is nondegenerate and changes with the polynomial order. A nonzero affine flux value does not change these linear brackets. [Exact tensor bracket calculation](experiments/einstein_adm_trace_brackets.py)

This trace matrix differs from assigning an independent continuum endpoint symplectic block to the original tensor coefficients. A joint regulator must account for the trace map, constraint measure and independent corner variables without counting the same boundary mode twice. The calculation leaves the collar prescription at half-width $1/8$. It addresses the equal-time brackets on the ball and does not compute a source response or a time-domain sewn determinant.

🟠 [Next] Construct the counterpart trace map on the annular regulator. Compare the two oriented trace brackets before imposing charge matching, and derive any embedding extension required for a first-class diagonal action. Then build the bordered time-link integral with those actual trace rows and the geometric ADM Hessian. The full determinant and finite-source comparison remain open.

### Oriented trace brackets in a common ball and annulus regulator

🟢 [Done] Used identical Cartesian polynomial tensor spaces on the ball and annulus, with separate exact volume Gram matrices. The proper annular lapse has a double zero at both radii and the proper shifts have a single zero there. In each region the tested proper shifts commute with the geometric traces and the proper lapse commutes with the two momentum flux traces. For the doubled trace phase space with opposite orientation, the bracket between geometric jumps and flux jumps is $B_{\rm ball}-B_{\rm annulus}$, where each $B$ is obtained from the inverse bulk Gram matrix. It does not vanish. At orders two and three it has rank two, and the four raw jump conditions form a second-class system. Its density is $|\det(B_{\rm ball}-B_{\rm annulus})|$, equal to $68.10133$ and $94.69298$ in the tested conventions. An affine shift to a nonzero common flux leaves these brackets unchanged. The density belongs to the four jump conditions. Further constraints fixing the common flux and embedding can alter the reduced system. [Exact annular bracket calculation](experiments/einstein_annular_trace_brackets.py)

The unit factor of the isolated endpoint model therefore cannot be used for these raw tensor traces by orientation alone. Keep the collar half-width at $1/8$. The two-sided time integral with the physical ADM Hessian, both nonzero fluxes and the tilted embedding still needs a joint constraint measure. The equal-time calculation neither supplies its full determinant nor resolves a finite source-local term.

🟠 [Next] Derive the geometric embedding extension of the raw second-class junction, or demonstrate its equivalence to direct Dirac reduction with the same physical boundary conditions. Use the resulting bracket density and Jacobian in the bordered time-lattice integral and compare its finite source response to the master regulator.

### Direct Dirac reduction of the tensor trace junction

🟢 [Done] Reduced the four raw jump conditions in the doubled trace block using their exact second-class matrix. The induced bracket of the common geometric traces and fluxes agrees exactly with the inverse of the oriented symplectic form pulled back to the matching surface. The Liouville density on this common block is $0.413159395$ and $0.169181635$ at the two tested polynomial orders, in the declared trace coordinates. These are continuous-coordinate densities and depend on the regulator and coordinate normalization. [Direct trace reduction](experiments/einstein_trace_dirac_sewing.py)

🟢 [Done] Verified a constant-bracket conversion with auxiliary variables of opposite Poisson matrix. The converted jump constraints commute, and the gauge fixing that sets the auxiliary variables to zero recovers the direct Dirac density exactly after including the auxiliary Liouville measure. This is an algebraic equivalence. Identifying those auxiliary variables with the geometric embedding requires deriving their symplectic form and Hamiltonian from the action.

The shared metric traces and fluxes retain a nondegenerate mixed bracket. Prescribing both common fluxes $(2,-3)$ therefore selects a momentum-polarized slice of this block, not a symplectic subspace on which the preceding common density can be applied again. The corresponding boundary state or projector and its normalization must be carried into the time links. The half-width remains $1/8$.

🟠 [Next] Construct the fixed-flux boundary state in the joint tensor time-link integral and test the geometric embedding against the auxiliary conversion. The equal-time reduction supplies a determinant control. The full dynamical determinant and finite collar source comparison remain open.

### Flux eigenstate normalization for the boundary time links

🟢 [Done] In the directly reduced trace block write $\{q,f\}=B$, where $q$ denotes the two common metric traces and $f$ the two common momentum fluxes. The canonical momentum is $p=B^{-T}f$. A generalized eigenstate normalized to $\delta^2(f-f')$ has wavefunction $\sqrt{|\det B|^{-1}}\exp(i p\cdot q)/(2\pi)$ in units $\hbar=1$. A unit-normalized Gaussian packet in the two flux labels has the same norm in the canonically normalized momentum basis. For $f=(2,-3)$, the Jacobians $dp/df$ in absolute determinant are $0.413159395$ and $0.169181635$ at the two tested orders. The exact momentum phase telescopes on a closed chain with fixed $f$. That phase produces no source-local term by itself. A state inserted once in a trace and a projection at every link define distinct dynamical calculations unless the transfer preserves the flux sector. [Flux state calculation](experiments/einstein_fixed_flux_state.py)

The algebraic auxiliary conversion preserves the direct Dirac density with its own Liouville factor. A geometric derivation of that auxiliary measure and the associated time-link Hamiltonian is still required. The collar width stays fixed at $1/8$. This calculation determines the boundary state normalization and canonical link phase on the equal-time reduced block. It has yet to insert the state in the unreduced ADM integral or compute the geometric embedding determinant and full finite source kernel with this state.

### Flux conservation test for the fixed-width collar source

🟢 [Done] Evaluated the Poisson bracket of the common shift fluxes with the intrinsic curvature collar insertion on the original two-sided tensor coordinates, after direct Dirac reduction of the four raw junction jumps. Integrate the ball and annulus source over $[7/8,1]$ and $[1,9/8]$ with the normalized parabolic weight at half-width $1/8$. The jump matrix and the source row are formed from independent volume Gram matrices and tensor evaluations. The two flux brackets in the declared coordinate units are $(1.44686207,0.282104301)$ and $(1.43549065,0.212701467)$ at the two polynomial orders. Thus the source part of the raw trace transfer changes both fluxes, independently of their affine reference values $(2,-3)$. [Exact collar source bracket](experiments/einstein_flux_source_bracket.py)

For a transfer with arbitrary time-dependent source amplitude, preservation at all amplitudes would require the bracket with the source itself to vanish. This fails in the raw Dirac regulator. An endpoint amplitude between flux packets and a repeatedly projected transfer therefore cannot be identified on the basis of fixed-flux phase cancellation. The computation uses fixed collar embeddings in the raw trace model. A fully dressed source and the embedding-corrected junction bracket still need to be evaluated before extending this conclusion to the geometric ADM transfer.

🟠 [Next] Insert the normalized $(2,-3)$ packet as an endpoint preparation and the same packet in the master comparison. Derive the embedding-corrected collar observable and its brackets before testing repeated flux projection as a distinct observable. The joint time-link determinant and finite source-local comparison remain open.

### Endpoint flux packets on an open time lattice

🟢 [Done] Inserted two unit-normalized flux packets centered at $(2,-3)$ with standard deviation $0.2$ in the flux probability density, one at each temporal endpoint. The shared trace coordinates use the two directly computed Dirac brackets. The interior link momenta are integrated independently. The flux-to-canonical Jacobian appears on every link, and the packet Fourier transforms include the endpoint normalization and phases. Compared the full phase-space Gaussian to a separately assembled configuration Gaussian for an auxiliary positive trace Hamiltonian. On eight links the log determinant differences are below $1.5\times10^{-14}$ at both polynomial orders. Source-free and sourced amplitudes agree within $10^{-10}$. The source control uses the unit integral of the fixed-width parabolic profile. It does not replace the spatially resolved intrinsic collar coupling in an ADM calculation. [Open-time flux packet control](experiments/einstein_flux_packet_transfer.py)

The local linear curvature combination is invariant under the spatial embedding compensation. That identity tests invariance under the coordinate displacement. Establishing flux conservation requires the bracket with the physical dressed shift charge. The auxiliary trace source changes the flux, which the endpoint packet permits. The geometric embedding measure and the unreduced ADM time links remain to be integrated with the spatially resolved half-width-$1/8$ collar. The present comparison checks packet and link normalization only. It does not determine the physical glued determinant or finite source-local term.

### Physical quadratic transfer with endpoint flux packets

🟢 [Done] Replaced the auxiliary trace Hamiltonian in the endpoint packet test by the constrained Einstein–GHY quadratic action and the spatially resolved intrinsic collar of half-width $1/8$. Use independent interior polynomial coefficients on the ball and annulus and a common value-and-derivative trace space obtained from the earlier geometric junction conditions. Use the same normalized endpoint packets centered at $(2,-3)$ with flux standard deviation $0.2$ on both sides of the comparison. The packet coordinates use the corresponding Dirac trace matrix for each polynomial order. Only the initial and final time slices receive packet factors. The time links in between are unrestricted. The collar source uses the intrinsic curvature on each sphere in the fixed relational embedding gauge.

Independently assemble the geometric and master spatial matrices, their time-link terms, and the two one-sided collar source integrals. For orders two and three and four and eight time links the maximum gaps are $8.1\times10^{-12}$ in log determinant, $3.5\times10^{-12}$ in source-free log amplitude and $2.5\times10^{-11}$ in the source quadratic response. The full complex linear source coefficient also agrees within the test tolerance. No additional finite source-local term is required within this regulated constrained comparison. [Physical open-time comparison](experiments/einstein_geometric_packet_transfer.py)

The measure in both amplitudes is the declared reduced measure with the Dirac packet normalization. The calculation has not derived the packet and measure from the geometric embedding integral before bulk constraint elimination. In particular the raw tensor trace bracket and the polynomial master space are linked by the chosen common trace coordinates here. Their dynamical equivalence after the embedding and gauge integrals remains a separate test.

### Proper-distance collar with a moving embedding

🟢 [Done] Defined the off-seam spheres at fixed signed proper distance from the central sphere. At linear order the radial embedding obeys $\zeta'(r)=-H(r)/2$ plus the displacement of the central sphere. The intrinsic quadrupole source on each sphere is $4(c+3d+2\zeta/r)/r^2$. On both sides of the half-width-$1/8$ collar, two independent polynomial shifts that vanish at the seam change the metric-only source. With the displacement determined by the proper-distance condition, their dressed source variation vanishes exactly. Equal central displacements can give different collar responses if their radial extensions are chosen independently. The proper-distance condition fixes this freedom in the test. [Embedded collar identities](experiments/einstein_embedded_collar.py)

🟢 [Done] Evaluated the resulting metric-induced displacement in the constrained packet transfer, with the central embedding fixed in the comparison gauge. The geometric load integrates the reconstructed radial metric along each normal ray. The independent master load uses the integrated master reconstruction. Both use normalized endpoint packets centered at $(2,-3)$ with width $0.2$ and freely varying interior momenta. For orders two and three with four and eight links, the largest log determinant and source quadratic gaps are $8.1\times10^{-12}$ and $6.8\times10^{-10}$. No additional finite local source term is required in this constrained comparison. [Proper-distance packet transfer](experiments/einstein_geometric_packet_transfer.py)

The radial displacement in this calculation is a geometric functional of the metric at fixed central embedding. The independent integration over the central embedding and its conjugate charges remains open. So does the derivation of the boundary measure in the unreduced ADM time lattice, including its comparison with the Dirac measure. The packet calculation still uses the declared Dirac normalization on both sides.

### Central spatial embedding and open-time packet check

🟢 [Done] Checked the canonical spatial shift extension in generator coordinates for two quadrupolar shifts that move the central sphere. The metric gauge coordinate and the embedding enter in the invariant sum, and the embedding momentum constraint identifies the embedding charge with the corresponding ADM shift generator in the chosen orientation. The linear canonical change of variables and the Faddeev–Popov matrix for the zero-embedding gauge have unit determinants. Keeping the central embedding variation in the proper-distance equation gives $\delta\zeta(r)=-W^r(r)$ for both shifts. The intrinsic curvature variation cancels on both sides of the half-width-$1/8$ collar. [Central spatial embedding identities](experiments/einstein_central_embedding.py)

Added an algebraic lift of the central radial trace to the physical reduced open-time packet calculation. The gauge variable and its multiplier are integrated in one bordered matrix with all time links and with the packets centered at $(2,-3)$ at the two endpoints. The lift acts on the central induced trace, with the master trace invariant. Its gauge-fixed determinant and source form reduce to the fixed-gauge calculation. In the comparison with the master action the largest log determinant and source quadratic gaps were $7.1\times10^{-12}$ and $5.3\times10^{-10}$. The lifted result preserves the reduced finite-source agreement. [Bordered packet calculation](experiments/einstein_geometric_packet_transfer.py)

The lift tests the spatial gauge extension of an already reduced time action. It does not construct an independent radial profile for the fluctuating central embedding in the unreduced tensor action. The packet normalization still comes from the direct Dirac bracket. A joint original ADM integral must include the independent temporal and boost charges, the spatial constraints, and the full geometric collar observable before elimination. Its embedding-derived density and finite local source comparison remain open.

### Temporal graph correction to the tilted corner bracket

🟢 [Done] Computed the normal connection directly for an angular-dependent temporal displacement of a round sphere in flat spacetime. In the frame with outward radial spacelike normal, orthogonality gives the future normal a tangent component $D^A\delta T/r$. Its normal connection is $\omega_A=-D_A\delta T/r$. A subsequent boost changes this to $\omega_A+D_A\eta$. Thus the tangential momentum density of the displaced and boosted frame includes the derivative of $\eta-\delta T/r$. In this reference the induced two-metric has zero first variation under a pure temporal displacement. [Temporal graph calculation](experiments/einstein_temporal_embedding.py)

🟢 [Done] Included this contribution in the joint quadrupole corner calculation at radius one. In its declared sign convention the tangential condition is $p_X-J_0-\beta(\eta-\delta T)$ with $\beta=3/(5G_{\rm N})$. The time–tangential constraint bracket becomes $-\beta$. The sixteen-condition bracket remains full rank with density $5/(32\pi^2G_{\rm N})$. With the same smooth-frame conditions and common flux $(2,-3)$ its ratio to the coordinate Jacobian remains exactly one. The retained shared metric and relative momenta retain their canonical Dirac bracket. [Joint bracket with temporal graph](experiments/einstein_joint_boundary_matrix.py)

The half-width-$1/8$ packet transfer still needs the temporal embedding term in the original ADM time links. The equal-time determinant result concerns the linear corner model. It leaves the nonlinear geometric source terms and the independent unreduced dynamical measure comparison open.

### Temporal graph term on canonical seam links

🟢 [Done] Wrote the oriented time-link phase with independent $(T,X,\eta)$ and their momenta on each face of the linear corner model. Before any matching, the term $[J_0+3(\eta-T)/(5G_{\rm N})]\Delta X$ has a nonzero mixed derivative between $T_t$ and $X_{t+1}$. Impose the frame momentum definitions and the smooth shared frame and charge conditions at corresponding links. The oriented phases cancel identically even when the common flux varies with time. The delta-coordinate Jacobian for the frame momentum definitions and the difference and average frame coordinates has unit magnitude. This shows that the temporal correction adds neither a determinant factor nor a source-local term in the conditional smooth-frame integral. [Exact time-link phase](experiments/einstein_temporal_frame_links.py)

This time-link check uses independent frame charges before their definitions are integrated. The geometric charge coefficients are inputs from the linear boundary model. It does not integrate the original ADM tensor lapse and shift constraints in the same matrix with the frame variables. The half-width-$1/8$ reduced packet comparison with endpoint means $(2,-3)$ remains the numerical benchmark. Equality of the full embedding measure with the Dirac measure and the finite local source comparison in the original ADM integral remain open.

### Joint unreduced tensor and tilted-frame time-link control

🟢 [Done] Assembled independent ball and annulus ADM metric and momentum tensor coefficients with the proper lapse and both proper shifts at each time slice. The matrix includes their gauges, the raw metric and flux junction rows, and independent temporal, tangential and boost coordinates and momenta. The tangential charge includes $3(\eta-T)/(5G_{\rm N})$. The canonical time links are applied before eliminating any variables. The four raw trace jumps and the frame rows are integrated together with the proper constraints. Their bracket matrix has rank 28 and a nonzero frame–junction cross block. The half-width-$1/8$ spatial curvature source is evaluated on both tensor bases. Normalized packets centered at $(2,-3)$ with flux standard deviation $0.2$ enter only the initial and final slices. [Joint time-link control](experiments/einstein_joint_adm_time_control.py)

For three time links, the bordered determinant with the combined constraint density agrees with the independent null-space integral and its pulled-back Liouville density to $3.6\times10^{-15}$ in log determinant. Amplitudes at zero and opposite source amplitudes agree within $10^{-8}$, checking the constant, linear and quadratic source terms. This test includes the ADM DeWitt momentum form with a positive auxiliary stabilization and an auxiliary spatial Hessian. Its source uses fixed collar embeddings in the tensor block. The check therefore establishes the combined measure algebra in this finite control. The independent physical master comparison remains the constrained open-time packet calculation in the preceding sections.

🟠 [Next] Replace the auxiliary quadratic blocks by the geometric Hessian and a justified contour for the full tensor integral, and couple the displaced proper-distance collar to the same frame variables. Derive the physical embedding constraints and packet measure in that regulator. Only then compare its full determinant and finite source-local kernel to the physical master transfer.

### Physical DeWitt contour diagnosis

🟢 [Done] Removed the auxiliary momentum stabilization to test convergence on the same ball and annulus tensor regulator. With the tested proper momentum constraints, temporal gauge and two flux matching rows, the restricted DeWitt form has eight negative eigenvalues among 32 directions. Its minimum eigenvalue remains $-1/2$ after prescribing common flux $(2,-3)$. A real Euclidean momentum integral therefore diverges in this weak constraint space. Replacing the spatial Hessian or adjusting the endpoint packet cannot cure this instantaneous momentum divergence. This diagnostic leaves the half-width at $1/8$ and the packet prescription unchanged. [Contour diagnosis](experiments/einstein_joint_physical_contour.py)

Enforcing the polynomial divergence equations coefficient by coefficient and imposing a trace-free momentum condition instead gives five TT profiles on each region. Their kinetic matrix is positive and their map to the two fluxes has rank two. A real Euclidean Gaussian is admissible on this TT subspace, including at nonzero common flux. This is a candidate constraint-compatible regulator. Equivalence of this trace condition to a proper lapse gauge with the geometric junction data fixed still requires a boundary proof. An imaginary rotation of the eight weak-space negative directions would define a different contour until its relation to the Lorentzian constraint and boundary state is derived.

🟠 [Next] Make the strong divergence rows and compatible temporal gauge into a canonical constraint discretization with the physical spatial Einstein–GHY Hessian. Derive its boundary determinant and justify the real reduced momentum contour from the constrained Lorentzian phase integral. Include the moving collar and endpoint packets in the resulting joint matrix. The full physical Dirac and master comparison remains open.

### Obstruction to a trace-free gauge at fixed sphere charges

🟢 [Done] Tested whether the strong momentum constraint and trace-free condition give a proper temporal ADM gauge at fixed junction data. A lapse transforms the momentum trace by $-2\Delta N$ in the stated convention. Preserving the two sphere fluxes requires $N=N'=0$ at each finite endpoint, by the invertible lapse trace map. Green's identity then makes the harmonic moments of the momentum trace invariant under proper lapse transformations. The regular quadrupole harmonic is $r^2Y$ on the ball. Both $r^2Y$ and $r^{-3}Y$ are available on the annulus subject to the proper conditions at both endpoints.

The divergence-free Hessian-minus-trace momentum generated by $r^4Y$ has trace $-28r^2Y$. Add two independent TT polynomials to set the common radial and angular fluxes to $(2,-3)$ in the integrated flux convention of the test. This preserves the strong divergence equation and the trace. The moment against $r^2Y$ is $-16\pi/5$ on the ball and $-2032\pi/5$ on the annulus. Neither can be removed by a proper lapse. The explicit Dirichlet lapse that removes the trace on the ball has normal slope $-2$ at radius one. The TT subspace therefore selects a restricted boundary sector. Its positive real Gaussian contour cannot be used as a gauge-fixed contour for the whole prescribed-flux ADM integral. [Exact gauge obstruction](experiments/einstein_tt_gauge_obstruction.py)

🟠 [Next] Separate these harmonic moments as boundary data while reducing the local lapse orbit. Determine their conjugate embedding variables, boundary state and integration contour from the Lorentzian action. Keep the proper-distance half-width at $1/8$ and the flux packets only at the temporal endpoints. The physical ADM integral, its Dirac measure comparison and the full determinant and finite source-local comparison remain open.

### Harmonic trace moments in master variables

🟢 [Done] Expressed the obstruction moments on the strong momentum constraint surface without restricting them to zero. For a quadrupole harmonic radial profile $s$, set $A_s=r^2(rs'-3s)/2$. In the radial amplitudes, omitting the common angular norm,
$$
r^2s(a+2c)=\partial_r\big[r^3sa+r A_s(a+2b)\big]-\frac{A_s}{3r}P_\Psi .
$$
For $s=r^2$ the bulk kernel is $r^3/6$ and for $s=r^{-3}$ it is $r^{-2}$. The regular-harmonic endpoint term vanishes at the ball centre. At the unit seam and amplitude fluxes $(a,b)=(2,-3)$ the two endpoint terms are $4$ and $14$ before orientation. Thus the trace moments on each interval are determined by its master momentum and boundary fluxes. They are not additional integration coordinates once those data are retained. [Exact moment identity](experiments/einstein_harmonic_trace_moments.py)

A compatible temporal gauge can retain the harmonic projection of the trace and remove its orthogonal complement in the radial $r^2dr$ inner product. For the ball this projection uses $r^2$ and for the annulus it uses both harmonics. For a residual with vanishing moments the regular ball Dirichlet solution, or the annular two-endpoint Dirichlet solution of the lapse equation, also has zero normal slopes. Green's identity gives this result because the harmonic boundary values span the corresponding normal-derivative tests. An exact regular polynomial example verifies the ball construction. The proposal leaves the harmonic master and flux data intact, unlike imposing a trace-free momentum everywhere.

🟠 [Next] Discretize the projected lapse gauge with the moment identities preserved. Compute its Faddeev–Popov factor in the original tensor measure and couple the canonical transfer, tilted embedding and endpoint packet to it. The existing positive master momentum Gaussian gives a contour for the already reduced bulk variables. A derivation of the joint original ADM contour and determinant with the half-width-$1/8$ collar remains open.

### Discrete projected lapse gauge and a positive two-sided kinetic block

🟢 [Done] Chose clamped polynomial lapse spaces on the ball and annulus, with regularity at the centre. Time-gauge tests are the radial $r^2dr$ inner products of the momentum trace with the image of $-2\Delta$ on those lapse spaces. The images have zero harmonic moments exactly. The Faddeev–Popov matrix is their positive Gram matrix, of full rank at dimensions two, three and four on both domains. Its determinant cancels the inverse Jacobian from integrating the gauge delta over the proper lapse coordinates. A test trace with a nonzero harmonic part is gauge-fixed to that same part. The calculation uses the finite image of the lapse space. It does not set other truncated momentum components to zero. [Projected lapse gauge](experiments/einstein_projected_lapse_gauge.py)

🟢 [Done] Reconstructed an independent master momentum mode on each side and inserted the resulting tensor momentum directly into the ADM kinetic density. At common nonzero flux amplitudes $(a,b)=(2,-3)$ and zero outer flux, the exact sewn quadratic form in the two master amplitudes is $p^2/84+q^2/36$ in the density normalization of the test. This equals the positive master form. The centre is regular and the two flux terms cancel by orientation. The ordinary real Euclidean contour is admissible for this reduced physical momentum integral. [Two-sided physical kinetic check](experiments/einstein_fixed_flux_physical_kinetic.py)

🟠 [Next] Embed the finite lapse gauge into a matched tensor constraint regulator and derive the joint Liouville and boundary factors there. Keep the half-width-$1/8$ moving collar and endpoint flux packets. The present checks precede that joint time-domain integral and do not complete the physical ADM determinant or finite source-local comparison.

### Polynomial phase-space transfer with the physical kinetic form

🟢 [Done] Integrated the real physical momentum on each open time link using the positive bulk kinetic form obtained from the ADM pullback. The spatial quadratic form is assembled from the constrained Einstein–GHY expressions. Both use the same piecewise polynomial regulator and smooth geometric junction space. The source uses the half-width-$1/8$ proper-distance collar. The two normalized endpoint packets are centered at $(2,-3)$ with standard deviation $0.2$, and there is no projection on the intervening momenta. The common nonzero flux endpoint term cancels for any common flux value on a link.

For orders two and three with four and eight time links, the normalized phase-space determinant and the independent master configuration determinant agree within $2.0\times10^{-12}$ in log units. The largest difference of source quadratic forms is $4.3\times10^{-10}$. The complex linear source and source-free amplitude also agree within $10^{-8}$. No finite source-local term has to be added in this reduced comparison. [Polynomial phase-space transfer](experiments/einstein_polynomial_packet_phase.py)

The reproduction also tests the projected lapse gauge on each domain. That gauge calculation is still separate from the transfer matrix. The wave packet normalization is the declared Dirac trace normalization, and the momentum measure is the normalized reduced link measure. The calculation does not derive either measure from a single original ADM tensor and embedding integral. That derivation, with the nonlinear dependence of the boundary geometry retained to the needed order, remains open.

### Projected temporal gauge in the packet time-link matrix

🟢 [Done] Inserted independent proper lapse orbit coordinates and the projected temporal gauge multipliers into the physical polynomial packet transfer on every link. The gauge tests have a nonzero coupling to the physical momentum. For the $u=0$ representative, the reconstructed ADM momentum trace is $(P_\Psi'+5P_\Psi/r)/6$. Contract it on each interval with the proper lapse trace images to build the mixed block. The change of trace along the orbit gives the separately computed Gram matrix in the gauge block. Integrate the joint complex symmetric bordered matrix, retaining its Faddeev–Popov density. [Joint gauge and packet matrix](experiments/einstein_polynomial_packet_phase.py)

For collar half-width $1/8$, normalized endpoint means $(2,-3)$ and free intervening momenta, the gauge-extended amplitude agrees with the independent master calculation. Over orders two and three, with four and eight time links, the maximum log determinant and source quadratic gaps are $3.7\times10^{-12}$ and $5.6\times10^{-10}$. No extra finite source-local term arises in this extended integral.

The new integral restores the proper temporal orbit after solving the linear bulk momentum constraints. It retains the reduced packet normalization and smooth junction trace space. It does not include the original lapse constraint, both shift multiplier blocks and an independent fluctuating geometric embedding together with this gauge. The full unreduced measure comparison remains open.

### Projected time gauge in the joint tensor and frame control

🟢 [Done] Inserted the lapse-image trace gauge in the two-sided ADM tensor time-link control while retaining the original lapse and two shift rows, the geometric junction, and independent temporal, tangential and boost variables. The proper lapse images preserve the harmonic moments on both regions. The collar half-width remains $1/8$, and normalized flux packets centered at $(2,-3)$ appear only at the endpoints. For three time links the rank-28 combined system agrees with the Dirac projection of the same regulated action to $2.2\times10^{-14}$ in log determinant. Log amplitudes at zero and opposite nonzero source strengths agree to $3.1\times10^{-14}$. [Joint projected gauge calculation](experiments/einstein_joint_adm_time_control.py)

🟢 [Done] Repeated the unmodified DeWitt contour test with the new gauge in this tensor space. Eight negative directions remain among 32 momentum directions and the minimum is still $-1/2$ with nonzero common flux fixed. The projected temporal gauge alone does not make this weakly constrained tensor action integrable on the real Euclidean contour. [Contour check](experiments/einstein_joint_physical_contour.py)

The combined determinant calculation retains the positive auxiliary blocks and the fixed embedding in the tensor source. It controls the constraint measure computation and does not determine the physical boundary determinant or finite local source term. The physical reduced master comparison remains an independent benchmark. The next step is to build a constraint-compatible tensor space whose physical momentum quotient and contour reproduce the positive exact pullback, then integrate the displaced collar and independent frame variables in that regulator.

### Strong-constraint momentum basis with free interface fluxes

🟢 [Done] Constructed independent polynomial master profiles on the ball and annulus and reconstructed the four ADM momentum amplitudes. The two common flux coefficients are free throughout the construction. A regular even $u$ at the centre and an annular Hermite interpolant impose the shared fluxes and zero outer flux. A clamped lapse correction then sets the projected trace gauge without changing the master momentum, the harmonic trace moments or either flux. Both strong momentum constraints and every projected gauge row vanish identically on the resulting tensors. [Compatible momentum basis](experiments/einstein_compatible_momentum_basis.py)

Direct integration of the DeWitt density gives $p^2/84+pq/54+q^2/132+s^2/36+st/72+t^2/360$ for two independent master modes on each side. This is positive definite on the four physical amplitudes and independent of the two shared flux coefficients, which enter the oriented endpoint terms that cancel. The positivity check uses no auxiliary kinetic or trace stabilization. The free flux directions require their boundary state and symplectic measure. They cannot be treated as additional positive bulk Gaussian directions.

Direct integration of the ADM symplectic potential also agrees exactly with the master pairing for two independent regular metric profiles. The oriented seam terms cancel and neither common flux appears in these bulk pairings. The existing reduced packet transfer was rerun at half-width $1/8$. It reproduces log determinant and source quadratic gaps below $3.7\times10^{-12}$ and $5.6\times10^{-10}$. It does not yet use this tensor basis in the time-link integral. This compatible momentum basis does not yet determine its two-sided canonical pairing with the unreduced metric and tilted frame. That pairing is needed to derive the Liouville density and compare the full finite source-local term.

### Tensor-derived kinetic and canonical matrices in the packet transfer

🟢 [Done] Reconstructed the new strongly constrained tensor momenta for the same polynomial spaces used in the packet transfer. Assembled the kinetic and canonical-link matrices by directly integrating the ADM DeWitt density and tensor symplectic pairing with two arbitrary common seam fluxes. The flux dependence cancels before time discretization. The resulting matrices agree with the independent master mass matrix and replace that matrix in the momentum and time-link blocks of the geometric calculation. [Tensor-derived packet transfer](experiments/einstein_polynomial_packet_phase.py)

The same bordered integral includes the projected temporal gauge and an independent central radial coordinate with its spatial gauge multiplier. The radial block uses the algebraic trace lift tested above. The proper-distance collar has half-width $1/8$. The normalized $(2,-3)$ packets occur only at the initial and final slices, and intermediate physical momenta are integrated. For two Galerkin orders and four and eight time links, the maximum log determinant and source quadratic gaps against the independent master configuration action are $5.1\times10^{-12}$ and $5.8\times10^{-10}$. No finite local source term is needed in this comparison.

The endpoint packet uses the Dirac trace normalization as input. Neither the radial lift nor the flux cancellation derives the independent temporal, tangential and boost embedding measure in the original tensor phase space. Consequently the full embedding measure and its finite source-local comparison remain open. The next test must derive the common flux polarization and geometric corner measure together with the strong tensor constraints in a single regulator.

### Flux polarization before geometric matching

🟢 [Done] Retained independent $(\Psi,K)$ and both shift flux amplitudes on the two faces before imposing junction conditions. Let $q$ and $f$ be their averages, and let $\Delta q,\Delta f$ be the jumps. The oriented ADM endpoint potential is $(M\Delta f)^T\delta q+(Mf)^T\delta(\Delta q)$ with $M=(4\pi/5)\left(\begin{smallmatrix}-3&-6\\1&0\end{smallmatrix}\right)$. The trace-to-flux pairing has rank four before matching, rank two with metric matching alone, and rank zero after both metric and flux matching. The common flux is conjugate to the geometric jump in this endpoint form. For the common flux $(2,-3)$ its phase against the jump is $(48\pi\Delta\Psi+8\pi\Delta K)/5$. [Exact flux polarization](experiments/einstein_flux_junction_symplectic.py)

The canonical boundary packet before matching is the Fourier transform in $\Delta q$ with momentum $Mf$. Its flux-to-momentum density is $|\det M|=96\pi^2/25$ in the declared endpoint units. The normalized Gaussian packet in these labels has unit norm in the conjugate jump representation. This packet describes the isolated geometric endpoint pair. The previous packet used the Dirac-reduced shared trace bracket of the bulk tensor regulator. These normalizations refer to different polarizations. Their equality cannot be decided by comparing the two Jacobian numbers, or by evaluating the geometric packet only at $\Delta q=0$ before its conjugate variables are integrated.

🟠 [Next] Build an open-time kernel with separate geometric traces at its endpoints, insert the geometric flux packet in the jump polarization, and derive the mapping to the Dirac boundary state with the full bulk and frame symplectic form. Keep the proper-distance half-width at $1/8$ and the packet center at $(2,-3)$. The resulting determinant and finite collar source term remain to be compared.

### Independent endpoint traces and the flux packet comparison

🟢 [Done] Kept the two geometric traces independently on both faces at the initial and final time slices. On interior slices impose the induced-metric and lapse-charge junction as a common trace space. Use the fixed-master-trace completion of the one-sided constrained Einstein–GHY action and the physical bulk time-link form. The endpoint packet is a normalized Gaussian in the flux labels centered at $(2,-3)$ with width $0.2$, Fourier transformed into the trace jump using the derived ADM endpoint matrix. Both sides use the proper-distance collar of half-width $1/8$. [Independent endpoint packet calculation](experiments/einstein_jump_packet_transfer.py)

With the same jump packet and endpoint conditions, the geometric and independently assembled master actions agree. Over orders two and three and four and eight time links the maximum log determinant and source quadratic gaps are $9.5\times10^{-12}$ and $5.4\times10^{-10}$. No additional finite local source term is required within this regulated comparison.

The jump packet protocol gives different responses from the earlier Dirac packet placed on the already shared trace. For example at order two with eight links, the susceptibilities are $617.645670$ and $424.015968$. This discrepancy cannot be explained by a source-independent change in state normalization. The two protocols keep different endpoint degrees of freedom. Their difference at the sampled source profile is not a determination of a local counterterm or of the physical state map. Identifying endpoint states requires the mixed symplectic form and junction constraints with independent tilted embedding variables. Those variables have not been included in this time-lattice integral.

### Sharp endpoint projection and tilted-frame links

🟢 [Done] Tested the sharp smooth-junction projection of the normalized jump packet centered at $(2,-3)$ with width $0.2$. Integrating the jump against the junction delta evaluates the packet at zero jump. The result is independent of the shared trace. The Dirac packet has a nondegenerate logarithmic modulus Hessian $-2sigma^2B^{-T}B^{-1}$ on that trace. The sharp projection therefore cannot produce the Dirac packet by an overall normalization. A map producing a normalizable shared-trace packet must contain further dynamics or an additional boundary state. [Endpoint projection test](experiments/einstein_jump_state_reduction.py)

Included independent temporal, tangential and boost frame coordinates and momenta in the symbolic link phase of the linear boundary model. The charge definitions and difference and average frame coordinates have unit coordinate Jacobian. After matching the frames and fluxes, a remaining geometric jump contributes $-Delta E,(T_{t+1}-T_t)+Delta A_c,(eta_{t+1}-eta_t)$. This vanishes on a fully matched link. It is nonzero in general on a link incident to an independent endpoint jump. Thus the earlier cancellation on smooth internal links cannot be used to drop the frame phase at independently prepared endpoints.

The collar half-width remains $1/8$. The same-packet constrained geometric and master comparison remains valid in its stated frame prescription. This calculation does not integrate the nonzero endpoint frame phase with the complete ADM bulk and embedding action. The physical state map, glued determinant and finite source-local comparison remain open.

### Regulated integral of the endpoint time and boost phases

🟢 [Done] Integrated the two common frame increments on the endpoint links with independent normalized Gaussians of standard deviation $\tau$. Use the opposite oriented phases on the two ends. The charge vector coupled to the increments is $v=(-\Delta E,\Delta A_c)$ and the integral gives $\exp(-\tau^2 v^Tv/2)$. A direct Hermite quadrature checks both orientations. This adds a positive endpoint stiffness on the jump coordinates only. The real Gaussian for the increments is a prescribed boundary regulator, whose measure has not been derived from the geometric ADM action. [Endpoint frame integral](experiments/einstein_endpoint_frame_integral.py)

Used half-width $1/8$, normalized $(2,-3)$ endpoint packets with flux width $0.2$, and eight time links at Galerkin order two. As $\tau$ increases from zero to 128, the curvature susceptibility changes from $617.645670$ to $617.589948$. The shared-trace Dirac packet at the same settings gives $424.015968$. The regulated frame integral does not produce that packet. The sharp limit restricts the two jumps and leaves the constant shared-trace weight found by the symbolic projection. Its overall normalization requires the delta-sequence volume factor.

With identical endpoint regulation in the constrained geometric and master actions, the maximum discrepancies are $2.4\times10^{-11}$ in log determinant and $3.7\times10^{-8}$ in source quadratic form. The largest response discrepancy is at the strongest jump penalty. This comparison requires no additional finite source-local term. Its nonzero difference from the shared-trace protocol is a response difference between boundary prescriptions. It does not determine a local counterterm.

🟠 [Next] Derive the physical boundary weighting of the independent endpoint embeddings, or identify the further boundary state required for a map to the Dirac packet. Then test the complete ADM determinant and source response for that same state. The present integral uses matched frames, common increments and an already constrained spatial action.

### Sharp frame projection and independent shared-state preparation

🟢 [Done] Evaluated the sharp projection using the canonical endpoint phase with common time and boost increments treated as Fourier multipliers. With measure $d\Delta T\,d\Delta\eta/(2\pi)^2$, their integral gives $\delta^2(A\Delta q)$ for $A=\left(\begin{smallmatrix}6&-4\\0&1\end{smallmatrix}\right)/(10G_{\rm N})$. The raw per-endpoint density in jump coordinates is $1/|\det A|=50G_{\rm N}^2/3$. This fixes the Fourier delta conversion for the stated linear endpoint action. The complete ADM embedding measure must still supply the gauge and corner factors in the same coordinates. The numerical sharp projection uses unit delta normalization in trace coordinates and does not compare the absolute raw Fourier normalization to the original ADM action. [Sharp endpoint calculation](experiments/einstein_sharp_endpoint_measure.py)

At half-width $1/8$, order two and eight time links, the geometric jump packet gives susceptibility $617.589486$ after sharp projection. The previously specified Dirac packet gives $424.015968$. The projected jump weight is constant on the common trace, so the Dirac Gaussian requires an independent shared-state factor under this projection. Prepared that factor explicitly with the same normalized $(2,-3)$ Dirac packet at both ends and removed the constant jump weight. The constrained geometric and master calculations then agree to $1.2\times10^{-12}$ in log determinant and $6.9\times10^{-11}$ in source quadratic response. No extra finite source-local term is needed for this same-state comparison. This establishes sufficiency of the extra boundary preparation and does not establish its generation by the original ADM embedding integral.

### Absolute density of the isolated sharp endpoint projection

🟢 [Done] Combined the Fourier charge delta with the ADM endpoint canonical density. In the isolated pair $(\Delta q,f)$ the canonical momentum is $Mf$, with $|\det M|=96\pi^2/25$. For the two commuting charge conditions $A\Delta q=0$, choose an affine common-flux slice transverse to their orbits. The Faddeev–Popov factor in those flux coordinates is $|\det(AM^{-T})|=1/(64\pi^2G_{\rm N}^2)$. Multiplying it by the raw Fourier delta conversion $50G_{\rm N}^2/3$ and the Liouville density gives one per endpoint. An independent nondiagonal change of gauge coordinates gives the same answer. This fixes the absolute factor of the stipulated isolated endpoint reduction. [Exact endpoint normalization](experiments/einstein_endpoint_absolute_density.py)

The wave packet is prepared in the jump representation before reduction. Evaluating the normalized packet at zero jump leaves a state factor, distinct from the unit constraint density. For width $0.2$, the product of the initial and final packet factors is $192\pi/625$ and is independent of both the shared geometry and the source. This accounts for the remaining constant in the sharp jump preparation. It cannot supply the missing shared Gaussian. The half-width-$1/8$ same-state comparison still requires the independently specified shared Dirac packet.

🟠 [Next] Determine whether the affine flux conditions are an admissible gauge slice in the full bulk and embedding phase space, where flux can be a physical boundary label. The present calculation does not identify that slice with a physical projection or determine the full ADM endpoint factor. A dynamical same-state comparison needs the full joint implementation.

### Common flux is not a gauge on the raw matched tensor phase space

🟢 [Done] Tested the flux gauge against the bulk-derived trace brackets for the ball and annulus. If $B_L,B_R$ are the corresponding geometry–flux brackets, the proposed Faddeev–Popov block for the geometry jump and common flux is $(B_L+B_R)/2$. This has rank two, but the same generator has bracket $B_L-B_R$ with the flux jump. It also has rank two at orders two and three. Thus a transformation generated by the geometry jump alone cannot serve as a gauge orbit of the full raw junction. The four jumps must be reduced together. After direct Dirac reduction the common flux remains conjugate to the shared metric in a rank-two block. Imposing its value there restricts a physical boundary state. [Common flux gauge test](experiments/einstein_common_flux_gauge_test.py)

Added the energy, tangential and area definitions of the linear embedding momenta on both sides. On a fixed-frame slice the pullback of their canonical potentials vanishes, so this embedding extension gives the same raw trace bracket on that slice. The calculation does not establish a physical reduction of the independently fluctuating endpoint frames. Such a reduction would need to derive the modified geometric charges and physical flux observables together. The conditional isolated unit density therefore does not supply the absolute ADM endpoint normalization for the matched tensor problem.

The independent reduced comparison at half-width $1/8$ uses the same normalized $(2,-3)$ shared packet on both amplitudes. Its determinant and finite-source agreement are conditional on the declared packet and reduced trace measure. The absolute geometric endpoint normalization and associated finite source-local term in a full ADM calculation remain open.

### Shared physical flux density in the embedded trace model

🟢 [Done] Pulled back the oriented two-face symplectic form to the smooth junction using the bulk-derived trace matrices and the canonical potentials of the temporal, tangential and boost variables. The charge graph includes the temporal correction in the tangential momentum. Allow the common frame to vary in the pullback. Its three directions are null because the charges and frames agree and have opposite orientations. The shared metric and both fluxes retain a nondegenerate symplectic form. Its Liouville density is $0.413159395$ and $0.169181635$ at the two tested Galerkin orders, in the declared trace units. The exact density agrees with the independent raw Dirac constraint formula. No flux value is used as a gauge condition. [Embedded trace pullback](experiments/einstein_physical_flux_density.py)

The induced canonical momentum map fixes the normalized shared flux packet within this model. Using it at the two ends, with packet mean $(2,-3)$, width $0.2$ and the proper-distance collar half-width $1/8$, the constrained geometric and master integrals agree for four time links. Maximum gaps are $1.3\times10^{-12}$ in log determinant and $9.8\times10^{-11}$ in source quadratic form. No finite local source term is needed for this same-state calculation. The common flux is not frozen on the intervening slices.

This derives the density by a geometric pullback of the specified linear trace and frame model. It assumes smooth equality of the frames and the linear charge definitions, and does not integrate independent relative frames in the original ADM time action. The full endpoint normalization, including its bulk and embedding determinants before constraint elimination, remains open.

### Independent relative frames in the trace constraint determinant

🟢 [Done] Kept independent temporal, tangential and boost coordinates and momenta on both faces of the bulk-derived trace block. Included their six linear charge definitions, the three frame differences, the three average-frame gauge conditions, and the four geometric and flux jumps in one Poisson matrix. The geometric jump and frame charge rows have nonzero mixed brackets. Direct evaluation gives rank sixteen. For both polynomial orders the determinant equals the raw four-jump determinant exactly. The coordinate Jacobian to the constrained variables and retained averages has absolute value one. The shared flux remains a physical coordinate. The resulting densities are $0.413159395$ and $0.169181635$, agreeing with the independent smooth symplectic pullback. [Independent frame determinant](experiments/einstein_relative_frame_density.py)

Used the canonical packet map computed from this full trace Dirac bracket in the constrained open-time comparison. With two endpoint packets at $(2,-3)$, standard deviation $0.2$, collar half-width $1/8$ and four links, the maximum geometric–master differences are $1.3\times10^{-12}$ in log determinant and $9.8\times10^{-11}$ in source quadratic response. No finite local source term is needed at this fixed state in the reduced action.

This computes the mixed determinant before frame matching in the declared linear boundary model. The frame matching and average-frame slice are prescribed. The original tensor-space boundary action and charge definitions still need simultaneous implementation with the physical bulk time links, so the result is not a determination of that full ADM determinant.

### Two independent frame histories in the physical packet matrix

🟢 [Done] Added time, tangent and boost coordinates on both faces at every time slice and their independent charge momenta on every link of the tensor-derived physical transfer. In the joint matrix the momenta couple to frame increments with opposite orientations. The charge constraints couple the temporal and boost momenta to the metric trace and the tangential momentum to the physical link momentum and to $\eta-T$. The shared flux used in those rows is reconstructed in the declared Dirac trace polarization. The frame difference and average-frame conditions give a unit absolute delta-coordinate Jacobian. The projected lapse gauge and radial lift are retained in the same matrix. [Frame histories in the packet integral](experiments/einstein_polynomial_packet_phase.py)

At half-width $1/8$ and with the normalized $(2,-3)$ packets only at the two temporal endpoints, the joint matrix agrees with the independent master Gaussian on orders two and three and four and eight links. The maximum log determinant and source quadratic gaps are $7.8\times10^{-12}$ and $5.7\times10^{-10}$. The conditional linear frame integral introduces no extra finite source-local term.

The original ADM tensor lapse and shift constraints have already been solved in the physical bulk part of this calculation. The coordinate conditions are imposed in the smooth reduced junction, and the wave packet and flux map still use a declared trace polarization. This joint transfer is a test of that linear frame extension, with independent histories before the frame constraints. Its coefficients and the endpoint measure still require a joint derivation directly from the unconstrained geometric ADM regulator.

### Common flux in the strong tensor symplectic form

🟢 [Done] Reconstructed pure common-flux variations with zero master momentum, keeping both strong constraints and the projected temporal gauge. Direct integration of the ADM kinetic and symplectic densities shows that the two flux directions have zero sewn kinetic action. Their pairing with two independent geometric trace lifts on each face has rank two and equals the oriented endpoint matrix derived previously. Their pairing with interior metric tests vanishes. With both geometric traces matched, the two oriented pairings cancel. Thus the smooth strong tensor bulk pullback has two null flux directions. It cannot by itself justify the flux-to-master-momentum map used as an input in the packet transfer. [Strong tensor flux pairing](experiments/einstein_strong_flux_pairing.py)

The spatial shift surface generator gives $2I_Y(aw+6bv)$ for a radial and tangential embedding displacement $(w,v)$. Its flux-to-charge matrix is invertible with determinant $384\pi^2/25$ in the stated test units. This provides a candidate conjugate relative displacement for the common flux before enforcing the embedding junction. The determinant is not the physical packet measure until the geometric embedding conditions identify which of these directions survive.

🟠 [Next] Retain relative radial and tangential displacements when forming the full junction constraints. Determine whether their charge pairing restores the missing symplectic directions or is removed by physical matching. Only then define the fixed-flux packet in that regulator and compare with the Dirac packet at half-width $1/8$. The previous determinant agreement remains conditional on the declared Dirac flux map.

### Dressed spatial displacements and the two shift charges

🟢 [Done] Computed the ADM symplectic pairing with a general even quadrupole spatial displacement $W_r=wY$, $W_A=r^2vD_A Y$. Use both strong momentum constraints and retain the tangential trace-free metric. The radial integrand reduces pointwise to $\partial_r[2r^2(aw+6rbv)]$ before multiplying by the harmonic norm. It therefore reproduces both shift charges independently. The canonical embedding contribution for a compensating displacement cancels this term in the bulk-plus-embedding potential. [Spatial embedding junction](experiments/einstein_spatial_embedding_junction.py)

In the displacement sector at radius one, the induced trace and shear respond to the sum of the metric and embedding displacements by the matrix $\left(\begin{smallmatrix}2&-6\\0&2\end{smallmatrix}\right)$. It is invertible. Requiring equality of the full induced two-metric fixes both dressed relative displacement components in this sector. The compensating coordinate variations are null. Keeping only the scalar curvature or trace in the matching would miss the angular condition. Thus the spatial displacement sector on this smooth fixed-background junction does not independently restore the missing common-flux pairing found in the strong tensor calculation.

🟠 [Next] Derive the geometric flux observables and angular and normal frame junction for the complete time-dependent constraint surface, with the radiative traces retained. Distinguish their bracket from the bare strong-space fluxes before choosing a packet. The half-width-$1/8$ determinant and finite source comparison still use the declared Dirac packet, not a normalization derived from this smooth displacement sector.

### Normal-frame dependence of the quadrupole fluxes

🟢 [Done] At a round sphere in a flat slice, the trace of the slice extrinsic curvature along the sphere has amplitude $-a$. In the same convention the normal connection has gradient amplitude $b$. A time displacement $TY$ contributes $-6T/r^2$ to the tangential extrinsic trace and $-T/r^2$ to the connection amplitude. A normal boost $\eta Y$ contributes $2\eta/r$ and $\eta/r$ respectively. The resulting flux amplitudes are
$$
F_a=a+6T/r^2-2\eta/r,\qquad F_b=b-T/r^2+\eta/r .
$$
The linear ADM lapse jet $(N,N')$ shifts $(a,b)$ by the same matrix that acts on $(T,\eta)$. A compensating change $(-N,-N')$ of the reference time and frame leaves both dressed amplitudes invariant. When $N=0$ and changes of the normal boost are allowed, the bare flux variations have rank one. The boost-independent dressed combination is $F_a+2F_b=a+2b+4T/r^2$. [Symbolic check](experiments/einstein_normal_frame_flux.py)

Using the same radial reference normal on both faces, equality of the dressed fluxes relates the two bare jumps to the relative time and boost. The matrix has determinant $4/r^3$. If one also imposes equality of both bare components, the relative time and boost vanish in this block. This rank condition is kinematic. Classification of the slope transformation as proper gauge requires the full boundary symplectic form and the allowed boost charge. The calculation supplies candidate junction rows for the comparison of the two reduction orders.

### Lapse slope and the oriented boost charge

🟢 [Done] For a lapse that vanishes on the sphere, let $s_L,s_R$ denote its radial derivatives in a common radial reference direction. Let $h_L,h_R$ be the amplitudes of the full induced trace, including the dressed spatial displacement and the radiative metric contribution. The linearized ADM Green identity gives the oriented charge $c(s_Lh_L-s_Rh_R)$, where $c=r^2/(20G_{\rm N})$ for $Y=P_2$. In average and jump variables its expression is $c(\bar s\Delta h+\Delta s\bar h)$. At matched induced area the common derivative has zero total charge. An independent jump in the derivative still couples to the shared area in the bulk generator.

The oriented corner potential in the convention $\delta_s\eta=-s$ is $-c(h_L\delta\eta_L-h_R\delta\eta_R)$. In the convention $\Omega=\delta\Theta$, its contraction cancels the bulk charge variation for the compensated transformation on each face. On the matched-area surface the corner potential is $-c\bar h\delta(\Delta\eta)$. Thus varying the relative normal frame alone pairs with the shared area, while changing the lapse slope together with its compensating boost is null in this part of the extended form. The dressed flux junction is invariant under the compensated change. A fixed-frame boundary problem instead retains the area charge for a relative lapse slope when area variations are allowed. [Symbolic charge calculation](experiments/einstein_boost_junction_charge.py)

🟠 [Next] Include these oriented rows in the joint dynamical constraint and gauge matrix. Check the kernel against the radiative and time-link junctions before quotienting either compensated slope. Derive the brackets and the independent endpoint state coordinates on that quotient.

### Compensated lapse slopes on canonical time links

🟢 [Done] On each face, arbitrary surface-fixed lapse slopes on successive slices leave the linear radiative master momentum and the frame-corrected flux amplitudes invariant. For a constraint-satisfying metric increment with induced trace amplitude $\Delta h$, the ADM kinetic term varies by $-c\bar s\Delta h$, with the overall face orientation understood. The boost-polarized corner term varies by $c\bar h\Delta s$. The midpoint product rule combines the two into $c\Delta(hs)$, where $c=r^2/(20G_{\rm N})$. This telescopes on a time lattice with an independent slope on every slice. The area polarization differs by $c\delta(h\eta)$ and cancels the variation link by link. [Canonical link check](experiments/einstein_boost_time_links.py)

In boost polarization an open kernel therefore has an endpoint phase for a transformation that acts at the temporal endpoints. Opposite normals cancel the common phase at matched induced trace. A relative transformation leaves an endpoint term proportional to the shared trace and the slope jump. A state transported between the two polarizations must account for that term. This check uses the linear constraint surface and canonical kinetic term. The independent ADM Hamiltonian boundary terms, multiplier transformations, and determinant of the full time-link matrix still enter the comparison of reduction orders.

### Kinetic surface energy under independent lapse slopes

🟢 [Done] In the strong-constraint kinetic form, factor out the common Einstein and harmonic normalization and write the oriented endpoint energy as $B(a,b)=r^3(a^2+12ab+12b^2)/4$. At fixed master momentum a surface-fixed lapse slope $s$ changes it by $2r^2as-2rs^2$. At identical initial bare traces the oriented variations cancel for a common slope. For independent slopes their sum is $2r(s_L-s_R)(ra-s_L-s_R)$. Thus the bare ADM kinetic form generally varies even though the compensated canonical time-link variation is an endpoint term. [Kinetic surface check](experiments/einstein_boost_kinetic_boundary.py)

With time displacement fixed at zero, evaluating $B$ on the frame-corrected fluxes gives the invariant completion $B(a,b)+2r^2a\eta-2r\eta^2$. Its additional term has zero value at $\eta=0$ and cancels the bare variation for each face. This calculation derives the term required by kinetic invariance in this sector. Whether the actual tilted ADM boundary Hamiltonian supplies that term, together with the required multiplier transformations, remains open. Compare its coefficients directly before using the completed form in a determinant or a packet normalization.

### Quasilocal energy check of the kinetic completion

🟢 [Done] For unit boundary lapse and zero boundary shift, use the Einstein quasilocal term $-\int k\,dA/(8\pi G_{\rm N})$, with $k$ the outward mean curvature in the boundary-adapted normal frame. Keep the intrinsic geometry and reference subtraction fixed in the comparison. On the round background, $k=2/r$ and the first-order future-normal trace is $-aY$. The normal boost $\eta Y$ gives a second-order change $\Delta k=(-a\eta+\eta^2/r)Y^2$ from the Lorentz transformation of the two traces. After angular integration the energy difference is $[I_Y/(16\pi G_{\rm N})](2r^2a\eta-2r\eta^2)$, with $I_Y=4\pi/5$. This agrees with both coefficients of the previously required kinetic completion. [Symbolic energy check](experiments/einstein_boost_boundary_energy.py) · [Booth and Mann, nonorthogonal boundary Hamiltonian](https://arxiv.org/abs/gr-qc/9810009)

🟠 [Next] Keep the boundary evolution vector fixed while decomposing it into ADM lapse and shift on both faces. Include the tangential momentum term and the time-dependent corner contribution on the same links to test the full compensated null direction before defining the packet measure.

### Fixed boundary evolution with a tangential shift

🟢 [Done] At a common round reference sphere, hold the boundary evolution vector fixed with arbitrary adapted lapse $L$ and tangential shift $V^A$. In the ADM normal frame its lapse and radial shift are $(N,V^\perp)=L(\cosh\eta,\sinh\eta)$. Under a boost $s$ of that frame the rapidity changes to $\eta-s$, while the two mean-curvature traces $(k,\ell)$ transform by the opposite matrix to $(N,V^\perp)$. The resulting boundary energy combination $Nk+V^\perp\ell$ is invariant. The tangential term uses the adapted normal connection $\omega_A+D_A\eta$. Its two changes $D_As$ and $-D_As$ cancel even for angularly varying $s$ and nonzero $V^A$. [Boundary evolution check](experiments/einstein_boundary_evolution_boost.py)

These identities hold on each face and permit independent frame changes on successive time slices. Together with the midpoint canonical-link identity they give bulk-constraint-surface invariance of the tested canonical and boundary Hamiltonian terms in area polarization. In boost polarization the canonical endpoint phase still applies. The result uses a fixed boundary evolution vector and reference subtraction. An independent time-dependent deformation of the physical tube is a separate variation.

🟠 [Next] Implement the fixed-evolution multiplier transformations and the dressed geometric junction in the unreduced regulator. Compare the kernel and reduced Liouville form for the two constraint orders. The boundary invariance identities alone do not determine the rank of the dressed flux bracket or the endpoint measure.

### Order of boost reduction and dressed trace matching

🟢 [Done] At unit reference radius, fixed time embedding and fixed master momentum, the strong-constraint one-face trace pairing in $(\Psi,K)$ against $(a,b)$ is $M=\left(\begin{smallmatrix}-3&-6\\1&0\end{smallmatrix}\right)$ after taking out the common normalization. The area-polarized corner adds the column $(0,-2)^T=M(-2,1)^T$ for $\eta$. The resulting rank-two form has the compensated boost direction $(-2,1,-1)$ in its kernel. It factors through the two dressed fluxes $(a-2\eta,b+\eta)$. [Exact trace calculation](experiments/einstein_dressed_trace_pairing.py)

With independent boosts on the two faces, pulling back to matched $(\Psi,K)$ and matched dressed fluxes gives a zero mixed block. Quotienting the boosts on each face before matching gives the same block. This calculation holds at fixed master momentum. It neither supplies a bracket for independent flux observables on the full sewn phase space nor shows that a flux varying with the radiative data is absent. The joint reduction still needs the time embedding, its charge, and the full unreduced ADM constraints.

### Temporal embedding charge and its area dependence

🟢 [Done] Compared the lapse-value column of the strong ADM trace pairing with the gradient of the mean-curvature energy used in the temporal frame constraint $p_T=-E$. Use the same radial orientation, the even quadrupole in spatial Regge–Wheeler gauge, and normalization $I_Y/(16\pi G_{\rm N})$. The lapse-value shift in $(a,b)$ is $(6,-1)/r^2$. Contracting it with the endpoint trace pairing gives the gradient of $(-12\Psi+6rK)/(20G_{\rm N})$. The unsubtracted mean-curvature energy in the sign convention of $E$, including its perturbed area element, is $(-12\Psi+8rK)/(20G_{\rm N})$. The two agree in the master-trace direction. Their difference is $rK/(10G_{\rm N})$ and contributes when $K$ fluctuates. [Temporal charge check](experiments/einstein_temporal_trace_charge.py)

The difference cancels from the oriented charge jump at matched induced metric. It remains in the independent one-face charge gradients used for constraint brackets. Determine its treatment by varying the fixed boundary evolution data and reference prescription in the same action before comparing the two reduction orders with fluctuating time embedding.

### Temporal corner charge in the adapted boost coordinate

🟢 [Done] At fixed reference radius the area charge is $A_c=r^2K/(10G_{\rm N})$. The unsubtracted mean-curvature charge and ADM Green charge satisfy $E_{\rm BY}=E_{\rm Green}+A_c/r$. With $p_T=-E$ and $p_\eta=A_c$, the one-face corner potentials obey
$$
-E_{\rm BY}\,\delta T+A_c\,\delta\eta
=-E_{\rm Green}\,\delta T+A_c\,\delta\beta,
\qquad \beta=\eta-T/r .
$$
The transformation has unit Jacobian and preserves the exterior derivative of the potential. The same adapted coordinate determines the gradient contribution to the normal connection. The identity holds on both faces before matching, with their respective orientations. [Corner polarization check](experiments/einstein_temporal_corner_shear.py)

For the alternative matched flat isometric reference, the first-order reference sphere displacement is $rKY/2$. The mean-curvature variation is $2KY/r$. With the perturbed area element included, reference subtraction gives $E_{\rm sub}=-3\Psi/(5G_{\rm N})$. In the geometric $\beta$ coordinate its potential differs from the Green potential by $4A_c\,\delta T/r$. This extra one-face term cancels in the oriented sum when both $K$ and $T$ match. It contributes to the presymplectic form before matching, so the reference functional and endpoint conditions must be fixed when comparing the two reductions.

### Temporal and boost junction with a fluctuating area

🟢 [Done] In the strong ADM trace sector at fixed master momentum, write the unsubtracted corner in the adapted coordinate $\beta=\eta-T/r$ and use metric-coordinate polarization. The two frame columns are the lapse-value and lapse-slope columns of the ADM trace matrix. Shifting $(T,\beta)$ by $(-N,-N')$ cancels both bulk momentum shifts. Matching both metric traces and the fluxes defined with these frame columns gives a zero shared mixed block. The pullback gives the same result whether the frame directions are quotiented first or matching is imposed first. [Exact rank calculation](experiments/einstein_temporal_dressed_junction.py)

Keeping the original geometric transformation $(\delta T,\delta\eta)=(-N,-N')$ instead gives $\delta\beta=-N'+N/r$. Its residual is an area–time pairing of rank one in this trace sector. In units of $I_Y/(16\pi G_{\rm N})$ the normalized coefficient against $\delta K$ is $-2rN$ before reference subtraction and $+6rN$ with the matched flat isometric reference. The respective common transformations cancel in the oriented sum at matched area. Relative transformations still pair with the shared area. The algebra therefore distinguishes two transformation laws that agree for surface-fixed lapses. Determining the proper geometric time transformation requires the full time-dependent embedding and multiplier variation before constructing the flux packet.

### Lapse jet from a fixed timelike tube

🟢 [Done] In flat spacetime keep the tube at $r=R$ and displace the ADM slice by the time graph $N(r)Y$. The future normal to the new slice has radial component $N'Y$. The future normal to its cut within the tube has zero radial component. Both normals have the same tangential component $D^A(NY)/R^2$. Their relative rapidity in the common outward radial convention is therefore $\delta\eta=-N'Y$. The inverse time-label displacement is $\delta T=-NY$. This gives the amplitude $\delta\beta=-N'+N/R$. [Fixed tube geometry](experiments/einstein_fixed_tube_lapse_jet.py)

The fixed-tube geometry selects the trace calculation with a relative time–area pairing. With matched area the common lapse-value variation cancels between opposite orientations. A relative lapse value retains the rank-one area term in that sector of the unsubtracted calculation. This result concerns the geometric transformation at a flat round reference tube. Full Hamiltonian reduction still requires the boundary evolution multipliers and the momenta conjugate to the independent embeddings.

### Reduced relative time and area pair

🟢 [Done] At fixed master momentum pull back the two-face strong trace form to matched $(\Psi,K)$ and matched geometrically dressed fluxes. Keep both boost angles and both time embeddings independent during the pullback. The mixed block has rank one, with potential $p_K\,\delta K$. In the left-minus-right orientation $p_K=r\Delta T/(10G_{\rm N})$ for the unsubtracted corner and $p_K=-3r\Delta T/(10G_{\rm N})$ with the matched flat isometric reference. Thus the surviving two-form in this sector is $\delta p_K\wedge\delta K$. It gives local Liouville densities $r/(10G_{\rm N})$ and $3r/(10G_{\rm N})$ in $(K,\Delta T)$, respectively, before any time matching or endpoint projection. [Exact pullback](experiments/einstein_relative_time_area.py)

The common dressed flux columns vanish at fixed master momentum even with the relative time retained. The densities are for the time–area pair. The physical flux density requires the bulk symplectic form, temporal junction constraints and endpoint conditions from the same action.

### Relative time with dynamical radiative momentum

🟢 [Done] For a sewn linear strong-constraint trace, let $q_j$ be smooth master configuration coordinates and $p_j$ their dual momenta. The induced trace is $K=\sum_j k_j q_j$ at the seam, from $K=\Psi'+3\Psi/r$. The radiative and time–area potentials combine to $\sum_j[p_j+C\Delta T k_j]\delta q_j$, where $C$ is the coefficient of the chosen reference prescription. The change of radiative momenta has unit Jacobian with the configurations and relative time held fixed. The pullback therefore has a null variation $\delta p_j=-C k_j\delta(\Delta T)$, and both common dressed flux columns remain zero. This is exact in the linear block. The symbolic check uses two regular modes $r^3,r^5$ with seam coefficients $6,8$ at radius one. [Radiative and time–area check](experiments/einstein_radiative_time_area.py)

The earlier separate time–area pair describes the restriction at fixed radiative momentum. With radiative momentum included the area coordinate belongs to the radiative configuration space, so the extra term shifts its momentum. To classify the joint null variation, apply it to the time-link Hamiltonian and the embedding momentum constraints before computing a quotient measure.

### Hamiltonian preservation of the relative-time direction

🟢 [Done] In the two-mode radiative truncation, with canonical momentum $P=p+T v$ for relative time $T=\Delta T$ and $v=C\,dK$, the bare kinetic term is $(P-Tv)^TM^{-1}(P-Tv)/(2\kappa)$. Here $M$ is the positive Gram matrix of the radial profiles on the uncut interval. With the primary condition $p_T=0$, its preservation gives $v^TM^{-1}(P-Tv)/\kappa=0$. The bracket of the two conditions has magnitude $v^TM^{-1}v/\kappa>0$. The Dirac density cancels the integration Jacobian in $T$. Eliminating $T$ yields a kinetic Hessian of rank one in this two-mode example, while both canonical radiative coordinates remain in the symplectic form. Both reference prescriptions give this result. [Hamiltonian preservation check](experiments/einstein_relative_time_hamiltonian.py)

If the full Hamiltonian preserves the relative-time null direction and agrees with the reference kinetic energy at $T=0$, its kinetic part in bare momentum coordinates requires the correction $T p^TM^{-1}v/\kappa+T^2v^TM^{-1}v/(2\kappa)$. Match these two coefficients and the primary embedding condition to the full boundary action before assigning the physical classification. The rank loss is for the bare kinetic model with the stated primary condition.

### Radial refinement of the relative-time kinetic coefficient

🟢 [Done] The coefficient $v^TM^{-1}v/\kappa$ in the required kinetic completion is the squared dual norm of $C K/\sqrt{\kappa}$ on the regulated radiative kinetic space. The free radial kinetic norm is $\int |\Psi|^2dr$. At seam radius $R$, take $\Psi=h x(1-x^2)^3$ on $|x|\leq1$, with $x=(r-R)/h$, and extend by zero. This profile is $C^2$, vanishes outside the seam neighborhood, and has $K=\Psi'(R)+3\Psi(R)/R=1$. Its squared norm is $2048h^3/45045$. A space containing this direction gives $v^TM^{-1}v/\kappa\geq45045 C^2/(2048\kappa h^3)$. Hence the sharp trace is unbounded on the continuum kinetic space. This lower bound uses the profile width and makes no rate claim for a specific lattice or polynomial cutoff. [Refinement calculation](experiments/einstein_relative_time_refinement.py)

🟠 [Next] Derive the relative-time coupling and its quadratic completion in a single geometric regulator before removing the radial cutoff. A fixed-width averaged trace has the square-integrable representative $-w'(r)+3w(r)/r$ when $w$ vanishes at the collar endpoints. For a parabolic collar its derivative contribution has squared norm $3/(2h^3)$. The prescribed half-width $1/8$ applies to the moving curvature source. Deriving a corresponding averaged relative-time term from the action is a distinct step. Track the leading cutoff sensitivity in the sharp prescription and compare any cancellation in the Hamiltonian before assigning a finite packet density.

### Fixed-width relative-time collar controls

🟢 [Done] For the normalized parabolic weight $w$ at $R=1$ and half-width $h=1/8$, the averaged induced trace has representative $-w'+3w/r$. Integration by parts gives the squared norm $\int[(w')^2+6w^2/r^2]dr=796.994548078$. This gives the quadratic Hamiltonian curvature after multiplication by $C(R)^2/\kappa$ with the temporal charge coefficient held fixed at the central sphere.

Averaging the entire thin-sphere time–area potential with a common relative time instead keeps $C(r)/C(R)=r/R$ inside the average. Its representative is $(-r w'+2w)/R$ and its squared norm is $3/(2h^3)+9/(2R^2 h)=804$ in the same units. Both prescriptions have the same leading sharp-width divergence and different finite-width coefficients. The radius-weighted average follows from superposing the linear thin-sphere potentials. Whether the original single-tube ADM action yields either prescription requires a separate derivation. [Symbolic collar comparison](experiments/einstein_relative_time_collar.py)

### Spatial support of the single-tube time coupling

🟢 [Done] Test the sharp and averaged traces using a $C^2$ master perturbation supported in $1/4\leq(r-R)/h\leq1/2$, with $R=1$ and $h=1/8$. The sharp trace $K(R)$ vanishes. The parabolic average and its radius-weighted counterpart both respond. For the polynomial test profile the responses are $2.765617696\times10^{-6}$ and $2.615792411\times10^{-6}$. This test distinguishes the three functionals even when they use the same central radius and source width. [Support check](experiments/einstein_time_collar_support.py)

For the single-tube Einstein action with the collar source introduced as a potential of the instantaneous spatial metric and embeddings, the source changes the Hamiltonian. Its variation supplies no term linear in time derivatives, so the original unreduced corner potential remains supported at the tube. Thus the spatial collar on its own does not replace the sharp temporal pairing by either radial average. Constraint elimination may induce further terms and must be tested in the same regulator. The next comparison should retain the sharp coupling and its compensating Hamiltonian terms at finite radial cutoff, unless an action with a distributed temporal embedding is derived independently.

### Sharp temporal coupling at finite polynomial cutoff

🟢 [Done] Retain the central trace at $R=1$ and impose regularity at the center and a vanishing master profile at the outer radius $2$. Use nested profiles $r^{3+2j}(4-r^2)$ with $j=0,\ldots,N-1$. The exact rational Gram matrix for the radial kinetic norm and the trace vector $k_j=K_j(1)$ determine the finite-cutoff coefficient $C^2 k^TM^{-1}k/\kappa$. For $N=2,4,8,12,16$, the values of $k^TM^{-1}k$ are $23.2170982361$, $55.2591919462$, $211.890122087$, $440.630565476$, and $1070.68031659$. They increase with refinement. No continuum power law is fitted to these orders. The curvature source collar remains a separate spatial prescription. [Exact cutoff calculation](experiments/einstein_sharp_time_cutoff.py)

🟠 [Next] Use these finite matrices to compare the mixed relative-time and momentum column and the relative-time diagonal from the original ADM link action. Gauge completion requires agreement with both $C M^{-1}k/\kappa$ and $C^2 k^TM^{-1}k/\kappa$ in these coordinates. Evaluate the constraint determinant at each cutoff before attempting to subtract a divergent coefficient or normalize a flux packet.

### Bulk ADM kinetic comparison at fixed source width

🟢 [Done] Keep the curvature-source half-width $1/8$ and test the quadratic kinetic link on the linear strong ADM constraint surface, with the spatial source held in its original potential. Use the unsubtracted radial frame with zero mean time displacement and zero boost representatives. For $T=\Delta T$, matched dressed fluxes give $a_{L,R}=F_a\mp3T/r^2$ and $b_{L,R}=F_b\pm T/(2r^2)$. Evaluating the oriented DeWitt endpoint polynomial gives $B_L-B_R=-12rF_bT$ after factoring out the usual Einstein and harmonic normalization. The two $T^2$ terms cancel. At fixed dressed flux and bare radiative momentum there is no mixed radiative-momentum and relative-time term from the DeWitt bulk kinetic link. [Cutoff comparison](experiments/einstein_relative_time_adm_cutoff.py)

At polynomial orders $2,4,8,12,16$, the missing pure time Hessian in this sector, in units $C^2/\kappa$, is $23.2170982361$, $55.2591919462$, $211.890122087$, $440.630565476$, and $1070.68031659$. The required mixed column is also nonzero. In the conditional model with prescribed dressed flux and primary $p_T=0$, the Dirac determinant cancels the secondary delta Jacobian exactly at each cutoff. The reduced Hamiltonian still differs by $-(d-v^TM^{-1}P/\kappa)^2/(2A)$, where $d$ is the restored linear flux coefficient and $A=v^TM^{-1}v/\kappa$. Hence a unit conditional constraint factor alone does not establish the Hamiltonian cancellation.

🟠 [Next] Derive the contribution of the moving tube evolution multipliers and independent embedding momenta from the original boundary action. Test their mixed and diagonal columns and the joint constraint determinant. The bulk comparison fixes which coefficients must be supplied by those terms or by eliminating their constraints. The conditional determinant above keeps fluxes fixed and leaves the full divergence and packet comparison open.

### Tilted time multiplier and independent embedding momenta

🟢 [Done] At fixed curvature-source half-width $1/8$, isolate the temporal block of the tilted junction. The normal part of the boundary evolution contracts $(L\cosh\eta,L\sinh\eta)$ with the two mean-curvature traces. At the round orthogonal reference its linear lapse charge is the unreferenced mean-curvature energy $E$. With independent temporal momenta the link contains $\pi_L\Delta_{\rm link} T_L-\pi_R\Delta_{\rm link} T_R-\Delta t\,L(E_L-E_R)$. The coefficient of the common lapse is the oriented energy jump. Before matching the traces, $\Delta K=0$ and $\Delta E=0$ determine the two metric trace matches, with determinant $3/(5G_{\rm N})$. Appending $\Delta E=0$ to two already imposed metric matches duplicates a row and makes a putative full constraint determinant singular. [Multiplier check](experiments/einstein_tilted_time_multiplier.py)

In the conditional temporal block with independently supplied same-cut and common-clock conditions, use the two momentum definitions $\pi_i+E_i=0$. The determinant of their four-row Poisson matrix is one and the temporal coordinate Jacobian has magnitude one. The direct temporal lapse term at fixed multiplier and trace has zero mixed radiative-momentum and relative-time derivatives and zero pure time Hessian. The required kinetic coefficients from the sharp trace remain nonzero at all five cutoffs. This conditional computation fixes the independent row choice and normalization in the temporal block. It does not determine the geometric time-matching row or the mixed determinant with the tangential shift, boost and unreduced bulk constraints. In particular it cannot establish cancellation of the cutoff-dependent Schur complement generated by their joint elimination.

### Joint tensor check with independent lapse-charge row

🟢 [Done] In the three-link unreduced tensor control, replace the master trace jump by the common-lapse charge jump at fixed area trace. Keep the half-width-$1/8$ collar, two proper shift rows on each face, and the independent temporal, tangential and boost coordinates and momenta. The replacement rescales the Poisson determinant by $0.6^2$ in the control units $G_{\rm N}=1$. The constraint delta Jacobian cancels the corresponding density rescaling. At polynomial orders two and three the joint Poisson matrix has rank 28. The auxiliary Gaussian control gives log determinant differences below $5.7\times10^{-14}$ and log amplitude differences below $1.6\times10^{-13}$ between the bordered integral and direct pullback. [Joint check](experiments/einstein_joint_adm_time_control.py)

Removing the auxiliary kinetic quadratic leaves eight and ten negative momentum directions at the two orders, with lowest eigenvalues close to $-1/2$ on the homogeneous allowed momentum subspaces at fixed metric and frame coordinates. Thus the physical real Euclidean momentum integral diverges within this control even after removing the redundant row. The joint constraint determinant does not remove these allowed directions. This is a contour obstruction in the weak tensor regulator, a separate issue from the sharp-trace coefficient. The auxiliary Gaussian uses specified frame matching and gauge conditions, and it cannot establish a physical relative-time Schur complement. A boundary-compatible strong momentum basis or a contour derived from the Lorentzian action is needed for the physical determinant and the mixed and diagonal coefficient comparison.

Reproduce the two orders from the repository root with:

    PYTHONPATH=experiments python3 -B -c 'from einstein_joint_adm_time_control import check; check(projected_gauge=True, order=2, charge_match=True); check(projected_gauge=True, order=3, charge_match=True)'

### Lorentzian momentum subintegral in the joint tensor regulator

🟢 [Done] Keep the independent lapse-charge row and the same half-width-$1/8$ source. Restrict the original ADM momentum quadratic to the allowed homogeneous directions at fixed metric and embedding coordinates. On the real Lorentzian momentum axis, use $e^{-i\Delta t H}$ with the Abel factor $e^{-\varepsilon\|p\|^2/2}$. For a nonsingular restricted kinetic matrix $D$ the normalized per-link scalar factor has modulus $|\det(\Delta t D)|^{-1/2}$ and phase $-\pi\,\operatorname{sig}(D)/4$. The calculation uses the orthonormal coordinates of the control, with $dp/\sqrt{2\pi}$ per coordinate. At orders two and three and $\Delta t=1/3$, the restricted dimensions are 32 and 40 and the signatures are 16 and 20. The log moduli are $22.6749804$ and $27.9961958$. The phases are $-4\pi$ and $-5\pi$. The regulated products approach these values at three positive damping strengths. [Joint tensor control](experiments/einstein_joint_adm_time_control.py)

The real Euclidean momentum divergence at these orders is therefore compatible with a finite Lorentzian Fresnel factor on each fixed-coordinate slice. The two tested orders even give different signs under the specified normalization. This is a momentum subintegral. The physical amplitude still needs the configuration and embedding integrals, the constraint-induced densities and a common phase prescription for the cut and uncut geometries. The existing three-link auxiliary Gaussian comparison does not supply those factors. The mixed relative-time coefficient and its Schur complement remain untested in the original full action.

### Lorentzian phase of the joint time-link control

🟢 [Done] Assemble the real quadratic action with the original DeWitt momentum block, the existing auxiliary configuration Hessian, and the oriented canonical time links. Hold the curvature collar half-width at $1/8$. Use the independent lapse-charge row and the specified frame matching. Compare the Fresnel integral bordered by all control constraint multipliers with its direct symplectic pullback. The bordered constraint sector adds one positive and one negative direction per independent row, so it contributes zero net signature. The calculation includes the Poisson density on the bordered side and the pulled-back Liouville density on the reduced side. At orders two and three on three links, both descriptions give signatures $54$ and $66$, respectively. The maximum complex log Gaussian factor gap is $1.91\times10^{-10}$, and the maximum curvature-source quadratic gap is $2.14\times10^{-14}$. [Joint phase calculation](experiments/einstein_joint_adm_time_control.py)

The phase calculation excludes endpoint packet weights and retains the auxiliary configuration Hessian and previously specified time matching. It checks two integration orders for the same constrained Lorentzian control. The physical relative-time Schur complement requires the original geometric configuration Hessian and a link action with independent time embeddings prior to physical time matching.

### Einstein spatial Hessian and independent times in the joint tensor links

🟢 [Done] Replaced the identity configuration Hessian in a separate open-time run with the quadratic spatial Einstein action including its radial Gibbons–Hawking–York endpoints. In the ball and shell separately, radially foliate the spatial slice and expand $N_r\sqrt q (R[q]+k^2-k_{AB}k^{AB})$ at unit temporal lapse. Let $H,b,K,d$ be the radial, mixed, angular trace and trace-free tensor amplitudes in the orthonormal spherical basis. With $U=rK'$ and $V=rd'$, the angular integral of the quadratic coefficient, divided by $I_Y$, is
$$
\tfrac12(U-H)^2+6(U-H)b-3V^2+12V(b-d)+2H(K+3d)+6b^2-6d^2 .
$$
The angular expansion reproduces the earlier spatial Regge–Wheeler gauge result when $b=d=0$. The Hamiltonian uses the negative spatial curvature term. With canonical coordinates built from the Cartesian Gram matrix divided by $\pi$ and $G=1$, its coefficient is $-1/16$ and the DeWitt kinetic Hessian is $32D$. Both sides use the same polynomial integration rule. [Spatial derivation](experiments/einstein_tensor_spatial_energy.py)

🟢 [Done] At collar half-width $1/8$, keep the two time coordinates and their conjugate momenta on each time slice, fix the common clock, match the two dressed fluxes and keep the other frame conditions of the joint tensor regulator. Use the unsubtracted charge, unit adapted lapse and vanishing adapted tangential evolution shift. In the slice Poisson matrix the 27 primary constraint and gauge rows have one null combination. Let $z$ denote its Hamiltonian vector normalized by $d(T_L-T_R)z=1$. For the quadratic Hamiltonian with Hessian $H_2$ the time direction gives the secondary row $z^T H_2$. The coefficient of $(\Delta T)^2/2$ along this lift is $z^T H_2 z$. The linear time–momentum coupling to a tangent momentum variation $u$ is $z^T H_2u$. The code evaluates the full mixed row on the fixed-clock tangent and checks a common regular TT profile with radial component $(1-r^2)^2(4-r^2)^2$. This probe has zero flux on the seam and outer boundary and master momentum 72 on the unit sphere in the canonical tensor units. The extra row gives a rank-28 bracket at each order. [Open-time link calculation](experiments/einstein_open_time_link.py)

| Tensor order | Time Hessian | Mixed coefficient for the TT probe | Log Dirac density per slice | Three-link inertia (positive, negative, near zero) |
|---:|---:|---:|---:|---:|
| 2 | 430.817836 | −484.700377 | 42.9730505 | (151, 95, 10) |
| 3 | 1429.82738 | −790.436700 | 44.5023173 | (188, 118, 14) |

Completing the Lorentzian square in the allowed momenta at fixed configuration gives a different coefficient from the bare time Hessian. For the constrained momentum block $D$ and mixed row $b$, the Schur correction $b^TD^{-1}b$ is 430.6923474 and 1429.72553. The remaining curvatures are **0.12548834 and 0.10184998**. Evaluation along the stationary momentum lift gives the same residual without subtracting two large scalar numbers. The large growth of the bare coefficient cancels over these two orders. The residual is resolved at both cutoffs. These finite comparisons leave its continuum limit open.

The relative time enters as an auxiliary variable with a second-class partner in this truncation. Include the full finite constraint density on all four time slices and compare the bordered and reduced Abel-damped Lorentzian integrals. The absolute log-modulus difference stays below $3.1\times10^{-12}$ at damping $10^{-3}$ and $10^{-5}$. The norm of the projected proper-distance source in the near-zero subspace is below $9\times10^{-13}$ at both orders. At zero source their common log moduli rise from −17.8255 to 5.9200 and from −31.7416 to 1.7293, respectively. The nonzero sectors have Fresnel phases $-14\pi$ and $-17.5\pi$. Near-zero counts were checked with absolute eigenvalue thresholds $10^{-8}$ and $10^{-7}$ in the whitened coordinates. These are numerical inertia tests.

The spatial term is the original spatial action on a round tube. The boundary frame and bulk constraint rows still use the linear weak tensor prescription, with a finite set of proper smearings and the polynomial spaces of the control integral with free temporal endpoint integration. No endpoint wave packet enters these numbers. The allowed momenta cancel most of the bare time curvature while the absolute open integral retains sensitivity to Abel damping. Two finite tensor orders and residual null directions leave the physical continuum cancellation unresolved. In particular the polynomial master cutoff and the weak Cartesian tensor cutoff define different subspaces. Their coefficient sequences cannot be subtracted mode by mode. A trial at tensor order one fails the existing exact outer-shell lapse–flux identity before the link is assembled. The proper-distance source includes the linear displacement of the collar spheres from the central sphere. Its Abel-regulated quadratic response agrees in the bordered and reduced calculations at both reported cutoffs.

🟢 [Done] The following null-space reconstruction identifies the static gauge histories admitted by the free endpoints. The subsequent common-mesh comparison carries their gauge measure into the finite Lorentzian amplitude. Reproduce the spatial and time-link checks with `python3 -B experiments/einstein_tensor_spatial_energy.py` and `python3 -B experiments/einstein_open_time_link.py`.

### Origin of the null modes, relative-time refinement and same-state composition

🟢 [Done] Construct the spatial shifts $W=f(r^2)Qx+g(r^2)Yx$ separately on each face. The polynomials vanish at the seam and, on the outer shell, at the outer wall. Take their symmetrized gradients in the original Cartesian tensor basis, impose the existing primary rows and repeat the surviving metric variations unchanged on every time slice. At orders two and three these spaces have dimensions 10 and 14. All principal-angle cosines against the measured near-zero eigenspaces are one within $10^{-7}$. Endpoint metric evaluation has full rank on each space. Thus these are static residual proper spatial gauge histories admitted by the free endpoints. Fixing both endpoint metrics removes every one of them. [Gauge generator reconstruction](experiments/einstein_residual_spatial_gauge.py)

🟢 [Done] Independent radial refinement of the stationary time Hessian uses shifted Legendre polynomials in $r^2$ spanning the same Cartesian tensor families. At fixed configuration, whiten the spherical radial and angular momentum components by QR quadrature, restrict the DeWitt inverse to the two shift tests and projected trace gauge, and form the interface flux compliance. For a unit relative time the dressed flux condition fixes the bare jump $u=(-6,1)/16$. The remaining time curvature is $u^T(S_L+S_R)^{-1}u$, with $S_i$ the conditional flux compliance. This reproduces both full-link Schur residuals. At $N=16,32,64,96,128$ the residual is $0.02848273,0.01496229,0.00766207,0.00514791,0.00387579$. Extending each of the three proper smearing families to $N-1$ tests per side gives $0.02857723$, $0.01522035$, $0.00787694$, $0.00531499$, and $0.00401085$ at the same five orders. Its largest relative change under twelve additional quadrature points is below $5\times10^{-9}$. The collar half-width is $1/8$ throughout. Only the momentum Schur coefficient is refined to these high orders. [Refinement and quadrature checks](experiments/einstein_time_schur_refinement.py)

A free-intercept fit $A+B/N+D/N^2$ using $(24,32,48,64)$ gives $A=-1.34\times10^{-6}$, and using $(48,64,96,128)$ gives $A=-1.03\times10^{-6}$. The fixed-smearing sequence supports decay approximately as $0.50/N$ in this radial regulator. These fit shifts measure sensitivity to the fit window. They do not bound the physical continuum residual under other time or boundary prescriptions.

🟢 [Done] In the radiative sector, use a normalized product Gaussian on the private interior master coefficients and the existing trace polarization for the endpoint flux packet with center $(2,-3)$ and width $0.2$. Use this preparation at both temporal ends. For each cut face, integrate private histories first with the geometric spatial action and the proper-distance source. Integrate the shared two-component trace history once. Carry the free-propagator mass determinant and its Lorentzian phase through the same composition. The independently assembled full-domain master kernel uses the same field space and endpoint wavefunctions. For three links at orders two through four and source strengths $0,\pm0.1$, the largest absolute deviation of the complex amplitude ratio from one is below $1.1\times10^{-10}$. This comparison uses a declared flux map and a unit precision for the interior packet arguments in the specified coordinates. [Lorentzian packet comparison](experiments/einstein_endpoint_packet_composition.py)

🟢 [Done] Also compare the weak ADM links directly to a single global Cartesian tensor polynomial on $[0,2]$ with no seam variables. Prepare flat configurations at both temporal endpoints, use the same three-link evolution and signed proper-distance curvature source, and preserve the marked probe sphere and outer wall in the global proper smearings. The distributional endpoint normalization and source-independent determinants cancel in $Z[j]/Z[0]$. Both endpoint-restricted Hessians have zero measured nullity at the two orders. For $j=0.1$ the deviation of the cut-to-uncut ratio of these normalized amplitudes from one is 0.0548363 at order two and 0.0757790 at order three. The cut and uncut source susceptibilities are respectively $(46.14015,35.17151)$ and $(52.97409,37.81466)$. Independent piecewise tensors and a single global polynomial give different finite approximation spaces even at the same named order. Thus this direct weak comparison fails to match at these cutoffs. The agreement of radiative packet amplitudes and the small time Schur residual do not resolve this discrepancy. [Single-domain ADM endpoint test](experiments/einstein_uncut_endpoint_response.py)

### Matched radial mesh and the geometric junction

🟢 [Done] At collar half-width $1/8$ and unit elapsed time, assemble the unreduced linear quadrupole ADM action on $[0,2]$ with the marked sphere at $r=1$. Use uniform radial cells and quartic splines in $r^2$ for the four regular Cartesian tensor coefficients of both the metric and momentum. The uncut chart uses one $C^1$ space. The cut chart starts with independent face coefficients. Matching their values and first derivatives gives precisely the uncut approximation space. Use the same global proper shift and lapse test functions in both charts, assembled by restriction on each face. The shifts vanish at the marked sphere and outer wall. The lapse and its first derivative vanish there. Use the same proper-distance curvature source, including the displacement of the collar, and three real Lorentzian time links. [Bulk, source and time-link assembly](experiments/einstein_matched_mesh_sewing.py)

For the retained proper shift rows $S$, pair $Sp=0$ with $Sq=0$ in the radial Gram metric. The Faddeev–Popov determinant is $\det(SS^T)$. The source is orthogonal to these shift directions to relative tolerance $10^{-7}$. The numbers of independent shift rows on the four meshes are 10, 18, 34 and 66. For orthonormalized configuration and momentum rows $C_q,C_p$, the integrated Dirac density is $|\det(C_q C_p^T)|$. It equals the absolute determinant of the pairing of their null-space bases, which cancels the Jacobian to canonical momenta. In the cut frame calculation the matched bare momentum traces leave two dressed flux equations proportional to $6\Delta T-2\Delta\eta$ and $-\Delta T+\Delta\eta$. Together with the tangential match and the common frame gauge these fix the frame displacements. The additional Dirac factor and the ordinary frame constraint Jacobian both equal $1/64$ in the specified frame coordinates. Their ratio is one. [Frame rows and mixed Poisson brackets](experiments/einstein_matched_mesh_frames.py)

The flat metric configuration at both endpoints reproduces the earlier state for the source response. Define $R(j)=(Z_{\rm cut}[j]/Z_{\rm cut}[0])/(Z_{\rm uncut}[j]/Z_{\rm uncut}[0])$. The table gives $|R(0.1)-1|$. The geometric column uses the same local trial and test functions, with only the induced trace, energy, dressed flux and embedding junction conditions from the independent-time calculation. It includes the relative-time secondary constraint. Its nonsingular finite Dirac determinant is independent of the applied linear source and cancels in the normalized response. The separate susceptibility columns use $Z[j]/Z[0]=\exp(ij^2\chi/2)$.

| Radial cells per side | Uncut $\chi$ | Geometric cut $\chi$ | $C^1$ junction gap | Geometric junction gap |
|---:|---:|---:|---:|---:|
| 1 | 46.83427 | 51.32331 | below $10^{-14}$ | 0.022445 |
| 2 | 52.26195 | 85.45882 | $7.11\times10^{-15}$ | 0.165794 |
| 4 | 43.89660 | 43.93119 | $5.83\times10^{-13}$ | 0.000173 |
| 8 | 69.86532 | 22.01742 | $3.98\times10^{-13}$ | 0.238669 |

🟢 [Done] Compare the absolute complex Fresnel amplitudes at $j=0$ and $0.1$ under conforming sewing. Over the four meshes the largest $|Z_{\rm cut}/Z_{\rm uncut}-1|$ is below $5.8\times10^{-10}$ for the flat endpoint kernel and $3.8\times10^{-8}$ for a normalized, zero-centered unit Gaussian in the physical metric Gram norm at both ends. The Gaussian is an additional preparation chosen for this check. The endpoint flux packet centered at $(2,-3)$ requires a separate state map. The conforming equality holds at finite cutoff by equality of the assembled field spaces. It checks the measure, phase and source implementation.

### Source coupling and independent radial and temporal refinement

🟢 [Done] Compare the full constrained tangent spaces in the same face Gram coordinates. The primary geometric rows vanish on the conforming tangent space to numerical precision. The relative-time secondary row restricts that space by one dimension on every mesh. Thus the net difference of six canonical pairs describes a dimension count. Relative to the intersection there are 13 geometric directions and one conforming direction. The jumps of metric and momentum values and first derivatives together with relative time have rank 13 on the geometric complement, so these traces resolve all its directions.

Project the source covector onto the Gram-orthogonal geometric complement of the intersection. There is one directly sourced linear combination and a 12-dimensional source kernel within this complement. Its Gram norms at 1, 2, 4 and 8 cells per side are 1.62504, 1.52520, 2.82220 and 1.95150. The jump components are metric values and metric derivatives. The momentum jumps and relative time vanish in this direct projection. At eight cells, the normalized derivative traces in the Cartesian coefficient order $(YI,Q,x(Qx)^T+(Qx)x^T,Yxx^T)$ are $(-0.525,-1.425,0.985,-0.241)$ with derivatives taken in $s=r^2$. Each trace covector is divided by its ambient Gram norm. These numbers describe the Gram representative of the direct source, with dynamical mixing still present in the inverse time-link operator. The excluded conforming direction has direct source overlap below $3	imes10^{-15}$. [Constraint and source projections](experiments/einstein_matched_mesh_frames.py)

🟢 [Done] Keep the flat endpoint configurations, collar half-width $1/8$, elapsed time one and the residual gauge and frame measure prescription. Vary the radial mesh and number of time links independently. The table gives the gap $|R(0.1)-1|$ for the geometric junction. Source-independent determinants cancel in this ratio.

| Radial cells per side | 3 links | 6 links | 12 links |
|---:|---:|---:|---:|
| 1 | 0.022445 | 0.010928 | 0.006946 |
| 2 | 0.165794 | 0.317478 | 0.211747 |
| 4 | 0.000173 | 0.065881 | 0.092960 |
| 8 | 0.238669 | 0.153754 | 0.128605 |

The conforming normalized gap stays below $2	imes10^{-12}$ in all twelve comparisons. At 12 links the uncut susceptibilities at four and eight cells are 38.19335 and 69.81555. The small gap at four cells and three links is unstable under time refinement, and the spatial continuum extrapolation remains unresolved. Reproduce with `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B experiments/einstein_matched_mesh_sewing.py --cells 1 2 4 8 --steps 3 6 12`.

### Smooth ADM variation and dynamical boundary response

🟢 [Done] Vary the round reference tube with a single smooth identification and a single evolution vector across the seam. For the Einstein action with its timelike Gibbons–Hawking–York term, the on-shell tube variation at fixed embedding is proportional to $(K^{ab}-K\gamma^{ab})\delta\gamma_{ab}$. The induced metric and its variation agree on both faces and the outward normals have opposite signs, so these two terms cancel pointwise. In Hamiltonian form the variation against common lapse and shift multiplies the sum of oriented surface energy and momentum densities, which vanishes on the smooth seam. Moving the artificial cut smoothly displaces both integrations by the same strip with opposite signs. The bulk source is integrated once over the collar, including its proper-distance displacement. In the corner polarization used here the paired area variations multiply the jump of the normal-frame boost, which is fixed under smooth variations. These inward and outward terms leave the uncut variational equation on the common histories.

For the broken primary rows $C$, the relative-time variation is $v=JC^T u$ with $CJC^T u=0$ and $\delta\Delta T(v)=1$. Its secondary row is $v^T H$ for the quadratic Hamiltonian Hessian $H$. At fixed relative boost, the dressed radial and tangential flux constraints require the bare jump to vary by $(-6,1)/16$ along $v$. The numerical constraint calculation verifies this identity and the nonzero discontinuity along $v$. Smooth momentum matching forbids it. Consequently, varying the broken action along $v$ and then restricting its secondary row to smooth histories imposes an extra condition on one linear combination. Varying the smooth action directly admits only smooth tangent variations and contains no independent equation from $v$. This argument applies to the linearized smooth identification and the stated boundary polarization. [Primary null vector and preservation check](experiments/einstein_matched_mesh_frames.py)

🟢 [Done] Keep the collar half-width at $1/8$ and the flat endpoint state. Invert the constrained Lorentzian Hessian against the same source covector. At four, eight, twelve and sixteen cells per side and six time links, the per-unit-source peak norms of the normalized momentum traces are 12.17, 28.29, 64.50 and 111.17. The corresponding normalized relative-time peaks are 0.873, 1.019, 1.241 and 1.420. Both channels have zero direct projection. In the face Gram metric the components of the driven boundary history perpendicular to the directly sourced metric axis carry between 0.99883 and 0.99982 of its norm across those meshes. This measures dynamical mixing in the regulated coordinates. [Driven history](experiments/einstein_matched_mesh_frames.py)

🟢 [Done] At six time links the flat-endpoint response continues to change with radial refinement. The table uses the signed susceptibility $Z[j]/Z[0]=\exp(ij^2\chi/2)$ and the complex normalized amplitude gap at $j=0.1$.

| Radial cells per side | Uncut $\chi$ | Geometric cut $\chi$ | Geometric gap |
|---:|---:|---:|---:|
| 4 | 40.45031 | 53.62897 | 0.065881 |
| 8 | 69.54595 | 38.76479 | 0.153754 |
| 12 | 93.72281 | 18.93730 | 0.371753 |
| 16 | 113.26343 | −1.14466 | 0.564273 |

The conforming cut-to-uncut gap at the same meshes stays below $1.3\times10^{-11}$. This tests the finite-dimensional equality of the smooth variations and amplitude assembly. The geometric gap grows over these four meshes. The uncut-only extension at 24 and 32 cells gives susceptibilities 149.92090 and 185.64079, so the reference sequence has yet to stabilize. Reproduce the extension with the same command and `--cells 24 32 --steps 6 --uncut-only`. A continuum statement about the gap requires a converged uncut response. The calculation uses QR to evaluate the determinant of the shift Gram matrix without forming its normal equations. Reproduce with `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B experiments/einstein_matched_mesh_sewing.py --cells 4 8 12 16 --steps 6`.

### Uncut spectral response and independent constraint probes

🟢 [Done] With flat temporal endpoints and collar half-width $1/8$, the source in the uncut time grid has exactly one Dirichlet sine component. The forward difference maps this sine to a link cosine with singular value $2\sin(\pi/(2N_t))$. Diagonalize only the coupled metric–momentum Hessian $H$ of that block, using the same constrained radial trial space. The signed contribution of an eigenpair $(\lambda_i,u_i)$ is $|u_i^T d|^2/\lambda_i$ for the normalized time source $d$. The six-link block reproduces the previous full-link susceptibility to within $10^{-6}$ at every tested mesh.

| Radial cells per side | Six-link $\chi$ | Six-link subtotal for $10^{-3}\leq|\lambda|<10^{-2}$ | Twenty-four-link $\chi$ |
|---:|---:|---:|---:|
| 4 | 40.4503 | −2.6305 | 37.4354 |
| 8 | 69.5460 | −1.5272 | 69.8954 |
| 16 | 113.2634 | 55.7245 | 112.8692 |
| 24 | 149.9209 | 85.3721 | 148.0343 |
| 32 | 185.6408 | 136.5256 | 182.2706 |

The six-link low band accounts for most of the increase. At 24 and 32 cells its largest terms are 56.98 and 60.65, with positive eigenvalues 0.0018274 and 0.0010953 and source overlaps 0.32269 and 0.25773. The prominent mode near eigenvalue 0.027 contributes about 49 from four to sixteen cells. Compare eigenvalue bands at fixed time spacing because the Hessian includes the time integration weight. Refining time to 24 links preserves large radial drift.

🟢 [Done] Probe the dominant modes in independently enriched proper test spaces. Use quartic shifts with one fewer continuity condition across each radial knot and quartic lapses with one fewer condition, keeping the same trace clamps at the marked sphere and outer wall. These spaces contain the original tests. Project onto their orthonormalized row spaces in the radial Gram metric. For the dominant 32-cell mode, the relative lapse and shift defects are 0.00206 and 0.000503. These are weak bulk checks with the existing homogeneous test boundary data. They leave the natural outer-wall variation and the effect of changing the actual constraint reduction unresolved. Reproduce with `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B experiments/einstein_uncut_spectral_response.py`.

### Dirichlet outer wall and enriched bulk constraints

🟢 [Done] Choose the Dirichlet ensemble on the timelike tube at $r=2$. The Einstein–Hilbert variation plus the timelike Gibbons–Hawking–York term cancels the normal derivative of the metric variation. The remaining wall term is proportional to $\sqrt{|\gamma|}(K^{ab}-K\gamma^{ab})\delta\gamma_{ab}$, with the overall sign set by the normal and metric variation convention. With the wall embedding, adapted lapse and tangential shift fixed, the two even quadrupole components of the induced angular metric must vanish. In the Cartesian coefficient notation they are $c=4A-B/2$ and $d=B/2$. This fixes the metric values at the wall. At finite cutoff restrict the history configuration space to the kernel of those two rows after the bulk constraints and retain all of the bulk-constrained momenta in the first-order Gaussian. The old calculation allows nonzero wall traces on the dominant low-band modes. The two wall rows vanish in the new calculation to numerical precision.

🟢 [Done] Keep flat temporal endpoints and the proper-distance collar half-width $1/8$. In a second Dirichlet calculation enlarge the actual lapse and shift trial spaces from $C^3/C^2$ to $C^2/C^1$ piecewise quartics, respectively, preserving their trace clamps. Rebuild both the constraints and their paired gauges. Check the mode residuals using one additional level of test-space enrichment. The imposed rows are eliminated by the constrained bases. The independent shift residual remains appreciable on the refined calculation, so the stronger constraints have yet to yield a verified bulk limit. The Galerkin projection uses the same tensor trial space, while derivatives of the enriched tests can lie outside it.

| Cells per side | Previous uncut susceptibility | Dirichlet wall only | Dirichlet and enriched | Enriched low-band subtotal |
|---:|---:|---:|---:|---:|
| 4 | 40.4503 | −113.8538 | −86.8871 | −121.9918 |
| 8 | 69.5460 | −82.3912 | −97.3679 | −106.1921 |
| 16 | 113.2634 | −38.3877 | 15.2913 | −77.6981 |
| 24 | 149.9209 | −1.7221 | 26.4080 | −29.8926 |
| 32 | 185.6408 | 34.0018 | 33.4416 | −40.0235 |

The table uses six time links and the previous band $10^{-3}\leq|\lambda|<10^{-2}$. The old dominant 32-cell mode has a relative wall defect of $1.92\times10^{-4}$ in the ambient Gram normalization. The new wall defect is below $3\times10^{-17}$ for the dominant modes. With enriched constraints the largest individual low-band contributions at 24 and 32 cells are −121.73 and −122.04. The signed subtotal gives no steady positive growth under this change of boundary conditions and constraint spaces. The independent lapse and shift defects for the dominant enriched 32-cell mode are $2.11\times10^{-5}$ and $3.59\times10^{-2}$. These use a stronger probe space than the previous baseline defects. At 24 time links the enriched susceptibilities at 24 and 32 cells are 37.8964 and −0.0467, confirming that the six-link comparison alone gives no stable limit. Reproduce with `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B experiments/einstein_uncut_spectral_response.py --steps 6 24 --fix-wall --enriched`.

### Compatible Dirichlet tensor and constraint spaces

🟢 [Done] In the four Cartesian tensor coefficients use continuous piecewise quartics in $s=r^2$, with $C^2$ quartic lapse smearing $f(s)Y$ and $C^1$ quartic shift smearings $v(s)Qx$ and $v(s)Yx$. In the coefficient order $(YI,Q,x(Qx)^T+(Qx)x^T,Yxx^T)$, the lapse operator $\partial_i\partial_j(fY)-\delta_{ij}\Delta(fY)$ has coefficients
$(-12 f'-4s f'',2f,4f',4f'')$. The Lie gradients of the two shifts have coefficients $(0,2v,2v',0)$ and $(2v,0,2v,4v')$. Each coefficient is continuous and of degree at most four. The lapse sends its generator into the momentum space. At the Dirichlet wall the shifts preserve both angular metric rows since $v(4)=0$. Keep the wall metric fixed at all time slices, retain all constrained momenta, and use the same curvature collar of half-width $1/8$ and flat endpoints. The quadrature check reconstructs every generator in the tensor basis before reduction. The scalar-shift bracket and the wall trace of the shift image are checked independently.

🟢 [Done] Through 32 radial cells per side the largest relative generator reconstruction defect is below $3.2\times10^{-15}$. In orthonormal row coordinates the scalar-shift bracket norm is below $2.6\times10^{-9}$ and the shift image preserves the normalized Dirichlet rows to below $10^{-13}$. At 32 cells and six time links, an independent $C^1$ lapse and $C^0$ shift probe gives dominant-mode residuals $2.25\times10^{-5}$ and $2.75\times10^{-3}$. With the preceding $C^1$ tensor space the corresponding residuals were $2.11\times10^{-5}$ and $3.59\times10^{-2}$. The shift residual decreases by a factor of about 13. The lapse residual remains of the same order.

| Cells per side | Six-link susceptibility | Twelve-link susceptibility | Twenty-four-link susceptibility |
|---:|---:|---:|---:|
| 4 | −75.5113 | −55.0722 | −50.9906 |
| 8 | −58.4911 | −38.6412 | −34.7027 |
| 16 | −20.1075 | −1.5603 | 2.0604 |
| 24 | 19.6219 | 36.8284 | 40.1218 |
| 32 | 59.7329 | 75.5880 | 78.5515 |

At six links, the largest negative mode contributes about −122 at both 24 and 32 cells. The subtotal from $|\lambda|<10^{-3}$ grows from 8.19 to 75.55. The total drifts strongly with radial refinement even at 24 links. The condition for a continuum cut comparison has yet to be met. Reproduce with `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B experiments/einstein_uncut_spectral_response.py --cells 4 8 16 24 32 --steps 6 12 24 --fix-wall --enriched --compatible`.

### Radial profiles and the marked-sphere smearing conditions

🟢 [Done] Keep the outer Dirichlet wall, flat temporal endpoints, compatible tensor quartics, and the collar half-width $1/8$. At six time links count modes with $|\lambda|<10^{-3}$, sum their signed source contributions, and resolve the three largest absolute terms. Evaluate radial fractions of the metric and momentum Gram norms separately over $[0,7/8)$, $[7/8,9/8]$ and $(9/8,2]$. The meshes align these boundaries with radial knots. Compute the overlap with the time-normalized source and evaluate the constraint residuals in the independently enriched probe spaces.

Release the internal sphere clamps on the lapse and shift smearings while retaining their outer-wall clamps, reconstruct the constraints and gauges, and keep the source anchored at the original sphere. This is a sensitivity control. For a shift that moves the marked sphere, the radial displacement prescription with zero displacement at the anchor omits the transformation of the anchor itself. The released shifts have nonzero projection against the retained source. The resulting amplitude depends on how that source is represented after choosing a gauge.

| Cells per side | Six-link tiny-band count, clamped / released | Signed tiny-band subtotal, clamped / released | Six-link susceptibility, clamped / released | Twenty-four-link susceptibility, clamped / released |
|---:|---:|---:|---:|---:|
| 16 | 1 / 1 | $4.08\times10^{-9}$ / $3.42\times10^{-8}$ | −20.108 / −98.766 | 2.060 / −72.887 |
| 24 | 13 / 13 | 8.185 / 0.098 | 19.622 / −98.619 | 40.122 / −72.749 |
| 32 | 44 / 43 | 75.549 / 0.131 | 59.733 / −98.543 | 78.551 / −72.678 |

The sole 16-cell clamped mode has almost all its norm in the inner region and overlap $1.12\times10^{-6}$. At 32 clamped cells the three largest tiny-band terms contribute 7.070, 6.875 and 6.442. Their overlaps are 0.0840, 0.0797 and 0.0693. The largest has metric fractions $(0.540,0.172,0.287)$ and momentum fractions $(0.324,0.175,0.501)$. For the three modes, independent relative lapse defects range from 0.00524 to 0.00778 and shift defects from 0.00252 to 0.00493. With released clamps the largest 32-cell overlap falls to 0.00295. The relative projection of the source onto the shift row space changes from below $4\times10^{-10}$ to approximately 0.219. The released response is radially stable over the tested range at fixed time spacing, with distinct values at six and twenty-four links. The anchored response remains radially unstable. Reproduce both calculations with `python3 -B experiments/einstein_uncut_spectral_response.py --cells 16 24 32 --steps 6 12 24 --fix-wall --enriched --compatible --radial-modes`, adding `--release-seam-tests` for the sensitivity control.

### Curvature source with a moving anchor

🟢 [Done] Keep the collar half-width at $1/8$. For normal displacement $\zeta_0$ at the marked sphere, fixed proper-distance offsets give $\zeta(r)=\zeta_0-\frac12\int_1^r h(u)du$ at first order. The curvature source contains the combination $c+3d+2\zeta(r)/r$. Thus the completion adds $C\zeta_0$, where $C=48\int_{7/8}^{9/8}[1-64(r-1)^2]r^{-3}dr=8.152552512$. In the convention $\delta q=\mathcal L_Wg$, $\delta\zeta_0=-W^r(1)$. For the two shift families, the metric part of the variation is $C W^r(1)$, because $h=2\partial_r W^r$ and $c+3d=2W^r/r$ on a pure shift. The embedding contribution cancels it. Verify this identity for every shift test with and without the sphere clamps. The outer Dirichlet condition is retained.

Transport the original anchored metric histories to the metric gauge slice orthogonal to all released shift rows. Transport the sphere location by the same change of frame, with the anchored action and physical history coordinates pulled along. The flat endpoint configuration maps to itself. The completed source on the transported histories equals the original source. This checks the response for the same histories in both shift gauges. It does not define an independent joint ADM integral with embedding momenta.

The separately rebuilt released constraint system increases the number of independent shifts by two and independent lapses by two. Its bulk chart has four fewer canonical pairs before the wall restriction. Its raw susceptibility, from resetting the embedding to zero and using the smaller chart, is a control for changing the constraints and source prescription. Distinguishing these integrals requires the embedding charges and their endpoint state.

The maximum normalized generator-by-generator source residual is below $2.1\times10^{-16}$ through 32 cells per side. In the transported comparison at 8 and 16 cells with 6 and 24 time links the susceptibility gap is below $1.6\times10^{-13}$. Reproduce the transport with `python3 -B experiments/einstein_uncut_spectral_response.py --cells 8 16 --steps 6 24 --fix-wall --enriched --compatible --embedding-check --transport-embedding`.

At 48 time links the physical anchored susceptibilities at 16, 24 and 32 cells are 2.91538, 40.89549 and 79.24312. At 32 cells the change from 24 to 48 time links is 0.69166, while the change from 24 to 32 cells at 48 links is 38.34764. The independently released zero-embedding control yields −71.85521, −71.71719 and −71.64617 at the same cutoffs. The physical uncut reference has yet to stabilize. The conditional cut comparison remains open.

### Marked-sphere ADM Green forms and the common embedding integral

🟢 [Done] For the linearized scalar constraint $C[h]=\partial_i\partial_jh_{ij}-\Delta\operatorname{tr}h$, integrate $NC[h]$ twice by parts. With outward unit normal $n$, the boundary Green form is
$N n_i(\partial_jh_{ij}-\partial_i\operatorname{tr}h)-n_i(\partial_jN)h_{ij}+\partial_nN\operatorname{tr}h$.
For the shift, pairing $p^{ij}$ with $\mathcal L_W g_{ij}$ gives the boundary form $2W_i p^{ij}n_j$ and bulk term $-2W_i\partial_jp^{ij}$. These signs refer to the displayed Green identities. The sign in a differentiable Hamiltonian generator follows from its multiplier convention. At the unit sphere, divide out the common angular norm and suppress the common ADM normalization. With $N$ and $\partial_r N$ the two lapse amplitudes, and $u,v$ the radial and tangential shift amplitudes, the corresponding four trace coefficients with the common radial orientation are
$$(2(h-c)-2\partial_r c-12b,\ 2c,\ 2p_{nn},\ 12p_{nA}).$$
Here $h,c,b$ are the radial, angular trace and radial-angular quadrupole amplitudes, with $p_{nA}$ denoting the corresponding mixed momentum amplitude. The factor six in the tangential pairing is the quadrupole Laplacian eigenvalue in absolute value. The derivative of lapse represents a normal-frame boost and the corresponding area variation agrees with the linear corner pairing up to convention and common normalization. The lapse value represents a time displacement. The two shifts move the surface and its tangential identification. This uses the same unit sphere and collar of half-width $1/8$.

🟢 [Done] Verify both Green identities symbolically and the rank-four map on one-sided traces. For the common smooth identification the charges of opposite faces cancel. In the smooth common-frame sector introduce $(X,P)$ for these four frame changes with potential $P\cdot\delta X$. After matching, the common generators have zero total charge, so their constraints are $P=0$. The link factor has phase $P\cdot\Delta X-\Delta t\,\mu\cdot P$. With Fourier-normalized multiplier integration the delta function removes the canonical link phase. For a linear frame section $G X=0$, the Faddeev–Popov determinant $|\det G|$ cancels the configuration delta Jacobian. The resulting factor is one at every link. This conditional integral transports the flat endpoint preparation within the smooth matched sector.

On independent faces, pairing the bare one-sided lapse and shift charge rows with the bulk Poisson tensor gives rank two for the mixed block at two, four and eight radial cells on both sides. At eight cells its unit-row singular values are $(0.0422,0.00800)$ inside and $(0.0530,0.00907)$ outside. Appending independent canonical coordinates and imposing four commuting constraints $P+Q=0$ on these bare charges would therefore miss the mixed brackets. The calculation concerns the bare trace charges and leaves the full ADM constraint algebra with embedding and corner terms open. [Symbolic and finite-dimensional checks](experiments/einstein_marked_sphere_charges.py)

### Independent faces and the mixed Dirac measure

🟢 [Done] Keep the interior and exterior tensor coefficients and frame variables independent before imposing the junction. In the regulated round-tube model the Einstein corner potential contains $\sum_i\sigma_i A_i\delta\eta_i/(8\pi G)$, with $\sigma_i=(+1,-1)$ for the two faces. The time and tangential displacement terms pair with the oriented energy and tangential momentum. Absorb the orientation into the canonical frame momenta. With the existing model normalization the three face momenta obey
$$(P_T,P_X,P_\eta)_i=\sigma_i(-E_i,\ 9.6 b_{p,i}+0.6(\eta_i-T_i),\ 0.1 K_i).$$
The oriented corner form is used together with the bulk metric–momentum form. Match induced trace and energy, relative tangential position and boost, and the two dressed fluxes. Their frame-dependent shifts are $(6T-2\eta,-T+\eta)/16$. Keep the relative time independent at the primary stage. The primary mixed Poisson matrix has one null direction with nonzero relative-time variation. Preservation against the quadratic Hamiltonian gives the secondary row. The full second-class matrix uses both metric and momentum derivatives of the charges, plus the frame Poisson terms. [Tilt and multiplier conventions](experiments/einstein_joint_adm_time_control.py)

For the complete row matrix $C$ and bulk-plus-frame canonical Poisson tensor $J$, the finite measure is $\delta(Cz)\sqrt{\det(CJC^T)}\,dz$. In the orthonormal null basis $V$ of $C$, coarea divides the bracket factor by $\sqrt{\det(CC^T)}$. Check the resulting density independently against $\sqrt{\det(V^T J V)}$. Compare the common average-frame section with the section that sets the interior frame to zero. Translate the two frame positions together and include the compensating change $\pm0.6(\delta\eta-\delta T)$ of the tangential momenta. This map preserves the junction, the canonical link bilinear, the source and the flat endpoint lift. The Dirac density transforms with the determinant of the explicit tangent-coordinate map.

🟢 [Done] At collar half-width $1/8$ and flat metric and frame endpoints, independently reduce the time links in the two sections. At one through eight radial cells per side and three and six time links the susceptibilities agree within $1.2\times10^{-9}$. At eight cells and three links the coarea-adjusted log density in the average section and the Jacobian-transported density in the interior section are both $-12.436237$ in the reported coordinates. At $j=0.1$ the measured susceptibility agreement bounds the complex ratio of source-normalized amplitudes to within $6\times10^{-12}$ of one. These results concern the three-frame regulated junction with independently prepared faces and the stated flat endpoint coordinates. A separate normal embedding coordinate and its charge have yet to be represented in this model. [Mixed matrix, coarea and gauges](experiments/einstein_matched_mesh_frames.py)

### Independent radial coordinates and the ADM momentum generator

🟢 [Done] Use the canonical kinetic term on each face to vary a radial embedding coordinate $R_i$ independently. For a vector $W_i$ with unit radial quadrupole at the sphere, the bare metric changes as $q_i=\bar q_i+R_i\mathcal L_{W_i}g$. The coefficient of $\dot R_i$ in the bare bulk kinetic term is the differentiable ADM generator
$$G_i[W_i]=\int_i p_i^{ab}(\mathcal L_{W_i}g)_{ab}
=-2\int_i W_{i,a}\nabla_b p_i^{ab}+2\int_{\partial i}W_{i,a}p_i^{ab}n_b.$$
Use the same oriented surface momentum flux as in the marked-sphere Green identity. The outer-wall term vanishes for the chosen shift, and the center is regular. In the Gram-normalized quadrupole basis the two sphere terms are $\sigma_i1.6p_{nn,i}$. The sign of the constraint below uses $R_i$ as the coordinate shift, with the physical collar anchor displacement $-R_i$.

🟢 [Done] Put both $R_i$ and their momenta in the same finite time-link matrix as the existing mixed junction. The canonical extension keeps $\bar P_i=P_i+G_i$ as the momentum in the invariant chart. Pull the tensor Hamiltonian and junction rows back to the dressed variables, and impose $\bar P_i=0$ with two radial gauge rows. The source is the bare metric functional minus $C_iR_i$ on each face. Each $C_i$ is the integral of $48[1-64(r-1)^2]/r^3$ over that face's part of the half-width-$1/8$ collar. This cancels the variation of the bare source along each radial shift separately. Test the full bracket determinant, including the pullback of the old mixed rows and the new radial momentum and gauge rows, against the coarea-adjusted symplectic measure. The two radial sections fix $R_i=0$ or make it linear in the dressed metric. Both give $R_i=0$ at the same flat endpoints. Repeat each section in the average-frame and interior-frame gauges. This is a canonical extension of the existing regulated action with transported dynamics.

For 2, 4 and 8 radial cells per side and 3 and 6 links, the radial-section susceptibilities agree with their zero-embedding frame controls within $1.3\times10^{-9}$. The relative bulk-defect norm decreases from roughly 1.032 at two cells to 1.005 at eight. Reproduce with `python3 -B experiments/einstein_matched_mesh_sewing.py --cells 2 4 8 --steps 3 6 --radial-embedding`.

The ADM Green identity identifies the surface charge on the strong momentum constraint. On the actual weakly constrained tensor chart, the norm of the difference between the full generator and the surface charge is comparable to the norm of the charge itself. Thus the numerical phase-space integral uses the full differentiable generator. The surface-charge-only action for an independently moving geometric seam and its state still require the bulk momentum constraint and the embedding variation of the Hamiltonian. [Radial momentum and phase-space integration](experiments/einstein_radial_embedding_control.py)

### Flux-preserving momentum tests and the moving-tube action

🟢 [Done] For each independent face, add the volume part of the momentum constraint, computed as the smeared Lie-gradient pairing minus the oriented sphere charge. Use the two shifts generated by $(4-r^2)/3$ times $Y_{\rm cart}x$ and $Qx-Y_{\rm cart}x$. They give unit radial and half-unit tangential gradient amplitude at the marked sphere. Both vanish at the Dirichlet wall. Test the two other profiles with the same sphere values and radial factor $[(4-r^2)/3]^2$. The new momentum subspace is nested in the old one, and the joint map to the four oriented face fluxes keeps rank three in both frame sections. Equality of the ranks on nested spaces implies equality of the allowed flux images. In particular the tests permit the previously allowed nonzero radial and tangential fluxes.

| Cells per side | Targeted volume residual divided by radial flux | Independent residual divided by joint flux, before | Independent residual divided by joint flux, after |
|---:|---:|---:|---:|
| 2 | $<3\times10^{-15}$ | 1.1183 | 0.1252 |
| 4 | $<5\times10^{-15}$ | 1.0505 | 0.0721 |
| 8 | $<1.3\times10^{-14}$ | 1.0209 | 0.0447 |

The two inequalities summarize the results of both frame sections. The targeted cancellation follows from imposing the new rows. The independent profiles measure residual bulk divergence beyond those rows. This is a momentum subspace check. The previous complete phase-space integral still uses its original weak constraints. [Flux test implementation](experiments/einstein_radial_embedding_control.py)

🟢 [Done] Obtain the pure geometric moving-boundary block directly from the Einstein boundary action in the flat reference, including the endpoint joint. For an outward-oriented round tube of radius $R(t)$, velocity $v=\dot R$, and boost $\eta=\operatorname{atanh}v$, the timelike extrinsic curvature is $\gamma^3\dot v+2\gamma/R$. In units $4\pi/(8\pi G)$, the GHY density is $R^2\dot\eta+2R$. The joint subtraction removes the endpoint difference of $R^2\eta$, giving $L=2R-2Rv\eta$. Its Legendre expression is $H=-2R/(1-v^2)$. No reference boundary subtraction is applied here. For the quadrupole tube $R=a+u(t)Y$, direct expansion of the timelike unit normal and its divergence gives
$$L^{(2)}=\frac{\int Y^2d\Omega}{8\pi G}\left(\frac{6u^2}{a}-2a\dot u^2\right).$$
The quadratic Hamiltonian from this block has the opposite sign on the $u^2$ term and the same sign on the velocity term. Orientation reverses the full block. It cancels for a common smooth trajectory and contributes on independently moving faces. The normal-motion coupling to bulk momentum follows from the $dot R G[W]$ term in the ADM canonical one-form. The mixed metric, momentum and moving-frame terms required for a full quadrupole Hamiltonian remain to be derived. [Moving tube and joint expansion](experiments/einstein_moving_tube_action.py)

🟢 [Done] Recheck the inherited canonical extension at half-width $1/8$ and flat endpoints. For two, four and eight radial cells with three time links, the Dirac and pullback measures agree in both frame sections and in both radial sections. The largest susceptibility change from adding the radial coordinates with transported dynamics is below $6.5\times10^{-10}$. This check precedes incorporation of the new volume rows and the moving-tube block as one constrained Hamiltonian.

### Mixed moving-tube variation and sourced momentum preservation

🟢 [Done] On the flat timelike cylinder of radius $a$, write $B^{ab}=K^{ab}-K\gamma^{ab}$ and use the outward convention in which the on-shell covariant metric variation is $-\int\sqrt{|\gamma|}B^{ab}\delta\gamma_{ab}/(16\pi G)$. Let $U$ be the deformation along the cylinder normal. Vary the curvature by $\delta_U K_{ab}=-D_aD_bU+UK_a{}^cK_{cb}$, the induced metric by $2UK_{ab}$ and the metric perturbation evaluated on the moving surface by
$$U\partial_r h_{ab}+h_{ra}D_bU+h_{rb}D_aU.$$
In an orthonormal angular frame, the components of $\delta_U(\sqrt{|\gamma|}B^{ab})/\sqrt{|\gamma|}$ are $2U/a^2-\Delta_{S_a}U$, $D^A\dot U$ and $-D^AD^BU+(-\ddot U+\Delta_{S_a}U+U/a^2)\gamma^{AB}$. Contract these with $h_{tt}=-2n$, $h_{tA}=\beta_A$ and $h_{AB}$ and add the pullback term contracted with the background $B^{ab}$. For example, in units $1/(8\pi G)$ the lapse and radial shift terms are
$$ n(2U/a^2-\Delta_{S_a}U)+2U\partial_r n/a-2\beta_r\dot U/a.$$
Reverse the sign on the opposite face. Use the same flat temporal endpoint in taking the variation. This yields the mixed boundary variation before eliminating the lapse and shift. The time-discrete Hamiltonian still needs the corresponding momenta and multiplier equations. [Symbolic checks](experiments/einstein_moving_tube_action.py)

🟢 [Done] Insert the four flux-preserving volume rows into the existing first-order time-link integral at collar half-width $1/8$. Their mutual bracket after the old Dirac reduction vanishes numerically, so pairing these rows with themselves gives a singular measure. Their Hamiltonian preservation gives four additional rows. The source projection onto the primary null directions is nonzero. Impose these secondary conditions with an affine displacement proportional to the link source. Include the induced constant and linear terms in the Gaussian. The displacement vanishes at the flat endpoints. The augmented bracket is nonsingular on each slice and the completed rows retain joint flux rank three. Compare the bracket density with the coarea-adjusted induced measure and transport the latter between the two common-frame sections.

With 2, 4 and 8 radial cells per side and three time links the flat-endpoint Hessian of this inherited-action integral has two null directions in each frame section. The source projection onto the null space has magnitude about 0.526, 0.534 and 0.539, respectively. A zero eigenvalue with a nonzero source projection produces a distributional constraint upon Lorentzian integration. Dropping that mode would change the source response. Thus this calculation supplies no finite source-normalized susceptibility. [Affine volume integral](experiments/einstein_radial_embedding_control.py)

### First-order moving-tube link and endpoint null support

🟢 [Done] Integrate the metric acceleration cross term by parts at the flat temporal endpoints. For a quadrupole tube, the coefficient of the embedding velocity in the mixed boundary Lagrangian is $B=-\partial_t\operatorname{tr}_{S_a}h/2-2\beta_r/a-6\beta_t/a^2$, where $\beta_t$ multiplies the angular gradient of the quadrupole. The remaining metric terms enter the velocity-independent potential $V_h$. Before harmonic projection the mixed spatial density is $h_{AB}D^AD^BU/2-(\Delta U+U/a^2)\operatorname{tr}_{S_a}h/2+U\partial_r(\operatorname{tr}_{S_a}h)/(2a)+h_{rA}D^AU/a$, with the radial derivative taken in the fixed cylinder frame. With orientation $\sigma$ and the common angular normalization suppressed, the midpoint potential is $V=6u^2/a+u(8n/a^2+2\partial_r n/a+V_h)$. The first-order Hamiltonian of this boundary block is
$$H_{\rm tube}=-\frac{(P-\sigma B)^2}{8\sigma a}-\sigma V.$$
Use $P\Delta u-\Delta t H_{\rm tube}$ on one link, plus the collar source of half-width $1/8$. Direct substitution of the momentum equation $P=\sigma(B-4a\Delta u/\Delta t)$ recovers the quadratic boundary link. At this stationary momentum, varying the lapse value, normal lapse jet, radial shift and angular shift adds $\sigma\Delta t(8u/a^2,2u/a,-2v/a,-6v/a^2)$ to the respective bulk-plus-boundary equations, where $u$ is the midpoint and $v=\Delta u/\Delta t$. These are contributions to the multiplier equations. If imposed by themselves, the lapse jet and radial shift variations would freeze both the midpoint and the velocity. The bulk and charge terms must share those multipliers. [Symbolic link and multiplier checks](experiments/einstein_moving_tube_first_order.py)

🟢 [Done] In the existing flux-preserving volume integral, reconstruct the projection of the affine source onto the endpoint Hessian null subspace as a full history. At 2, 4 and 8 cells per side and three time links, the source-coupled null history has slice norm fractions near $(0.45,0.62,0.65,0)$ in both frame gauges. The fractions are normalized in the Euclidean norm over all history slices. The last slice carries no resolved component. Deleting only the surplus terminal momentum therefore cannot remove this source coupling. The previous result of no finite susceptibility applies to this inherited-action diagnostic. [Null reconstruction](experiments/einstein_uncut_endpoint_response.py)

### Shared-multiplier Legendre transform

🟢 [Done] At fixed collar half-width $1/8$, write $q$ for the angular metric trace of the quadrupole and $u$ for the radial worldtube coordinate. In the trace projection, the bulk velocity is $w=\dot q-g\beta$ with $g\beta=4\beta_r/a-12\beta_t/a^2$. The tube gives $-\sigma\dot q\dot u/2$ and the explicit velocity coupling $\sigma d\beta\dot u$ with $d\beta=-2\beta_r/a-6\beta_t/a^2$. The sign $\sigma$ is the face orientation. The joint Legendre transformation therefore gives the metric momentum $p=mw-\sigma\dot u/2$, where $m$ is the trace kinetic coefficient. With the same shift in both terms, its variation reads $-g^Tp+\sigma(d-g/2)^T\dot u$. In the normalization of the existing tube calculation the direct tangential velocity term cancels, while the radial coefficient becomes $-4\sigma\dot u/a$. The two lapse variations add $8\sigma u/a^2$ and $2\sigma u/a$ to the unspecified bulk-plus-charge rows $C_n,C_{n_r}$, respectively. A block-matrix Legendre transform of the trace and embedding velocities reproduces all four shared variations by symbolic substitution on a midpoint time link.

The trace-projected Hamiltonian has a rank-one shift Hessian. At a nonsingular joint kinetic matrix, the radial shift carries a quadratic coefficient and the tangential shift retains its multiplier role in this projection. Verify explicit elimination of that quadratic slot against the Schur complement. This is a property of the trace projection with the mixed terms shown above. The rank for the combined constraint problem must be computed after including the remaining bulk, boundary charge and corner contributions. [Symbolic time link](experiments/einstein_shared_worldtube_link.py)

For a quadratic auxiliary block $A$, with mixed block $L$ and auxiliary source covector $e$, the elimination replaces the Hamiltonian Hessian by $H-LA^{-1}L^T$ and the physical source covector by $d-LA^{-1}e$ when the Hamiltonian includes $-j(d^Tz+e^T\beta)$. The corrected physical source enters the secondary equation $v^T H_{\rm red}z=jv^Td_{\rm red}$ for each null Hamiltonian direction $v$ of the completed primary matrix. Lapse and shift slots must first be classified jointly to identify these directions.

### Numerical common-multiplier trace maps

🟢 [Done] Keep the curvature collar prescription at half-width $1/8$. On the actual compatible quartic spline spaces, use the wall-clamped but seam-released lapse and shift functions. For $s=r^2$, write the lapse as $r^2 f(s)Y$, and the shift as $f_s(s)Qx+g_s(s)Y_{\rm cart}x$. The map to the four shared multiplier amplitudes at $r=1$ is $(f,2f+2f',f_s+g_s,f_s/2)$ evaluated at $s=1$. Its kernel is the previously seam-clamped test space. Construct unit lifts of the four amplitudes and restrict them separately to both faces. Compute the ADM bulk rows by combining the numerical lapse Hessian and shift-gradient pairings with the oriented Green charges. The scalar and momentum constraint Green subtractions have opposite signs in this convention. Reassembling the lapse pairings from their unit-lift spline basis verifies the change of smearing coordinates.

| Cells per side | Multiplier trace rank | Seam-clamped test dimension | Relative charge defect on the matched trace space |
|---:|---:|---:|---:|
| 2 | 4 | 31 | $3.70\times10^{-16}$ |
| 4 | 4 | 63 | $2.46\times10^{-16}$ |
| 8 | 4 | 127 | $1.46\times10^{-15}$ |

The two-face volume row rank is four throughout. In this test the lapse-value charge matches the one-sided radial derivative of the angular trace as well as the metric values and bare flux traces. The compatible $C^0$ tensors do not supply that derivative match automatically.

As a separate bare kinetic check, insert the numerical angular trace covector $\ell$ into the mixed momentum contribution $-\sigma\kappa\ell\dot u/2$, with $\kappa=I_Y/(8\pi G)=0.1$ in the regulated units. The partial bulk Legendre transform with inverse mass $D$ gives the embedding velocity coefficient $-4\sigma\kappa-\kappa^2\ell^TD\ell/4$ at the unit sphere. The values for the inner and outer face are $(-0.26552,0.46060)$, $(-0.32313,0.44573)$ and $(-0.36355,0.42751)$ at the three cutoffs. These coefficients precede the joint lapse and shift elimination and the Dirac reduction. [Numerical jet and kinetic checks](experiments/einstein_shared_multiplier_traces.py)

### Shared radial shift in the two-face kinetic block

🟢 [Done] At fixed collar half-width $1/8$, assemble the two independent face kinetic matrices with a single shared shift. After accounting for the mixed trace velocity in the metric momentum, the embedding part of the Hamiltonian on each face is $(P_i+\sigma_i\kappa\ell_i^TD_i p_i/2+4\sigma_i\kappa\beta_r)^2/(2I_i)$ at unit radius. Here $I_i$ is the bare embedding velocity coefficient and $\ell_i$ is the angular trace row. The bulk shift term uses the numerical unit-jet gradient rows and the corrected canonical metric momentum. Reconstruct both momenta from the link velocities and verify stationary elimination against the Schur expression.

| Cells per side | Shared radial shift Hessian | Absolute inverse |
|---:|---:|---:|
| 2 | −0.2552174 | 3.9182 |
| 4 | −0.1361929 | 7.3425 |
| 8 | −0.0658399 | 15.1884 |

The two oriented contributions do not cancel in this bare block. The tangential shift has zero quadratic coefficient in this projection. The shrinking radial coefficient makes its inverse sensitive to missing corner terms and to radial refinement. These tests keep the two embedding velocities independent and precede imposing the corner constraints. [Two-face kinetic calculation](experiments/einstein_shared_multiplier_traces.py)

### Lapse-restricted shared shift

🟢 [Done] Keep collar half-width $1/8$. In the kinetic link include the two numerical differentiable lapse rows plus the oriented moving-tube contributions $\sigma\kappa(8u,2u)$ at unit radius. Restrict the velocity to the kernel of those rows before the Legendre transform. For the two-face velocity matrix $K$, velocity–shift block $B$, explicit shift block $A$ and orthonormal lapse kernel $V$, the shift Hessian is $B^TV(V^TKV)^{-1}V^TB-A$. With no lapse restriction this reproduces the bare radial coefficient. For 2, 4 and 8 cells per side, the Frobenius norms with the restriction are $3.78\times10^{-15}$, $4.45\times10^{-15}$ and $1.12\times10^{-14}$. The remaining linear shift map has rank two in every case. There is no radial quadratic Schur elimination on this restricted kinetic block.

Check also the smooth sub-block with matched angular metric trace and matched radial trajectory. The common displacement direction has zero kinetic pairing and zero shift–velocity pairing on that sub-block. The oriented area–boost corner potential is first order in velocity and does not supply a velocity Hessian in this test. Its effect on the symplectic constraints and the source has yet to be worked out. The common displacement check concerns the kinematic block with matched traces. It does not classify a flat-endpoint null mode of the full Lorentzian Hessian. [Lapse-restricted kinetic calculation](experiments/einstein_shared_multiplier_traces.py)

### Corner pairing and primary null directions on the lapse surface

🟢 [Done] Keep the collar half-width $1/8$. Add independent boost coordinates to the lapse-restricted kinetic chart. The corner potential on each face is $\sigma\kappa(\ell q/2+2u)d\eta$, with the reference area removed and the radius set to one. Pair its momentum constraint with the two linear shared shift rows. The four-row Poisson matrix has rank two at 2, 4 and 8 cells per side. Its nonzero singular values occur in equal pairs of about 0.9813, 0.9122 and 0.9110, respectively. Common unit radial motion changes the two signed area charges by $(0.2,-0.2)$. Hence this motion pairs with a relative boost despite being a null direction of the smooth kinetic Hessian. Its pairing cancels for a common boost.

Add the two bare flux jumps evaluated using the reconstructed bulk momentum at zero shift. This diagnostic six-row system has independent rows and Poisson rank four at each mesh. Project the completed collar source, including its displacement contributions, onto the primary null Hamiltonian directions. The projection in orthonormal primary null coordinates has norm 19.53, 7.38 and 13.71. Any preservation equations for this diagnostic must therefore include source terms. These are null directions of a primary bracket matrix. The zero-shift bare flux diagnostic does not include the independent-face dressed flux and embedding-dependent charge equations, so its rank and source projections do not fix the full secondary matrix or flat-endpoint response. [Corner and primary-bracket calculation](experiments/einstein_shared_multiplier_traces.py)

### Dressed primary constraints on the lapse chart

🟢 [Done] At collar half-width $1/8$, combine the existing time and boost corrections to the radial and tangential fluxes with the two linear shift rows and the oriented time, tangential and area charges. Lift independent time, tangential position and boost pairs on both faces. Reconstruct the bulk momentum on the lapse chart and add $(6T-2\eta,-T+\eta)/16$ to the two flux traces. The tangential charge uses the dressed tangential flux. Impose the two flux jumps, the energy jump, relative tangential identification and relative boost. Use either the average-frame or inner-frame condition for the common coordinates.

For 2, 4 and 8 cells per face, both sections give 15 independent rows with primary Poisson rank 10. Compute the affine source term $U^TCJd$ from the null basis $U$ of $CJC^T$, including the two collar-anchor contributions. As a map from the scalar source amplitude it has rank one at each cutoff, so at least one null combination is sourced. The preservation equation takes the form $U^TCJH z=jU^TCJd$. The kinetic reconstruction here uses the zero-shift representative and the previously calibrated frame and flux corrections. It supplies the primary matrix and its affine source term on this chart. It leaves the complete moving-boundary Hamiltonian, shifted flux evaluation and the Hamiltonian part of the secondary matrix open. [Dressed primary matrix](experiments/einstein_shared_multiplier_traces.py)

### Primary rank with the shared shift retained

🟢 [Done] At collar half-width $1/8$, reconstruct the metric velocity at nonzero shared shift by $\dot q=V(V^TKV)^{-1}(p-V^TB\beta)$ on the lapse chart. Subtract the bulk Lie gradient of that same shift before reconstructing the bare ADM momentum. Propagate its shift dependence into both dressed flux rows and the tangential frame charge. Retain both shifts as coordinates with zero conjugate momenta. If $C(z,\beta)=C_z z+C_\beta\beta$, the primary bracket gains off-diagonal blocks $C_\beta$ and $-C_\beta^T$.

In both frame sections and all three meshes (2, 4 and 8 cells per face), the restriction of $C_\beta$ to the old five-dimensional bracket kernel has rank one. One old null direction pairs with a shift momentum. The extended matrix has 18 displayed rows, 17 independent rows and bracket rank 12. Its six null vectors include one row relation, leaving five independent null directions. In the 16-row zero-shift matrix there is also one row relation. The rank-one coupling removes one of its five independent null directions by pairing it with a shift momentum, and a remaining null direction appears in the enlarged system. These counts precede the endpoint kernel.

The complete collar source projected on the surviving extended primary null space is below $8\times10^{-13}$ in the tested row coordinates. Thus the nonzero affine term seen at zero shift is removed from the surviving null preservation equations in this block. This statement uses the reconstructed momentum and previously calibrated frame charges. It leaves the Hamiltonian part of the preservation equations and any further stages of the constraint algorithm open. [Nonzero-shift primary matrix](experiments/einstein_shared_multiplier_traces.py)

### Preservation with the moving-boundary potential

🟢 [Done] At collar half-width $1/8$, add the quadratic moving-tube potential and the spatial metric cross term to the lapse-chart Hamiltonian. At unit radius the spatial trace row is $4c+c'+6d+6b$ in the radial, mixed and angular tensor convention of the assembly. Use the oriented corner charges in the primary rows, keep the shared shifts and their primary momenta, and remove the redundant primary row by singular-value decomposition. For an independent primary matrix $C$, form $U^TCJH$ and $jU^TCJd$ with $U$ spanning the kernel of $CJC^T$. At 2, 4 and 8 cells in both frame sections, all five preservation rows are independent modulo the primaries. Their affine source norm is below $1.6\times10^{-12}$ in the reported normalization. The 22-row primary-plus-secondary bracket has rank 18. A further null-space consistency projection of the same Hamiltonian has rank two. The remaining singular bracket prevents taking a full Dirac determinant at this stage.

The common displacement holding the boost momenta fixed has a primary defect. Lifting it by the accompanying changes of signed area momenta gives a primary defect below $1.3\times10^{-16}$ and a secondary defect below $1.8\times10^{-12}$ in both frame sections. It is therefore tangent to the tested constraint surface after the charge lift. This tangent check leaves its status in the full endpoint Hessian unresolved. [Preservation and common-displacement lift](experiments/einstein_shared_multiplier_traces.py)

### Consistency with primary multipliers only

🟢 [Done] At collar half-width $1/8$, preserve the accumulated affine constraints $C_kz=j b_k(t)$ with the original primary rows $C_0$ as the only adjustable multiplier sources. Project $C_kJHz-j(C_kJd\sin\pi t+\dot b_k)$ onto the left kernel of $C_kJC_0^T$. Remove already-implied rows and their affine terms together. The derivative of the affine right-hand side is carried in a sine and cosine basis. This distinguishes multiplier equations from new state constraints. Using the null space of $C_kJC_k^T$ at every stage would instead allow multipliers for previously derived rows.

At 2, 4 and 8 cells per side, both common-frame sections give the same early counts:

| Preservation stage | Fixed primary multiplier combinations | Independent added rows |
|---:|---:|---:|
| 1 | 12 | 5 |
| 2 | 13 | 9 |
| 3 | 15 | 16 |
| 4 | 15 | 32 |

The earlier rank-two projection used all accumulated rows as multiplier directions. With primary multipliers alone the consistency problem produces additional rows. The charge-lifted common radial displacement preserves the first stage to $3.6\times10^{-12}$ but violates the second by 0.134 to 0.286 in orthonormal row coordinates. Thus that particular displacement is excluded before the endpoint kernel in this calculation. Checking the same flat metric and frame configuration with momenta and shifts available gives affine endpoint defects below $6\times10^{-17}$ through stage three. This is an endpoint feasibility test.

At higher stages the chains fail the affine compatibility tolerance, and the ranks near the failure depend on the section. The algorithm stops before a closed reduction. These late-stage results require a conditioning and covariance audit of the combined Hamiltonian and gauge rows. They do not determine which surviving multiplier flows are genuine gauge generators, an endpoint Fresnel determinant, or a gauge-independent susceptibility. [Primary-multiplier chain](experiments/einstein_shared_multiplier_traces.py)

### Frame transport and the singular kinetic block

🟢 [Done] At half-width $1/8$, map the average-frame section to the inner-frame section by a common translation of both frame positions and the compensating signed tangential momentum changes. The map transports the primary row space and its restricted symplectic form. The Hamiltonian and source are invariant under this map in the tested chart. With the former unrestricted inverse of the lapse-restricted kinetic matrix, the first preservation stage already fails transport. The largest row defects are 0.921, 0.945 and 0.959 at 2, 4 and 8 cells, concentrated in normalized inner-frame rows 22, 22 and 21.

The kinetic restriction has a single numerical null direction with smallest singular value between $8.1\times10^{-18}$ and $1.8\times10^{-17}$ and negligible shift overlap. Its unrestricted inverse amplifies errors and gives Hamiltonian norms of order $10^{17}$. Replace that inverse by the inverse on the range and impose the null projection of the momentum as an explicit primary constraint. This supersedes the previous chain that used the near-singular inverse.

| Cells per side | Stage-one transport defect | Stage-two transport defect | Stage-three transport defect | Largest offending inner row at stage three |
|---:|---:|---:|---:|---:|
| 2 | $6.47\times10^{-14}$ | $3.46\times10^{-8}$ | 0.03789 | 24 |
| 4 | $1.10\times10^{-13}$ | $5.24\times10^{-9}$ | 0.00649 | 24 |
| 8 | $8.23\times10^{-14}$ | $1.05\times10^{-12}$ | $2.67\times10^{-5}$ | 24 |

The row number refers to the orthonormal basis of that run. Stage three is the first detected violation above $10^{-7}$ after the repair. Its affine terms also differ, and late chain ranks remain sensitive to section and cutoff. The calculation stops short of a closed common constraint surface. [Frame transport audit](experiments/einstein_shared_multiplier_traces.py)

### Primary multiplier transport and rank sensitivity

🟢 [Done] Keep the collar half-width $1/8$. In each common-frame section take the primary Hamiltonian flows that are tangent to its primary constraint surface. Transport the average-frame flows by the common-frame map, including the induced tangential charge shift. At 2, 4 and 8 cells per side there are five such flows and their relative leakage outside the inner-frame span is below $6.5\times10^{-14}$. The Hamiltonian and source also pass the direct pullback check.

Run the preservation chain with absolute SVD thresholds $10^{-8}$, $10^{-7}$ and $10^{-6}$ for the multiplier and new-row ranks. With $10^{-8}$ the third-stage residuals include small singular values around $10^{-6}$ and below. At $10^{-6}$ the largest residual singular values at that stage are 7.37, 24.56 and 97.81, followed by values below $10^{-9}$. This is a change in admissible multiplier combinations at earlier stages and changes the projected preservation equations. It is not equivalent to truncating the final third-stage residual alone.

| Cells per side | Stage-three transport defect at $10^{-8}$ | Stage-three transport defect at $10^{-6}$ |
|---:|---:|---:|
| 2 | 0.03789 | $2.96\times10^{-10}$ |
| 4 | 0.00649 | $1.84\times10^{-10}$ |
| 8 | $2.67\times10^{-5}$ | $1.07\times10^{-11}$ |

At $10^{-6}$ both sections have 25 rows by stage three on every mesh. The first transport violation above $10^{-7}$ moves to stage four. Continuing up to stage eleven does not establish common closure. These results identify numerical rank sensitivity of the stage-three discrepancy while leaving the correct structural ranks at later stages open. [Multiplier flow and rank sweep](experiments/einstein_shared_multiplier_traces.py)

### Common-chart fourth-stage elimination

🟢 [Done] Use the average-section third-stage null basis as a common state coordinate, and apply the explicit frame transport before evaluating the inner-section elimination. Orthonormalize the accumulated row space before eliminating primary multipliers. Repeat after multiplying each constraint row by factors spanning $10^{-2}$ to $10^2$. The residual singular spectra agree to the checked tolerance. At the $10^{-6}$ multiplier threshold there is one resolved fourth-stage row on this shared tangent at each of 2, 4 and 8 cells per side. Its singular value in the average section is $2.75\times10^{-4}$, $2.70\times10^{-3}$ and $1.34\times10^{-3}$, respectively. The normalized residual rows in the two sections differ by at most $1.7\times10^{-8}$ up to overall sign. The next residual singular value is below $5\times10^{-9}$. The multiplier spectrum still contains a small nonzero singular value between $1.55\times10^{-8}$ and $8.90\times10^{-8}$. Row normalization does not settle the structural classification of that multiplier direction.

Remove the three common-frame gauge rows from the primary matrix and run the same consistency calculation before imposing any common-frame condition. Through stage four the unfixed independent row counts are $(16,20,23,24,25)$ at two and four cells and $(16,20,23,25,27)$ at eight cells. Fix the frame afterward and compare the homogeneous tangent spaces in both directions. The resulting ranks are 28, 28 and 30, and the difference from the gauge-first spaces remains resolved. This disagreement shows that the two orders of the present numerical reduction have not been reconciled. The source collar has half-width $1/8$ throughout. [Common-coordinate and unfixed checks](experiments/einstein_shared_multiplier_traces.py)

### Preserving the common-frame section with unfixed multipliers

🟢 [Done] At collar half-width $1/8$, start with the unfixed independent primary matrix $C_0$. Write the multiplier vector as a particular solution plus $U\alpha$, where $U$ spans the kernel of $C_0JC_0^T$. For a common-frame section $Gz=0$ and the drift $w$ before the free multiplier is chosen, solve $GJC_0^TU\alpha=-Gw$. Check the minimum-norm solution and verify that it preserves the primary rows. The three gauge equations have rank three in both sections at 2, 4 and 8 cells per side. The smallest singular values are 0.5174, 0.4870 and 0.4315, respectively.

Run the joint preservation chain with the gauge equations included as restrictions on the state and with multiplier flow from $C_0$ only. Both gauges add four, three, two and two rows through stage four. At the 8-cell cutoff the stage-four matrix has a weak singular direction near $2.015\times10^{-7}$ with unit Hamiltonian flow norm. Its direct gauge variation is at most $3.24\times10^{-9}$ in both sections. This direction is nearly tangent to the common-frame section and makes a weak contribution to the accumulated constraint preservation. The well-conditioned rank-three gauge fixing does not classify it as a gauge generator. Its structural classification remains open.

The chain still adds rows at stage eight. At that stage the 2-cell section counts are 40 and 41, while the 4- and 8-cell counts are 38 in both sections. None of these counts establishes a closed common constraint surface. [Preserved-section chain](experiments/einstein_shared_multiplier_traces.py)

### Multiprecision audit of the weak fourth-stage multiplier

🟢 [Done] At collar half-width $1/8$, retain the unfixed primary multiplier space and enforce the two common-frame sections as preservation equations. At eight cells per side recompute the fourth-stage multiplier product and thin SVD at 65 decimal digits. The input chart and accumulated third-stage rows are still assembled in double precision. The weak singular value is $2.01478921\times10^{-7}$ in the average section and $2.01478923\times10^{-7}$ in the inner section. Their unit multiplier flows differ by $2.69\times10^{-7}$ up to sign after explicit transport into the same frame coordinates.

Project the Hamiltonian tangency equation onto the left singular vector of that pivot. In both sections, the norm of its coefficient on the stage-three tangent is 4.9574 and the norm of its affine sine/cosine forcing is 0.19331. Its gauge variation is below $3.24\times10^{-9}$. In this assembled system retaining the pivot therefore fixes a multiplier with a nontrivial preservation equation. Dropping the pivot transfers that equation to the state as a compatibility condition. Its small gauge variation alone gives no evidence that the direction is pure gauge. The fixed-input multiprecision check does not certify the upstream structural rank.

Retain this pivot at stage four while keeping the preceding thresholds and new-row tolerance unchanged. Both sections fix 14 multiplier combinations and add two fourth-stage rows. By stage eight the resulting row counts are 38 and 39, so this local repair does not close a common chain. The flat endpoint null mode, Dirac factor and Lorentzian response remain open. [Multiprecision and pivot checks](experiments/einstein_shared_multiplier_traces.py)

### Upstream accumulation test of the stage-eight row count

🟢 [Done] Keep the collar half-width $1/8$. Add compensated summation at quadrature assembly for the DeWitt kinetic matrix, spatial quadratic form, lapse and shift rows, trace gauge and collar load. Keep the same mesh, whitening, quadrature nodes and rank thresholds. Compare the ordinary and compensated runs at eight cells per side, retaining the weak multiplier at stage four and transporting the two frame sections into the same chart. The fourth-stage multiprecision SVD is applied to the matrices from each run.

| Assembly | Average-frame weak singular value | Inner-frame weak singular value | Stage-eight rows, average / inner |
|---|---:|---:|---:|
| Ordinary accumulation | $2.01478921\times10^{-7}$ | $2.01478923\times10^{-7}$ | 38 / 39 |
| Compensated accumulation | $2.01478908\times10^{-7}$ | $2.01478909\times10^{-7}$ | 38 / 38 |

The compensated bracket ranks are 34 and 34 at stage eight. The count difference is sensitive to upstream floating-point accumulation. Even in the equal-count run, the stage-seven transported homogeneous defect is $3.56\times10^{-7}$ and the affine defect is $1.89\times10^{-6}$. New rows still enter at stage eight. Equality of these counts leaves closure and common constraint transport unresolved.

The compensated run improves accumulation of double-precision summands. Spline evaluation, Gram whitening, individual quadrature products and the affine chain still use double precision. The 65-digit audit covers the small fourth-stage multiplier product and SVD. The experiment identifies a rounding-sensitive count but does not establish whether the remaining transport defect is a model inconsistency. Reproduce with `python3 -B experiments/einstein_shared_multiplier_traces.py --cells 8` and with `--compensated` added. [Assembly](experiments/einstein_matched_mesh_sewing.py) · [Chain comparison](experiments/einstein_shared_multiplier_traces.py)

### Multiprecision Gram assembly and affine propagation

🟢 [Done] Keep collar half-width $1/8$ and use multiprecision Cox–de Boor evaluation, Gauss–Legendre integration and Cholesky factorization for the radial tensor Gram matrix. At eight cells per face the 65-digit relative Gram factorization defects are $1.15\times10^{-66}$ and $7.62\times10^{-67}$. Use the resulting factors to whiten the face assembly. Round each factor to double on entry to the existing ADM matrix assembly. The physical action, boundary trace maps and primary basis still contain double-precision inputs. The Gram defect measures the factorization arithmetic.

Hold the rank thresholds fixed and propagate the affine preservation system at 45 and 65 decimal digits. Use multiprecision Gram eigensystems for the rectangular multiplier and residual row maps, with the original singular-value cutoffs applied to the squared spectra. Keep the source and its derivative in the same sine/cosine representation. Round only the saved histories for the frame-transport diagnostic. [Spline and preservation arithmetic](experiments/einstein_multiplier_precision.py)

| Chain arithmetic with the same 65-digit Gram factors | Stage-seven homogeneous transport defect | Stage-seven affine transport defect |
|---|---:|---:|
| Double | $3.54384\times10^{-7}$ | $1.87078\times10^{-6}$ |
| 45 digits | $3.55163\times10^{-7}$ | $1.87464\times10^{-6}$ |
| 65 digits | $3.55163\times10^{-7}$ | $1.87464\times10^{-6}$ |

At eight cells both multiprecision sections still add two rows at stage eight. Raising chain precision from 45 to 65 digits does not reduce the error on these inputs. Reproduce with `python3 -B experiments/einstein_shared_multiplier_traces.py --cells 8 --compensated --gram-digits 65 --chain-digits 65` and substitute 45 or 0 for the final flag value.

### Multiprecision kinetic integrand and one-sided derivative trace

🟢 [Done] Keep the curvature collar prescription at half-width $1/8$. Independently assemble the bare DeWitt kinetic block without rounding the spline quadrature or the Gram factor. Integrate the raw Gram matrix $G$ and the metric trace Gram matrix $G_{\rm tr}$ separately. For the Cholesky factor $L$, form $D=32(I-L^{-1}G_{\rm tr}L^{-T}/2)$ in multiprecision. Evaluate the angular metric trace and its one-sided radial derivative directly from the quartic spline recurrence at the sphere and whiten them with the same multiprecision factor. This checks the kinetic integrand and these boundary rows before projection onto the lapse and primary constraint spaces.

At eight cells per face, the 45- and 65-digit inner and outer bare embedding coefficients agree to the displayed digits at $-0.3635537822739483250308615$ and $0.4275101923431420048019391$. The shared radial quadratic coefficient is $-0.0658398633091813914383915786358$ at both precisions. The bare coefficient reproduces the earlier double-precision value. This calculation leaves the remaining ADM integrands, the constrained range inverse, and the primary matrix upstream of the affine chain to be converted. It provides no new stage-seven affine transport estimate. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 8 --digits 45 65`.

### Multiprecision smearing lifts and oriented Green charges

🟢 [Done] At fixed collar half-width $1/8$, build the $C^2$ lapse and $C^1$ shift spline knot and jet maps in multiprecision. Project the seam jet rows into the outer-wall kernel and invert their two-by-two Gram matrices to obtain the unit jets. Check the wall clamps and the unit jet values. Evaluate both derivative orders for the lapse Hessian by differentiated spline recursion and the first derivative for the shift Lie gradient. Integrate the four lifted rows against the bare Cartesian tensors, and whiten the pairings with the same multiprecision Cholesky factor as the kinetic matrix. Independently assemble the four oriented Green charge rows from the one-sided metric and momentum traces. These rows and their quadrature products remain in multiprecision in this diagnostic. [Smearing and charge assembly](experiments/einstein_multiplier_precision.py)

At eight cells per side the minimum squared seam singular values in the wall kernel are 0.374060980977037 for the lapse and 0.0588378317107599 for the shift. The unit jet and wall defects are at arithmetic precision. This audit evaluates the four released directions. It leaves the full proper smearing spaces, their coupled primary reduction, and the kinetic inverse on its range to be wired into the affine chain. There is no new stage-seven estimate from these multiprecision rows.

### Complete lapse projector and kinetic range inverse

🟢 [Done] Retain half-width $1/8$ for the curvature collar. Extend the two unit lapse jets by an orthonormal basis of the quartic smearing kernel with value and derivative zero at the seam and the wall. Assemble all common lapse Hessian pairings in multiprecision, add the moving-face terms to the first two rows, and use a multiprecision QR factorization to construct their configuration kernel. Project the two-face kinetic form with its embedding velocity cross terms onto that kernel. Keep eigenvalues with absolute magnitude above $10^{-12}$ times the largest absolute eigenvalue and invert only that range.

At two radial cells per side there are nine independent lapse rows and the restricted kinetic block is 65-dimensional with nullity eight at both 45 and 65 digits. Its range inverse has Frobenius norm 2236.199150712774669 at both precisions. The norm of $KK^+-P_{\rm range}$ decreases from $4.31\times10^{-43}$ to $9.96\times10^{-63}$. The kernel basis satisfies the lapse rows to substantially smaller error. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --full-lapse`. [Full lapse and range calculation](experiments/einstein_multiplier_precision.py)

The new kernel uses all common lapse tests and changes the number of kinetic null directions relative to the earlier unit-jet-only chart. This inverse is currently checked in isolation. It has yet to be used to reconstruct the full primary matrices with both shift, frame and boundary-flux sectors. No stage-seven transport comparison with these inputs is available.

### Full lapse kinetic null momenta in both frame sections

🟢 [Done] At fixed collar half-width $1/8$, carry the eight null eigenvectors of the two-cell complete lapse kinetic form into the phase space as eight primary momentum rows. Use the common radial and tangential unit-jet shifts. Reconstruct the bulk momentum before shift elimination, and impose the dressed flux differences, time and tangential charge definitions, the area–boost charges, frame identifications and shift momenta. The two shift quadratic terms vanish to arithmetic precision. With primary singular-value threshold $10^{-10}$, both frame sections have 26 independent rows and Poisson rank 14 at 45 and 65 digits. The 12 bracket nulls are primary directions awaiting preservation or gauge classification.

Verify the primary frame map by combining the common translation with the opposite tangential charge adjustments. Evaluate its leakage into the inner primary rows on the orthogonal projector onto the average primary tangent. All operations here retain multiprecision. The rows use the complete lapse tests and the two shared shift jets. The proper shift constraints, multiprecision spatial Hamiltonian and full collar source still need to be connected to this chart for the preservation chain. This primary result leaves the stage-seven affine transport and the flat-endpoint response open. [Primary assembly](experiments/einstein_multiplier_precision.py)

### Multiprecision spatial action and sourced first preservation

🟢 [Done] Integrate the ADM spatial quadratic form in the same one-sided tensor spline basis as the kinetic matrix, and transform it using the multiprecision Gram factor. Add the oriented moving-tube potential and its spatial metric cross term in the embedding chart. Compute the fixed proper-distance collar source by integrating the radial primitive on each crossed element and splitting the collar at the marked sphere. Keep the collar half-width $1/8$ and include the two embedding displacements in the source. Their coefficients sum to 8.15255251153272 in the regulated units.

Project the resulting Hamiltonian and source preservation terms along the null directions of the existing full-lapse primary matrix. The calculation retains the two unit-jet shifts and the eight kinetic null momentum rows. At two cells per side, the homogeneous rank is three at threshold $10^{-6}$ and the affine source norm is 0.829560380673 in both frames at both 45 and 65 digits. The additional proper shift smearing rows have yet to be incorporated in the dynamical chart. Thus this is a first-preservation calculation for the unit-jet shift model, prior to transport of the complete chain. [Spatial and collar assembly](experiments/einstein_multiplier_precision.py)

### Complete shift tests and unfixed multiplier propagation

🟢 [Done] Keep the source half-width $1/8$. Extend the two unit-jet shift lifts by both Cartesian shift families with coefficient functions in the common seam and outer-wall value kernel. Integrate these rows with the multiprecision spline quadrature and Gram factor. Give each shift slot a primary zero momentum and use the full gradient map to reconstruct face momenta in the flux and charge conditions. The configuration lapse kernel and eight kinetic null momentum directions are unchanged by adding the shift slots at the two-cell cutoff.

For each common-frame section use its gauge rows as restrictions on the histories and retain multiplier flow from the unfixed primary rows alone. Propagate the affine equations in multiprecision with fixed rank thresholds, including the previous $10^{-8}$ fourth-stage multiplier threshold and $10^{-6}$ for the other multiplier and new-row decisions. Use the same common translation and tangential charge compensation when comparing the two sections. [Full shift and affine assembly](experiments/einstein_multiplier_precision.py)

At two radial cells per side, both sections have 66 independent primary rows and bracket rank 14. The map from free primary multiplier directions to the gauge conditions has rank three in both sections. The primary transport defect decreases from $3.30\times10^{-44}$ at 45 digits to $5.05\times10^{-64}$ at 65 digits. By contrast, the stage-seven transport defect is $7.96931\times10^{-5}$ for the homogeneous rows and $7.40548\times10^{-4}$ for the affine source at both precisions to the displayed accuracy. Both sections have 82 rows at stage seven and add two more at stage eight. The precision test shows a persistent disagreement with the prescribed rank thresholds despite common row counts. This leaves rank truncation and the higher-stage constraint prescription to be investigated.

Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --full-lapse`.

### Pullback of the multiplier equations before rank selection

🟢 [Done] At half-width $1/8$, extend the average-to-inner section map to an invertible shear of the full regulated space. The extension uses half of the relative frame coordinates and agrees with the previous map on the average section. Pull back the inner constraint rows, Hamiltonian drift, source drift and primary multiplier flows before applying the singular-value thresholds. Orthonormalize multiplier directions in the same Euclidean metric after pullback. At two cells per side and 45 digits the pulled-back full primary multiplier span has leakage 0.31664695 outside the average-section unfixed primary flow span. The full off-section multiplier distributions differ, even though the primary surface and its restricted symplectic form pass transport. This leakage depends on the chosen off-section extension and does not itself identify a physical mismatch. [Common-chart propagation](experiments/einstein_multiplier_precision.py)

| Preservation stage | Affine transport defect with separate rank selection | Defect with common-chart rank selection |
|---:|---:|---:|
| 3 | $1.57354\times10^{-9}$ | $1.36887\times10^{-16}$ |
| 7 | $7.40548\times10^{-4}$ | $4.47222\times10^{-11}$ |
| 8 | $1.07410\times10^{-3}$ | $6.25809\times10^{-11}$ |

The common-chart test reduces the stage-seven defect by a factor of about $1.66\times10^7$ at unchanged thresholds. This isolates the large discrepancy to the separate-coordinate elimination procedure, with the state and multiplier metrics transformed together. The comparison does not yet distinguish effects of the off-section extension from effects of keeping or discarding individual singular directions. Both sections still add two rows at stage eight, leaving common closure and the flat-endpoint kernel open. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart`.

### Primary-normal multiplier comparison and later preservation stages

🟢 [Done] At fixed collar half-width $1/8$, compare the two off-section multiplier flow images in the quotient by the kernel of the unfixed physical primary matrix. Apply that matrix to the original and pulled-back flow columns and compare the ranges in both directions. At two radial cells per side and 45 digits the original ambient flow leakage is 0.31664695. The two physical-primary normal images both have rank eight at threshold $10^{-10}$ and the two directional span defects are $2.48\times10^{-45}$ and $2.46\times10^{-45}$. This means that the ambient difference vanishes in the quotient by flows tangent to the unfixed primary surface. Its classification in the final constraint surface remains open.

Continue the common-chart chain at the same thresholds. In the two sections the number of fixed multiplier combinations remains 16 from stage eight to twelve. Two independent rows are added at every tested stage from nine to twelve.

| Stage | Independent rows in each section | Affine transport defect |
|---:|---:|---:|
| 8 | 84 | $6.25809\times10^{-11}$ |
| 9 | 86 | $2.87101\times10^{-10}$ |
| 10 | 88 | $2.75588\times10^{-10}$ |
| 11 | 90 | $6.14338\times10^{-10}$ |
| 12 | 92 | $5.70353\times10^{-10}$ |

The homogeneous transport defect at stage twelve is $1.23426\times10^{-10}$. These matching rank counts and small transport defects do not constitute closure because new rows still enter. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 12`. [Primary-normal and later-stage audit](experiments/einstein_multiplier_precision.py)

### Preservation through stage twenty

🟢 [Done] Keep the collar half-width $1/8$, two radial cells per face, 45-digit arithmetic and the same common chart and rank thresholds. Through stage twenty both sections still add two independent rows per stage, and the number of fixed multiplier combinations stays at 16. The affine consistency stop is not triggered in this window.

| Stage | Independent rows in each section | Homogeneous transport defect | Affine transport defect |
|---:|---:|---:|---:|
| 12 | 92 | $1.23426\times10^{-10}$ | $5.70353\times10^{-10}$ |
| 13 | 94 | $2.68685\times10^{-10}$ | $1.84414\times10^{-9}$ |
| 16 | 100 | $2.79496\times10^{-10}$ | $2.00230\times10^{-9}$ |
| 20 | 108 | $2.52102\times10^{-10}$ | $5.11005\times10^{-9}$ |

The last added pair still passes the prescribed independence criterion, so no closure stage is identified. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 20`. [Preservation chain](experiments/einstein_multiplier_precision.py)

### Preservation after stage twenty

🟢 [Done] Keep the collar half-width $1/8$, two cells per face, 45-digit arithmetic, common chart and the same rank thresholds. Cache the Hamiltonian, source and multiplier products of the accumulated rows, evaluating those products only for each newly added pair. Use the multiplier-coordinate Gram matrix to reconstruct the resolved left singular directions and project their complement from the preservation conditions. Compute the independence and affine checks after subtracting the accumulated constraint rows and their source terms. [Incremental products and residual checks](experiments/einstein_multiplier_precision.py)

Both gauges fix 16 multiplier combinations and add two independent rows at every stage from 21 through 36. Within each chain the discarded equations satisfy the affine compatibility tolerance $10^{-6}$ at every tested stage. The largest residual singular value is about 0.478587 at stage 36, and the measured residual rank is two. Neither chain closes.

| Stage | Independent rows in each section | Homogeneous transport defect | Affine transport defect |
|---:|---:|---:|---:|
| 20 | 108 | $2.52\times10^{-10}$ | $5.11\times10^{-9}$ |
| 24 | 116 | $3.45\times10^{-10}$ | $7.25\times10^{-9}$ |
| 28 | 124 | $5.45\times10^{-10}$ | $2.40\times10^{-8}$ |
| 32 | 132 | $1.06\times10^{-9}$ | $8.71\times10^{-7}$ |
| 36 | 140 | $3.53\times10^{-9}$ | $4.80\times10^{-3}$ |

The late affine transport error grows substantially while the homogeneous row spaces remain close. Per-section source compatibility and agreement of the sources across sections are separate checks. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 36`.

### Rowwise affine amplification and the stage-39 stop

🟢 [Done] Keep the half-width $1/8$, two cells per side, 45 digits, common coordinate map and rank thresholds. Decompose each transported affine residual into the rows present at the previous stage and the newly added pair. Within each pair order the normalized rows by increasing residual singular value. The following norms refer to the sine/cosine components of individual rows, with the transported coefficients compared in the inner-frame row basis.

| Stage | Error on first new row | Error on second new row |
|---:|---:|---:|
| 33 | $9.72\times10^{-6}$ | $3.09\times10^{-7}$ |
| 34 | $4.11\times10^{-6}$ | $7.31\times10^{-6}$ |
| 35 | $5.77\times10^{-5}$ | $3.20\times10^{-6}$ |
| 36 | $6.74\times10^{-5}$ | $4.79\times10^{-3}$ |
| 37 | $0.3314$ | $1.00\times10^{-4}$ |
| 38 | $0.01459$ | $3.01655$ |

The second row at stage 36 accounts for about 99.9 percent of the squared total affine defect. The row carrying the largest defect switches at stage 37. These row identifications depend on the specified singular-vector basis. A low-rank residual eigensolve uses double-precision seeds and verifies the singular subspace and discarded residual in multiprecision, with a full multiprecision eigensolve as fallback.

At stages 37 and 38 both gauges add two independent rows, reaching 144 rows. Stage 39 leaves no homogeneous residual singular value above $10^{-6}$. The source compatibility defects are $7.91282\times10^8$ and $7.93346\times10^8$, respectively, in the normalized residual equations. Both runs stop on affine incompatibility. Exhaustion of homogeneous rows does not establish closure for this source prescription. At stage 38 the homogeneous transport defect is $2.27\times10^{-16}$ and the affine defect is approximately 3.01704. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 42`. [Rowwise source audit](experiments/einstein_multiplier_precision.py)

### Affine compatibility before normalization

🟢 [Done] Keep the half-width $1/8$, two radial cells per face, common coordinates, 45-digit arithmetic and the same singular-value thresholds. Let $R$ denote the residual operator after eliminating primary multiplier directions and subtracting the accumulated constraint rows. Let $f$ be the corresponding sine/cosine source matrix after subtracting the source already implied by those rows. Record $\|R\|_F$, each of the two source norms entering that subtraction, $\|f\|_F$, the retained singular values and the projections of $f$ onto their left singular vectors. Each new normalized row divides its projected source by the corresponding singular value. The previous stages retain their orthonormal row coordinates.

| Stage | Average-frame retained singular values | Inverse gains |
|---:|---:|---:|
| 35 | $(0.06236,2.09984)$ | $(16.04,0.476)$ |
| 36 | $(0.03842,0.47859)$ | $(26.03,2.089)$ |
| 37 | $(0.05081,1.43486)$ | $(19.68,0.697)$ |
| 38 | $(0.06615,1.10520)$ | $(15.12,0.905)$ |

The inner-frame gains agree at the shown scale. Convert the transported error of a normalized inner row back to the current preservation equation by multiplying it by its inner singular value. For the dominant second row at stage 36 the error before normalization is $2.29\times10^{-3}$, which becomes $4.79\times10^{-3}$. For the dominant first row at stage 37 it is $1.68\times10^{-2}$, which becomes 0.3314. For the dominant second row at stage 38 the error is 3.334 before normalization and 3.017 afterward. The large late error therefore also enters the source before the current row normalization.

At stage 39 the residual operator Frobenius norm is $1.76288\times10^{-15}$ in both sections, and no singular value is retained. The source defects before any new singular-value division are $7.91282\times10^8$ and $7.93346\times10^8$. Dividing each residual by the sum of the two subtracted source norms gives 0.58196 and 0.58209. The stage-39 incompatibility is resolved on the scale of its own right-hand-side terms. This audit uses the prior accumulated orthonormal rows and the specified rank cutoffs. It establishes incompatibility of that finite, thresholded source problem. It leaves open whether a different source with the required gauge and boundary variations, or a structurally different reduction of the same action, restores compatibility. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 39`. [Pre-normalization diagnostics](experiments/einstein_multiplier_precision.py)

### Homogeneous closure and compatibility of the collar source

🟢 [Done] At the same collar half-width $1/8$, two-cell mesh, common chart, 45-digit arithmetic and fixed rank thresholds, calculate the constraint ranks and stopping stage from the homogeneous operators alone. In a separate affine column calculation, replay every left projection, previous-row subtraction and retained singular-value rescaling on the sine and cosine coefficients. These source columns enter neither the rank tests nor the homogeneous stop.

For a stage with row matrix $C$, write $Cz=j b(t)$, $\dot z=Az-jd(t)+F\lambda$, and let $Q$ project off the resolved range of $CF$. Differentiating the constraints gives $QCAz=jQ(Cd+\dot b)$. Subtract the accumulated constraints to obtain
$$R=QCA(I-C^TC),\qquad f=Q(Cd+\dot b)-QCA C^Tb.$$
Here $C$ has orthonormal rows. Once no additional homogeneous singular value is retained, compatibility requires the unresolved coefficient $f$ to vanish within tolerance. For the prescribed sine source and its generated cosine terms, this means both coefficient columns must vanish. This derives a necessary source condition from the closed homogeneous chain. [Homogeneous and source audit](experiments/einstein_multiplier_precision.py)

| Gauge section | Homogeneous closing test | Independent rows | Multiplier rank | Sine defect | Cosine defect |
|---|---:|---:|---:|---:|---:|
| Average | 39 | 144 | 16 | $4.46795\times10^8$ | $6.53071\times10^8$ |
| Inner | 39 | 144 | 16 | $4.50440\times10^8$ | $6.53071\times10^8$ |

In both sections $\|R\|_F$ is approximately $1.76\times10^{-15}$. The current collar source includes its embedding variation and violates both coefficient conditions in each section. Thus homogeneous closure is achieved at the tested thresholds, while the source does not define a compatible affine extension at those thresholds. This is a statement about the prescribed finite action, smearing and numerical rank convention.

Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 39 --homogeneous-audit`.

### Compatibility map for the three collar source components

🟢 [Done] At the same half-width $1/8$, two cells per face, common coordinates, 45 digits and rank thresholds, split the source into the local angular-metric curvature term, the bulk primitive enforcing proper distance and the normal embedding displacement. The local term is evaluated on each collar sphere and integrated against the fixed collar profile. It is the boundary geometric contribution of each sphere. Replay the homogeneous constraint rows on the three source columns with independent amplitudes. For each amplitude retain both sine and cosine coefficients. At closure the corresponding columns of the compatibility map are the unresolved affine residuals, stacked in the two harmonic components. This test varies the three terms within the fixed collar profile and time dependence.

Apply the same independent variations to the spatial shift Ward identity, including the anchor shift with its geometric sign. In each face the Ward matrix has rank two and its kernel is the ray $(1,1,1)$. The completed source defects on the entire shift test space are below $5.1\times10^{-44}$ in this calculation. This identifies the relative weights of the geometrically transported collar in this three-parameter family. It also verifies a different condition from preservation under the complete constraint dynamics.

At stages one through three the separate local and distance components have nonzero unresolved source terms with equal norms, approximately 0.328 at stage one and 0.542 at stages two and three. They cancel at geometric weighting, leaving a defect below $1.3\times10^{-41}$ in either gauge. The homogeneous replay intentionally keeps the individual columns even when an individual component violates these earlier conditions. A full-rank terminal map is a sufficient obstruction for this source family.

| Gauge section | Local angular term | Bulk proper-distance term | Embedding term | Geometric sum |
|---|---:|---:|---:|---:|
| Average | $7.68648\times10^8$ | $3.06840\times10^7$ | $8.05144\times10^6$ | $7.91282\times10^8$ |
| Inner | $7.70654\times10^8$ | $3.07640\times10^7$ | $8.07366\times10^6$ | $7.93346\times10^8$ |

These are norms of compatibility-map columns and of their vector sum. The smallest unscaled compatibility singular value is approximately 0.55872 in each section. Each terminal map has full column rank. Therefore no nonzero linear combination of these three fixed-profile components satisfies even the terminal condition of either section. In particular the geometric ray, which passes the spatial shift Ward check, fails Hamiltonian preservation. The test leaves other collar shapes, source time profiles and covariant boundary completions open. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 39 --homogeneous-audit --split-source`. [Compatibility columns and Ward test](experiments/einstein_multiplier_precision.py)

### Radial profiles with complete first-order embedding variation

🟢 [Done] Keep two radial cells per side, 45 digits, the common chart, and all preservation rank thresholds. For $x=8(r-1)$ use the four profiles $(1-x^2)P_k(x)$ on $|x|\leq1$, for $k=0,1,2,3$, and zero outside. For each, jointly assemble the local angular curvature term, the radial primitive for fixed proper distance and the normal embedding displacement. The zeroth profile reproduces the original source. All four pass the spatial shift Ward check on both faces with residual below $5.0\times10^{-44}$.

On the static flat reference the first-order ADM lapse deformation of the spatial metric is $2N K_{ij}=0$. Displacing the time of the cut leaves the static reference geometry invariant. A boost of the normal frame leaves its induced metric invariant. The reference-subtracted curvature couples linearly to the metric perturbation and radial embedding, so a change of the external temporal envelope under an infinitesimal time displacement multiplies a first-order perturbation and enters at second order. Consequently the independent time and boost displacements supply no further linear source coefficients in this reference problem. Check their directional derivatives and the Poisson brackets with the time and area frame-charge rows directly in the regulated chart. All vanish. These are first-order frame Ward tests, while Hamiltonian preservation imposes the terminal affine compatibility map. [Profile and frame variation calculation](experiments/einstein_multiplier_precision.py)

At stage 39, the terminal compatibility maps for the four real profile amplitudes have rank two separately in both frame sections. Their two leading singular values are approximately $(8.2294\times10^8,2.5004\times10^5)$ and $(8.2509\times10^8,2.5142\times10^5)$, respectively. The smallest two singular values in each section are below $3\times10^{-17}$. When the two maps are stacked, their column-normalized singular values are $(1.9999993,1.66392\times10^{-3},3.35508\times10^{-11},1.05291\times10^{-26})$. Undoing the scaling in the numerical rank interpretation gives a shared candidate direction at the prescribed absolute tolerance. A common terminal compatibility direction still requires a check of the transported affine constraint surfaces and the flat endpoint preparation.

The unscaled joint singular spectrum is approximately $(1.1653\times10^9,3.5459\times10^5,6.7204\times10^{-3},2.4746\times10^{-18})$. At the existing tolerance the shared kernel is one-dimensional. A unit coefficient vector in increasing Legendre order, up to overall sign, is $(0.1372952620140125,0.4985671044351472,0.5825237099678700,0.6270940764581703)$. Its realized source covector has norm 1.13063. Its radial weight changes sign in the collar, so it represents a signed geometric curvature smearing.

Transport the affine rows for this particular source, which agree to $5.05\times10^{-11}$ at the closed stage. The flat configuration can be prepared in either section by solving for the free endpoint momenta and shifts. The affine endpoint residuals are $2.12\times10^{-37}$ and $1.80\times10^{-37}$. These tests establish a compatible sourced preparation at the specified tolerance. The 144-row bracket in the average section still has rank 96 at threshold $10^{-10}$. Therefore the full row determinant is singular. An independent physical endpoint kernel requires identifying and fixing or quotienting the residual characteristic directions, including their action on the flat endpoint state. The full Dirac measure, common radial endpoint nullity and Lorentzian amplitude have not been extracted.

Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 39 --homogeneous-audit --radial-profiles`.

### Characteristic directions and the flat endpoint polarization

🟢 [Done] Keep the collar half-width $1/8$, the compatible signed radial profile, two cells per face and the fixed rank thresholds. Construct an orthonormal tangent basis $V$ of the closed constraints and restrict the symplectic form $\Omega=-J^{-1}$ to it. Pull back the inner Poisson tensor to the common chart before forming its symplectic form. The tangent has dimension 50 and the restricted form has rank two in both sections. Its 48-dimensional kernel consists of characteristic directions. Test the Hamiltonian and affine source variation along the kernel, including the time derivative of the affine origin. The Hamiltonian cross defects are below $2.2\times10^{-14}$ and the affine defects below $1.6\times10^{-15}$ in the double-precision endpoint diagnostic.

The flat endpoint map has rank 23 on the characteristic subspace. Thus 25 characteristic directions act within the fixed flat endpoint and 23 change its representative. The flat endpoint tangent has zero-dimensional image in the physical two-dimensional quotient. It specifies both members of one conjugate pair. The classical affine endpoint is feasible, but the configuration eigenstate requires a one-dimensional Lagrangian endpoint subspace in this quotient. A point fixing both conjugate coordinates does not specify such a quantum state. The Lorentzian configuration kernel is not calculated for this endpoint prescription.

🟢 [Done] Test a unit common radial displacement with its oriented corner charge shifts. Its closed-constraint residual is 1.44222051 in both sections. The differential of the summed radial coordinate has norm below $7.8\times10^{-16}$ on the characteristic directions and below $2.1\times10^{-16}$ on the physical quotient. The common radial displacement does not survive as an independent linearized zero mode on this grid.

🟢 [Done] Compare the reduced Dirac (Liouville) density $\sqrt{|\det\Omega_{\rm phys}|}$ on orthonormal quotient coordinates. In the common chart the log density is $-6.44810054$ in both sections, with a gap of $1.79\times10^{-13}$ after applying the coordinate Jacobian. This check concerns the phase-space measure. It does not include a quantum endpoint normalization. The double-precision homogeneous generator gives eigenvalue magnitudes $5.63\times10^{-7}$ and $5.37\times10^{-7}$, so these small values do not establish an independent dynamical zero or a Lorentzian response match.

### Flat-centered Gaussian packets on the Dirac quotient

🟢 [Done] Prepare the normalized endpoint state $\psi(q)=\pi^{-1/4}\exp(-q^2/2)$ in a common configuration polarization with $\hbar=1$. Project the two average-frame quotient directions onto the inner-frame quotient in the common chart. Convert the second coordinate to canonical momentum using the pullback of $\Omega$ so the reduced Liouville density is included in the change of variables. Center both packets on the class of the flat affine solution at their respective endpoints. Use the same symmetric phase-space action and zero initial packet phase in both transported charts.

For the collar source $\lambda d\sin(\pi t)$, write $z=Ex+\lambda a(t)$ with $E$ the canonical lift and $a$ a lift of the affine constraint origin. Substitution into the symmetric action gives the linear Hamiltonian coefficient $\lambda E^T(Ha+\Omega\dot a-d\sin(\pi t))$ and scalar coefficient $\lambda^2[a^T(Ha+\Omega\dot a)/2-a^T d\sin(\pi t)]$. The scalar term enters the Lorentzian phase. Propagate the Weyl-ordered Gaussian on $0\le t\le 1$ and compute its overlap with the final packet. The quadratic model gives $\log A(\lambda)=\log A(0)+\lambda^2\chi/2$. The oscillator ground-state phase and pure $q$ and $p$ drives reproduce their analytic overlaps within $10^{-10}$.

For a radial comparison use `python3 -B experiments/einstein_multiplier_precision.py --cells N --digits 45 --full-lapse --common-chart --max-stage 100 --homogeneous-audit --radial-profiles` with $N=2,3$. Closure and the existence of a jointly compatible source are checked separately for each mesh. A comparison of gauge sections within each mesh requires a common source on that mesh. A continuum extrapolation of an absolute response also requires matching the source profile and packet polarization across meshes.

The driven oscillator reproduces the response obtained by integrating the time-ordered two-point function, with a complex Hessian error of $6.4\times10^{-14}$. A pure translation of an independent constrained pair reproduces its symplectic phase Hessian $i\pi$ to $4.5\times10^{-16}$.

🟢 [Done] With two cells per face, the transported Liouville density is $0.00158352715859$ in both gauges. The average-frame values are $A(0)=0.0427655547434-0.0426099785357i$, $A(1)=0.0433565759313-0.0420084095568i$ and $\chi=-1.04083924321\times10^{-6}+0.0279387967824i$. The absolute inter-gauge gaps are $3.43\times10^{-14}$ or less for both amplitudes and $3.96\times10^{-16}$ for the source Hessian. Use 45 digits for the constraint chain and double precision for the quotient and state evolution.

🟢 [Done] With three cells per face, both gauges close at stage 55 with 200 independent rows, multiplier rank 16, and a single physical canonical pair. The joint source compatibility residual is $1.41\times10^{-15}$ and the transported affine constraint defect is $1.01\times10^{-11}$. The transported Liouville density is $0.000505482871696$ in both gauges, with a log-density gap of $6.53\times10^{-13}$. The average-frame values are $A(0)=0.811930938523-0.305207074530i$, $A(1)=0.806121481271-0.285209923779i$ and $\chi=-0.0285908385551+0.0390024403018i$. The respective inter-gauge gaps are $6.32\times10^{-10}$, $6.06\times10^{-10}$ and $5.60\times10^{-11}$.

🟠 [Next] Match the signed source and physical packet polarization across radial meshes before extrapolating the response. The compatible source weights were redetermined at each mesh. Their normalized coefficient vectors have an absolute inner product of $0.86634$, so the two calculations used distinct radial source profiles. The unit-width packet polarization was also defined separately on each mesh. The present refinement checks gauge agreement on each mesh. A continuum comparison should derive a common source and define packet width through a shared physical observable, then repeat the amplitude test.

### Common radial source across mesh refinements

🟢 [Done] Rule out a common unit source in the original four-profile span at the existing unscaled residual tolerance $10^{-6}$. For each mesh $i$, let $C_i$ be the stacked two-gauge compatibility map and $v_i$ its last right singular vector. Write $s_i$ for the next singular value. For every unit coefficient vector $w$, $\|C_iw\|^2\ge s_i^2(1-|v_i^Tw|^2)$. The largest eigenvalue of $v_2v_2^T+v_3v_3^T$ is $1+|v_2^Tv_3|$, giving the lower bound

$$
\sqrt{\|C_2w\|^2+\|C_3w\|^2}\ge\min(s_2,s_3)\sqrt{1-|v_2^Tv_3|}.
$$

The measured values $s_2=0.00672043447366$, $s_3=0.0350268839914$ and $|v_2^Tv_3|=0.8663409064$ give a conservative joint residual bound of $2.45695\times10^{-3}$. At least one mesh must therefore have a residual of $1.73732\times10^{-3}$ or greater. This obstruction concerns the four declared Legendre profiles and the regulated preservation maps.

🟢 [Done] Extend the collar basis through Legendre degree seven in $x=8(r-1)$, with the same half-width $1/8$ and the same embedding completion for each profile. Export each mesh's unscaled compatibility matrix and source Gram matrix with the assembly precision. Stack the matrices in the original coefficient units, find a common approximate kernel and report the residual and drive norm separately on every mesh. Synthetic maps with and without a common kernel reproduce the expected outcomes.

The spatial shift Ward residual for every basis profile is below $9.2\times10^{-16}$ on both meshes. The time and boost frame-charge Ward bracket is zero at the assembly precision. On the three-cell outer face, increasing the radial quadrature from 20 to 24 nodes changes the eight completed load columns in Frobenius norm by $5.38\times10^{-44}$ and the embedding coefficients by $4.42\times10^{-45}$.

Reproduce each mesh with `python3 -B experiments/einstein_multiplier_precision.py --cells N --digits 45 --full-lapse --common-chart --max-stage 100 --homogeneous-audit --radial-profiles --profile-count 8 --save-profile-map /tmp/grav-profile8-N.json`, replacing both `N` values with 2 or 3. Combine the results with `python3 -B experiments/einstein_multiplier_precision.py --compare-profile-maps /tmp/grav-profile8-2.json /tmp/grav-profile8-3.json`.

🟢 [Done] Implement a fixed-coefficient run with `--profile-weights`. It tests whether the equal-time source observable $Q=d^Tz$ annihilates the characteristic directions of the closed constraint surface. If it descends to the one-pair quotient and $\{Q,\{Q,H\}\}$ is resolved, use $P=\{Q,H\}/\{Q,\{Q,H\}\}$ so $\{Q,P\}=1$. Use the same Gaussian width in $Q$ on every mesh and test the transport of both coordinate rows before evaluating the packet. A rotated oscillator basis reproduces the full complex amplitude, and a vanishing double bracket rejects the proposed polarization. The ADM observable still requires these checks with a common source.

🟢 [Done] The eight-column matrix stacked across the two meshes and both gauges has rank six at the $10^{-6}$ tolerance. The sixth singular value is $4.16\times10^{-4}$ and the last two are $4.63\times10^{-16}$ and $9.31\times10^{-18}$. Restricting the matrix to successive Legendre prefixes gives minimum singular values $2.00\times10^4$, $1.47\times10^{-2}$, $1.62\times10^{-4}$ and $4.48\times10^{-16}$ for degrees three through six. Degree six is the lowest of these prefixes with a common compatible unit source.

The following coefficients, in order from $P_0$ to $P_7$, give the degree-six source. The two-gauge terminal residuals are $1.30\times10^{-18}$ and $4.48\times10^{-16}$ on the two- and three-cell meshes. The assembled drive norms are 0.10858 and 0.13984. For any unit coefficient vector, the Frobenius bounds on the stacked pre-closure residuals are $1.44\times10^{-9}$ and $2.10\times10^{-8}$, computed from the log of all stages that added rows. These bounds also cover the selected source. Combining the measured affine transport defects of the five local compatible basis vectors with the full operator bound on their orthogonal complement gives transport defect bounds of $1.58\times10^{-11}$ and $3.23\times10^{-12}$ for the fixed coefficients.

```text
-0.095954223540682521902093795737683975229
-0.080499687278618349693512244011476305239
-0.48340263348391323494740956318392520232
-0.18846922459025106069017584881678642732
-0.70187249959820230439221391020125593705
-0.19326555565755773848927640709396151178
-0.43027578593277043609700665613363015337
0
```

🟢 [Done] Replay the fixed degree-six source on the two-cell mesh. The affine flat endpoint residual is below $9.3\times10^{-38}$ in both gauges and the affine transport defect is $1.14\times10^{-12}$. The equal-time curvature covector annihilates the characteristic directions at the diagnostic tolerance, but its projection on the physical pair has norms $1.43\times10^{-17}$ and $7.77\times10^{-18}$. The corresponding double brackets have magnitudes below $8.0\times10^{-32}$. Thus this source observable cannot set the Gaussian width on the tested quotient. This test concerns the instantaneous observable used for calibration. The time-dependent affine terms can still contribute to the amplitude.

🟢 [Done] Implement the independent unit-sphere master trace as an optional packet observable. The existing Regge–Wheeler reconstruction simplifies to $\Psi=r[c+3d+(h-rc')/2-3b]/3$. The expression agrees symbolically with the transformed metric formula and its variation under a general linearized even spatial shift is zero. At the unit sphere it is $(2I-5E)/3$, where $I=c+3d$ and $E$ is the stored metric energy row. Use `--packet-observable master` to test its jump on the closed tangent, its characteristic derivative and its double bracket before using it to set the width.

🟢 [Done] On the two-cell mesh the independent surface master trace matches across the seam with tangent defects below $4.8\times10^{-14}$ and characteristic derivatives below $2.5\times10^{-14}$. Its physical projections have norms $5.36\times10^{-15}$ and $3.18\times10^{-15}$ in the two gauges. The double bracket is below $1.54\times10^{-26}$, so the surface master trace also fails the canonical normalization test.

🟢 [Done] Implement `--packet-observable bulk-master`. Assemble the sampled field $\Psi(r)$ in the same radial quadrature and Gram-normalized tensor basis as the ADM action. Report its $L^2(dr)$ projection norm on both the characteristic and physical spaces independently of the single proposed calibration row. For that row use $Q=\int_0^2[r(2-r)]^3\Psi(r)\,dr$, with the weight fixed on both meshes. A polynomial control with $\Psi=r^3/6$ on the inner interval gives errors below $3.3\times10^{-17}$ in the field norm and $9.6\times10^{-18}$ in the moment.

An end-to-end source-free control on one cell per face produces one canonical pair and a sampled master field with physical projection norms $3.16\times10^{-15}$ and $2.26\times10^{-15}$ in the two gauges. The moment's double bracket remains below $2.08\times10^{-29}$, so the kernel correctly rejects the bulk calibration in this control.

🟢 [Done] Replay the same coefficients on the three-cell mesh. The affine flat endpoint defect is below $1.13\times10^{-33}$, the affine transport defect is $3.22\times10^{-12}$ and the transported log Dirac density gap is $6.53\times10^{-13}$. The physical curvature projections have norms $3.56\times10^{-17}$ and $1.60\times10^{-17}$ in the two gauges. Both double brackets lie below $1.21\times10^{-30}$. Refinement from two to three cells therefore leaves the curvature calibration unresolved at numerical zero. The cross-mesh Lorentzian amplitude at a common physical packet width remains open.

Continue the bulk-field qualification in [Bulk master field through constraint preservation](#bulk-master-field-through-constraint-preservation).

### Bulk master field through constraint preservation

🟢 [Done] Track the sampled master map $F$ through the homogeneous tangent spaces in the common phase-space chart. For the orthonormal constraint rows $C_j$ after stage $j$, compute the singular values of $F(I-C_j^\mathsf{T}C_j)$ with a fixed cutoff of $10^{-10}\|F\|_2$ throughout the chain. Record rank changes and the terminal norm. This tests reachable master configurations before restriction to the symplectic quotient. A synthetic control with two independent field rows and two successive constraints recovers the rank sequence $2,1,0$.

🟢 [Done] Add an independent master profile to the stage audit. Use $\Psi=r^3(1-r^2)^3$ on the inner ball and zero on the shell. The spatial Regge–Wheeler reconstruction $K=\Psi'+3\Psi/r$ and $H=6\Psi/r-2K+rK'$ satisfies the flat ADM scalar constraint symbolically. The profile and the seam values of $H,K,K'$ vanish there. In the original quartic spline parameterization, $K/r^2$ is cubic in $r^2$ and $(H-K)/r^4$ is quadratic, so the metric belongs to the declared approximation space. Compare the sampled unit profile to the image of the tangent map at each preservation stage. The reported error is its relative least-squares residual in $L^2(dr)$.

🟢 [Done] With two cells per face, both gauges start with reachable master rank 24. Stage 15 reduces that rank to 23, and each subsequent stage removes one direction through stage 38. The relative operator norm is $5.44\times10^{-3}$ at stage 37 and at most $2.23\times10^{-16}$ after stage 38. Stage 39 detects closure without adding rows. The disappearance of the sampled field occurs on the constraint tangent before the symplectic quotient is formed.

The norms of the sampled field on the surviving physical pair are $3.03\times10^{-15}$ and $1.74\times10^{-15}$ in the average and inner gauges, respectively. The fixed moment fails the canonical test in both gauges, with double brackets below $1.84\times10^{-30}$. The same degree-six source and flat state preparation remain compatible.

The independently reconstructed ball profile is reachable at primary stage 0 in both gauges, with residual $2.67\times10^{-15}$ or less. It first falls outside the reachable field space at stage 15, with a residual of $9.64\times10^{-3}$ in both gauges. Its residual is one by stage 38. This tests reachability allowing the other canonical variables to vary. The rank decrease and loss of the test profile come from homogeneous preservation; the fixed source changes the affine right-hand side.

🟢 [Done] With three cells per face, both gauges start at reachable rank 36. Stage 19 reduces it to 35, and each subsequent stage removes one direction through stage 54. The relative operator norm is $7.81\times10^{-3}$ at stage 53 and at most $2.59\times10^{-16}$ after stage 54. Stage 55 detects closure without adding rows.

The field projection norms on the physical pair are $2.94\times10^{-15}$ and $2.87\times10^{-15}$ in the average and inner gauges. The moment double brackets are below $5.76\times10^{-29}$. The three-cell test reproduces the loss of the bulk master observable before the symplectic quotient. Each mesh leaves one canonical pair whose origin remains unidentified. The fixed bulk moment cannot normalize a common physical packet in these runs, so the Lorentzian amplitude comparison remains unresolved.

Reproduce the mesh and control tests with the fixed eight coefficients above, the same 45-digit common-chart constraint run, and `--packet-observable bulk-master`. The sampled-field rank and final quotient diagnostics use double precision.

🟠 [Next] Trace the new homogeneous rows at the first rank loss back to the projected ADM preservation equations. Compare their action on the independent ball profile and its canonical momentum against source-free master evolution with the same seam data. Determine which part of the equations eliminates the radiative data and identify the surviving canonical pair before using this regulator for a Lorentzian radiation response.

### ADM origin of the first radiative constraint

🟢 [Done] Implement row provenance without changing the homogeneous preservation equations. For the new rows at the first field-rank loss, take the singular vector of their image orthogonal to the surviving sampled field space. For its combination of new rows, keep the same parent row from the multiplier-elimination step and separately apply the ADM drift from the interior spatial curvature, embedding potential, inverse kinetic block and shift–momentum term. Project each term off the prior constraints. Their sum must reproduce the selected new row. Contractions with the minimum-norm lift of the unit ball profile are reported alongside the projected operator norms. These contractions refer to that numerical lift.

🟢 [Done] Add an independent exact continuum control in [einstein_adm_radiative_control.py](experiments/einstein_adm_radiative_control.py). Reconstruct the strong momentum tensor from $P_\Psi=\Psi=r^3(1-r^2)^3$ in the ball with zero shell data. Its two divergence constraints and its normal and tangential momentum fluxes vanish at the appropriate bulk and seam locations. The momentum reconstruction returns the prescribed $P_\Psi$. In units with $\dot\gamma_{ij}=2(\pi_{ij}-\delta_{ij}\operatorname{tr}\pi/2)$, the master velocity is $\dot\Psi=P_\Psi/6$. The linear Einstein tensor gives $\dot P_\Psi=6(\Psi''-6\Psi/r^2)$ on the open ball. This checks the local source-free vector field on the independent configuration and momentum data.

Here $\mathcal T h=\delta\operatorname{tr}h$. The stored bulk tensor matrix $32(I-\mathcal T/2)$ is a momentum Hessian. The code inverts it before restricting the velocity form to the lapse tangent, then inverts the restricted form on its range. Thus the bare bulk trace convention agrees with ADM. A deliberately reversed Legendre control gives a nonzero scalar-constraint derivative, which the exact control detects. Replacing the stored momentum coefficient $1/2$ by one in a two-cell diagnostic yields a shift Hessian norm of 0.0412. The standard shift-multiplier reduction assumes that Hessian is zero, so the altered case cannot serve as an alternative preservation chain.

With two cells per face, both gauges give the same first-loss witness at stage 15 up to the choice of projected representative. Its contraction with the unit ball profile is 1.09238. The average-gauge decomposition is 0.955880 from bulk spatial curvature and 0.136496 from the embedding potential. The inner-gauge values are 0.956608 and 0.135768. The inverse kinetic and shift–momentum terms have projected row norms below $3\times10^{-42}$. Reconstruction of the selected row from its parent ADM terms holds to $2\times10^{-45}$. This identifies the immediate source of the new row. Its parent already incorporates earlier preservation equations and multiplier elimination.

With three cells per face the stage 19 witness contracts with the unit profile to 0.266744. The average-gauge contributions are 0.266436 from bulk spatial curvature and 0.000308 from the embedding potential. The inner-gauge values are 0.266443 and 0.000301. The inverse kinetic and shift–momentum row norms are below $1.6\times10^{-40}$. These values use the same fixed source and normalization of the sampled unit profile. They distinguish the spatial force that generates the row from the preceding condition whose preservation was imposed.

The independent ball profile has a reachability residual below $3.64\times10^{-15}$ at stage 0 on the three-cell mesh. That residual first rises at stage 19 to $1.59\times10^{-2}$ in both gauges and reaches one at stage 54. The exact ADM force benchmark and the projected force integral agree for this profile at the primary stage. The diagnostic therefore locates a failure in the sequence of preservation equations applied to the force. It leaves the choice of which earlier regulated equation to revise open.

For the initial-data check, embed the independent tensors in the Gram-normalized finite phase space by quadrature. The sample field fits the analytical profile to about $3\times10^{-15}$, and the independent bulk momenta and metric give the same canonical pairing $\int_0^1\Psi P_\Psi\,dr=1024/969969$ in the common chart. The projected spatial force tested against $\Psi$ is $-192/12155$ in the regulated bulk time convention. The reported master velocity is compared with $(8/3)P_\Psi$ using the same convention. The phase-space fit and the equation for the master velocity are checked separately from the first-loss row test.

🟢 [Done] Both gauges reproduce the single projected force integral at the displayed precision. The relative master-velocity discrepancies are $1.00\times10^{-3}$ at two cells and $8.33\times10^{-4}$ at three cells. The initial metric data satisfy the primary constraints to numerical precision. The bare independent momentum lift has a normalized primary defect of about $1.1\times10^{-5}$. Its unnormalized defect is localized in the frame-charge rows, with norms $3.07\times10^{-4}$ and $3.49\times10^{-4}$ on the two meshes. The shift and flux-matching rows have residuals below $4.2\times10^{-20}$. An auxiliary completion at fixed bulk canonical data reduces the primary residual to numerical precision. The primary frame-charge equations determine the required charges, and the bulk Hamiltonian is independent of those charge momenta. These are initial-vector-field tests rather than finite-time propagation comparisons.

The explicit charge-only lift on the two-cell mesh reduces the initial residual below $9.8\times10^{-19}$ in both gauges and leaves the full homogeneous time derivative unchanged. This separates the frame-charge adjustment of the independently reconstructed momentum from the later obstruction.

With two cells per face, fixing each canonical sector in turn and taking the image in the physical quotient gives ranks $0,1,1$ in both gauges. The sectors are the lapse-tangent metric and radial-displacement block with its conjugate momenta, the independent time/tangential/boost frames with their charges, and the explicit shift block. This uses the dimension of the image of the restricted tangent in the quotient, so characteristic changes of representative are allowed. Both physical directions require the lapse-tangent block. At least one direction also needs an independent frame component and at least one needs a shift component. The primary shift momenta vanish, so the shift block contributes no symplectic area. A nonzero class has a frame-free representative because the frame-fixed image has rank one. Pair that class with a transverse class and the nonzero symplectic area comes entirely from the lapse-tangent block.

The resolved two-cell sector map in both gauges gives rank one when either the original spatial metric or original spatial momentum is fixed. Fixing the radial displacement with its momentum leaves rank two. For the three frame pairs, fixing time and its charge leaves rank one, while fixing the tangential or boost pair individually leaves rank two. The quotient obstructions from the full frame block and the shift block are parallel with absolute unit-vector overlap 1 at the displayed precision. Since the time pair already accounts for the rank-one frame obstruction, the same quotient direction requires the time-frame and shift components. This identifies a nonradiative metric–momentum pair with a time-frame/shift accompaniment in the finite action. Each fixing test is applied separately.

🟢 [Done] Repeat the three-sector test at three cells per face. Both gauges again give ranks $0,1,1$, with field projection norms below $3.36\times10^{-15}$ on the physical pair. The fixed degree-six source has compatibility residual $4.48\times10^{-16}$. The finer split of the original metric, radial and time-frame maps was tested on the two-cell mesh. The three-cell result confirms the sector-level origin of the surviving pair.

To reproduce, run the fixed-coefficient, 45-digit `bulk-master` experiment at two and three cells per face. A primary-only run with `--max-stage 0` checks the independently embedded tensors and their initial projected evolution. The stage 15 or 19 trace is available as soon as that stage is reached. Allow closure with `--max-stage 100` for the canonical-sector test. The symbolic ADM benchmark is executable separately.

🟠 [Next] Track the ancestry of the momentum-side parent row through the earlier time-frame, flux and shift equations. Test whether those equations define boundary evolution or impose an extra constraint on the source-free radiative Cauchy data. Use the exact ADM wave control as the retention test for any revised closure. Repeat the original metric and frame sub-block split on the finer mesh before assigning a continuum interpretation to the surviving pair.

### Primary ancestry of the radiative exclusion row

🟢 [Done] Record the two linear maps used when a preservation stage adds rows. With $C$ the older rows and $D$ the homogeneous ADM drift, express the new rows as $A C D+B C$. Here $A$ is the singular-vector transform after removing the allowed multiplier image, and $B=-A C D C^\mathsf{T}$ removes the previous row span. Starting from the first-loss witness, substitute these maps backwards to express it as a polynomial in $D$ applied to the primary rows. Report each original equation group's derivative-coefficient norm and its reconstructed row norm. Resolve redundancy among original primary rows by a minimum Euclidean norm lift after normalizing each row. The group decomposition depends on that convention. The sum is checked against the original witness in multiprecision.

Add a smooth control with $\Psi=r^3\exp[-1/(1-r^2)]$ on the ball and zero on the shell. All spatial derivatives vanish at the seam. The homogeneous master equation maps each even time derivative to powers of $\partial_r^2-6/r^2$, so all initial time derivatives of the seam traces also vanish when $P_\Psi$ has the same profile. The earlier piecewise polynomial control has finite seam regularity. Its second time derivative of $\Psi'$ is $-48$ at the ball seam and its fourth time derivative of $\Psi$ is $-864$. It tests the independently reconstructed phase data, while the smooth control separates higher seam compatibility from loss in the finite constraint chain. Measure its primary approximation error separately, then track the additional loss of its normalized projection into the primary field space.

The unfixed ADM rows obey $\chi_{T,-}+\chi_{T,+}-C_E=P_{T,-}+P_{T,+}$, where $C_E=E_--E_+$. The right-hand side annihilates the free ADM drift on the assembled two-cell model. Its brackets with the two oriented tangential charge rows are $-0.6$ and $+0.6$. The sum of common time and boost charges commutes with all unfixed primary rows in this check. Thus the differentiated energy matching row can be moved into the time-charge rows in the free-drift ancestry. Under the multiplier-driven equations the isolated common time charge can change through the tangential charge multipliers. Use that algebra before interpreting large opposite terms as an independent energy boundary condition.

In the unnormalized geometric primary basis the three time/energy rows set $P_{T,-}+P_{T,+}=0$. Its first preservation equation is $0.6(\lambda_{X,+}-\lambda_{X,-})=0$, with the multipliers of the two oriented tangential frame-charge rows denoted by $\lambda_{X,\pm}$. As a linear combination of the first preservation equations it supplies a multiplier condition. Higher descendants of other combinations still require their own tests.

🟢 [Done] At two cells both gauge witnesses reconstruct from the original primary groups with error below $5.4\times10^{-35}$ in the 45-digit run. In the normalized primary representation the frame-charge and energy-matching contributions have norms $3.25\times10^8$ each, while their sum with the remaining contributions has unit norm. The shift and flux-matching contributions have norms $8.88\times10^5$ and $6.85\times10^5$. These are norms of pieces in a cancelling sum. The common time-charge identity supplies an exact reorganization of their differentiated terms.

🟢 [Done] In both two-cell gauges the smooth profile's primary approximation residual is $5.71341\times10^{-3}$. Its normalized primary projection first loses reachability at stage 15, where the additional residual is $7.41101\times10^{-3}$. This test measures the change in the finite configuration space. It does not construct a separate fully discretized smooth momentum lift.

🟢 [Done] Use the common time-charge identity to replace every positive-order energy derivative in the ancestry by the corresponding sum of time-charge derivatives. Both two-cell gauges reproduce the witness with error below $5.4\times10^{-35}$. The remaining zeroth-order energy piece has norm 6.40624. The regrouped time-charge piece has norm $3.80260\times10^5$, while shift and flux matching remain at $8.88162\times10^5$ and $6.85081\times10^5$. The tangential and boost charge pieces have norms $9.92643\times10^3$ and $8.36674\times10^4$. A small reconstructed row still results from several cancellations. The time-energy identity and the primary charge brackets also hold on the assembled three-cell model.

🟢 [Done] Check the other two primary identities directly in the assembled two- and three-cell ADM matrices. Write $C_{\mathrm{tan}}=F_{X,-}-F_{X,+}$. The oriented tangential charge equations obey $\chi_{X,-}+\chi_{X,+}+9.6C_{\mathrm{tan}}=P_{X,-}+P_{X,+}$ with residual below $8.7\times10^{-45}$. The common tangential charge has zero free drift and zero brackets with the unfixed primary rows in both assemblies. For the shift-momentum primary map $R_\beta$, the free-drift identity $R_\beta D=-C_{\mathrm{shift}}$ has zero residual. This permits the tangential flux and the positive-order shift-momentum contributions to be regrouped with the charge and shift equations respectively. The shift identity refers to the free drift, and the multiplier terms still enter the preservation system.

🟢 [Done] Project the original normalized primary groups into the primary row span retained by the actual preservation algorithm before evaluating their derivative polynomial. Keep a separate raw-row reconstruction as a numerical control. In both three-cell gauges the discarded primary component has norm $3.51\times10^{-15}$. The raw reconstruction error grows to $2.83\times10^{-8}$ by stage 19. Using the retained span gives errors of $2.08\times10^{-34}$ and $1.37\times10^{-34}$ in the average and inner gauges. This is an ancestry-audit correction. It leaves the preservation run and source unchanged.

🟢 [Done] At three cells the charge regrouping reconstructs the same witness within $1.55\times10^{-34}$ in both gauges. The smooth profile's primary approximation residual is $3.98446\times10^{-3}$. The additional residual of its normalized primary projection first exceeds the threshold at stage 19 and is $1.59806\times10^{-2}$ in both gauges. A smooth continuum starting profile does not guarantee that its finite projection preserves all continuum seam jets.

🟠 [Next] Use the time, tangential-charge and shift identities together in an augmented preservation calculation that retains the allowed multiplier equations. Trace the independent radial flux and shift rows through the first-loss stage. This separates the recording of large cancelling derivative terms from testing which regulated equations genuinely constrain the radiative initial data.

### Multiplier feasibility at the first radiative loss

🟢 [Done] Implement a direct check of the augmented equation $C(Dz+M\lambda)=0$ at the first radiative rank loss. With $U$ spanning the retained image of $CM$, solve the multiplier equations on $U$, then measure the remaining defect on its orthogonal complement. Independently check whether any $z\in\ker C$ can reproduce the sampled field while satisfying $(I-UU^\mathsf{T})CDz=0$. This second check allows the complete prior tangent, including the radial and frame variables. Compare three cutoffs for the multiplier image while retaining the existing cutoff for added constraint rows.

🟢 [Done] Add the optional common-charge primary basis. It replaces the energy and tangential flux matching rows by the common time and tangential charges using invertible row operations. The radial matching row and both shift equations remain in the system. Run preservation again from the rewritten equations to test the finite implementation's invariance, keeping the source coefficients and homogeneous closure tolerances fixed. The shift identity $R_\beta D=-C_{\rm shift}$ is a relation in the free drift. The augmented preservation equation retains the term $R_\beta M\lambda$.

🟢 [Done] Both two-cell gauges retain multiplier rank 16 at stage 15 for cutoffs $10^{-4}$, $10^{-6}$ and $10^{-8}$. The weakest retained singular value is about $1.49\times10^{-3}$ and the strongest discarded singular value is at most $2.19\times10^{-16}$ in the common-charge test. The augmented feasibility check reproduces the full prior tangent's unit-profile fit below $2.20\times10^{-12}$ before imposing consistency and the residual $9.63531\times10^{-3}$ afterwards. This result minimizes over all prior state representatives. The common-charge basis also reproduces the smooth-profile loss at this stage. For one minimum-norm representative, the original geometric basis has a resolved velocity defect below $1.88\times10^{-13}$ and an unresolved defect near 1.02.

🟢 [Done] Both three-cell gauges retain multiplier rank 16 and add two constraints at stage 19 for the same cutoff scan. The weakest retained singular value is about $8.44\times10^{-4}$ and the strongest discarded value is below $1.03\times10^{-15}$. The minimized field residual rises from below $2.39\times10^{-12}$ to $1.58733\times10^{-2}$ when the augmented preservation equation is imposed. The normalized smooth projection loses $1.59806\times10^{-2}$. The original and common-charge runs have identical added-row counts and multiplier ranks at every measured stage in both gauges on both meshes. The maximum Frobenius residual of the assembled affine source maps is $1.49\times10^{-16}$ at two cells and $2.98\times10^{-13}$ at three cells, bounding the residual for the fixed unit coefficient vector through the tested stages.

Reproduce with the fixed coefficients and the 45-digit common-chart bulk-master experiment above. Run through stage 15 or 19 for two or three cells respectively, adding `--primary-charge-basis` for the alternative equations and cutoff scan.

🟠 [Next] Trace the independent radial matching and shift equations in the augmented system against the exact source-free ADM wave control. Test each boundary term on a radiative state and its time derivative before revising the closure. The basis and cutoff tests already reproduce the first loss, so repeating normalization or cutoff scans at that stage has lower priority.

### Boundary evolution of independent radiative data

🟢 [Done] Extend the symbolic ADM control to the oriented fluxes at the seam. On the independent metric datum, minus the linearized Einstein tensor has zero divergence and gives zero radial and tangential momentum flux derivatives at the seam. The momentum-only datum starts with zero matching flux and zero momentum force. This tests the first boundary derivatives for the declared polynomial initial data.

🟢 [Done] Add a boundary-row diagnostic for the finite common chart. Evaluate the original radial matching, linear shift and shift momentum rows on the independently reconstructed metric datum and charge-completed momentum datum. Report the free drift, multiplier correction and full initial derivative separately. Track the compatibility of each original phase-space datum with the growing constraint span separately from the reachable master field, which allows other canonical variables to vary.

🟢 [Done] Add opt-in diagnostic omissions for the radial matching equation or the linear shift rows. Separate changes to the starting row span from changes to the multiplier image. Keep the shift momenta when omitting the linear shifts so their preservation can regenerate the equations. Measure re-entry of the original omitted rows by orthogonal projection onto the growing constraint span. These runs are homogeneous sensitivity tests, with source compatibility export and physical packet response disabled.

🟢 [Done] Add a comparison of archived homogeneous histories in the same coordinates. For a drift $D$, multiplier image $U$ and constraint tangent space $V_j$, the exact recurrence is $V_{j+1}=\{z\in V_j\mid Dz+u\in V_j\text{ for some }u\in U\}$. If the trial system has the same $D$, its multiplier image is contained in the reference image, and its tangent space at stage $k$ is contained in the initial reference space, inclusion must persist at stages $k+j$ and $j$. Save the histories with `--save-homogeneous-history` and compare them with `--compare-homogeneous-histories REFERENCE TRIAL --history-offset k`. The comparison takes norms of the row and multiplier projection defects in the common coordinates.

🟢 [Done] At half-width $1/8$, retain the common degree-six signed source and check the homogeneous initial derivatives. The radial matching and linear shift rows have full initial derivatives below $3.4\times10^{-15}$ in the average frame for the two- and three-cell independent metric and charge-completed momentum data. The free shift-momentum drift is the negative linear shift equation on both meshes. Its bracket with the primary constraints has Frobenius norm 1.36 and 1.38, so retaining the full multiplier term matters in later preservation equations. The original 18 removed linear shift rows reappear at stage 1 in both sections of the two-cell diagnostic that removes their rows and channels. This is a row space result for those linear shift equations.

The two-cell average-frame reference has 76 independent rows at stage 4. The trial with the linear shift rows and channels initially omitted has 75 at stage 5. This dimension count precludes inclusion at that pair of stages. In both runs the underlying drift comes from the same Hamiltonian and the omission restricts the multiplier image. The shift-row recovery defect at stage 1 is about $2.0\times10^{-16}$ in the double-precision projection diagnostic. The reference and trial stages meet different multiplier cutoffs at the 4/5 comparison, so rank and row-space diagnostics are needed before attributing the difference to the radial matching equation or shift dynamics. The two-cell average-frame reference master rank reaches 23 at stage 15. The trial retains rank 24 through stage 22 in both frames. Its independent fixed metric and momentum data leave the constraint space at stages 6 and 7, respectively. This distinguishes reachability of the sampled master field from preservation of those particular phase-space data.

The separated two-cell average-frame tests isolate the role of the initial row space. Removing just the shift rows leaves the allowed multiplier image unchanged and recovers all 18 rows at stage 1. Its stage-4 row count is 73, below the 74 of the reference at stage 3, and its master rank remains 24 through stage 22. Removing just the shift multiplier channels leaves all the initial equations in place. Its master rank first decreases to 23 at stage 15 and reaches 16 at stage 22. The sampled master-rank effect of the combined omission can therefore occur with the original multiplier image.

🟢 [Done] Report the largest discarded and smallest retained multiplier singular values at every preservation step, together with an upper bound for discarded preservation-row singular values and the smallest retained value. A diagnostic run can use `--uniform-multiplier-cutoff 1e-6` or `1e-8` to keep the cutoff fixed under the stage offset. The uniform-cutoff run exports a homogeneous history and excludes source compatibility export and packet calculation.

In the average frame, a uniform multiplier cutoff of $10^{-6}$ reproduces the 76/75 row counts at stages 4/5. The reference has no multiplier singular value between $10^{-8}$ and $10^{-6}$ on entry to stage 4. On entry to reference stage 5 and stage 6, it discards singular values $2.27\times10^{-7}$ and $4.53\times10^{-8}$, respectively. The stage-4 exception alone does not explain the inclusion failure.

🟢 [Done] Locate the first measured inclusion failure in both frames. The archived 45-digit histories give multiplier inclusion and stage-0/1 constraint inclusion defects below $7\times10^{-16}$ in the double-precision comparison. At stages 2/3, the constraint defect is $1.1762\times10^{-6}$, followed by $3.7495\times10^{-3}$ at stages 3/4 and 1 at stages 4/5. The reference multiplier map entering stage 2 has a singular value of $1.9136\times10^{-7}$.

🟢 [Done] Independently replay the homogeneous recurrence by full SVD with QR reorthogonalization from the archived initial rows, drift and multiplier image. The two archived drifts coincide in each common chart. At a uniform multiplier cutoff of $10^{-6}$, the replay reproduces the 45-digit inclusion defects. At $10^{-8}$, the largest inclusion defect through stages 15/16 is $3.15\times10^{-12}$ in the average frame and $2.93\times10^{-11}$ in the inner frame. The preservation-row cutoff stays at $10^{-6}$. Reproduce this sensitivity test with `--compare-homogeneous-replays REFERENCE TRIAL --history-offset 1 --max-stage 16`.

🟠 [Next] Recompute the full two- and three-cell constraint histories in multiprecision with the weak multiplier directions resolved at every stage. Compare the sampled master rank, the independent phase data and the homogeneous closure with further cutoff and mesh changes. The double-precision replay establishes cutoff sensitivity of the row-space mismatch. Whether the radiative mode survives the completed ADM constraint chain, and its consequences for the physical measure and amplitude, remain open.

### Uniform multiplier cutoff through closure

🟢 [Done] Add a uniform $10^{-10}$ multiplier cutoff for comparison with $10^{-8}$. Keep the preservation-row cutoff at $10^{-6}$ and retain the original ADM equations and multiplier image. The archive comparison reports both terminal row-space projection defects. Reaching the stage limit alone does not establish closure.

For each of $N=2,3$ radial cells per side, assemble at 55 decimal digits and use `--cells N --digits 55 --full-lapse --common-chart --max-stage 120 --homogeneous-audit --radial-profiles --profile-count 8 --packet-observable bulk-master --primary-charge-basis` with the fixed degree-six profile coefficients and `--uniform-multiplier-cutoff 1e-8` or `1e-10`. Archive each run with `--save-homogeneous-history`. Compare homogeneous closure, the two orthogonal row-space projection defects, the rank of the reachable bulk master field, and the projection residuals of the independently reconstructed metric and charge-completed momentum. A rank on the reachable field allows all compatible lifts and is a separate test from satisfying the constraints with a given phase-space representative.

🟢 [Done] Add `--exact-products` for the long homogeneous runs. The dot products of represented dyadic entries accumulate as integers and round once at the working precision. Float SVD and pivoted QR suggest subspaces, which are accepted only after multiprecision residual and rank bounds. The full multiprecision eigensystem or SVD remains available if a candidate fails the checks. On the archived two-cell average-frame operators, the first five preservation stages match the ordinary 55-digit path in row count and have row-space projection defects below $3.4\times10^{-52}$.

🟢 [Done] Close the two-cell average-frame homogeneous chain at uniform multiplier cutoff $10^{-8}$. Stage 73 adds no row, leaving 141 independent rows, multiplier rank 13, and a preservation residual of $2.74\times10^{-47}$. The bulk master rank is 24 initially, first falls to 23 at stage 26, and reaches zero at stage 72. The norm of the terminal restricted master map relative to its ambient norm is $2.59\times10^{-16}$. The independent metric and charge-completed momentum first fail at stages 6 and 7. Their terminal relative residuals are 0.1930 and 0.9990. The largest discarded multiplier singular value is bounded by $1.17\times10^{-49}$ along this chain, and the smallest retained value is $1.91\times10^{-7}$. Both cutoffs lie inside the measured gap at every stage.

The independent two-cell average-frame run at uniform $10^{-10}$ also closes at stage 73 with 141 rows, multiplier rank 13, and zero bulk master rank. The operator closure residual is $1.66\times10^{-47}$ and the terminal restricted master norm is unchanged at $2.59\times10^{-16}$ relative to the ambient map.

🟢 [Done] Close the two-cell inner-frame homogeneous chain at uniform $10^{-8}$. It also stops at stage 73 with 141 rows, multiplier rank 13, and zero bulk master rank. Its operator closure residual is $2.06\times10^{-47}$. The metric and charge-completed momentum fail at the same stages and with the same reported residuals as in the average frame. The largest discarded multiplier singular value is bounded by $6.52\times10^{-50}$ and the smallest retained value is $1.91\times10^{-7}$. The gap contains both cutoffs at every stage.

🟢 [Done] The two-cell terminal row transport defect is $5.07\times10^{-47}$ and the affine transport defect is $1.04\times10^{-35}$ in the 55-digit comparison. The fixed signed degree-six source has an unscaled compatibility residual of $8.80\times10^{-8}$ in each frame, below the existing $10^{-6}$ affine criterion. The terminal geometric source column alone has residual $6.20\times10^{11}$.

🟢 [Done] Close the three-cell average-frame homogeneous chain at $10^{-8}$. Stage 105 adds no row, leaving 197 constraints, multiplier rank 13 and operator residual $5.32\times10^{-11}$. The sampled master rank drops from 36 to zero, with terminal relative map norm $1.63\times10^{-13}$. The independent metric and charge-completed momentum first fail at stages 6 and 7 and have terminal relative residuals of 0.1930 and 0.9992. The multiplier spectrum stays separated across the two cutoffs throughout this chain. Its largest discarded singular value is bounded by $2.56\times10^{-11}$, and its smallest retained value is $8.81\times10^{-7}$.

🟢 [Done] The independent three-cell inner-frame run at $10^{-10}$ also closes at stage 105 with 197 rows, multiplier rank 13, and zero bulk master rank. Its terminal map norm and the two independent phase-data results agree with the average frame at the reported precision. The operator residual is $5.32\times10^{-11}$. The largest discarded multiplier singular value is bounded by $2.56\times10^{-11}$ and the smallest retained value is $8.81\times10^{-7}$. Since the retained spectral projector is unchanged for either cutoff at every stage of both runs, the result is stable over this interval for each frame.

🟢 [Done] The direct three-cell inner-frame run at $10^{-8}$ confirms the same stage 105 closure and phase-data results. Its terminal constraint subspace agrees with the $10^{-10}$ run to $6.86\times10^{-16}$ in the archived projection comparison. The multiprecision terminal transport defects between frames at $10^{-8}$ are $3.26\times10^{-24}$ for the rows and $9.94\times10^{-10}$ for the affine right-hand sides. On both meshes the first failure stage of the independent metric is 6 and that of the charge-completed momentum is 7. The sampled bulk master field retains some reachable directions at those stages, since a field can also be represented by other lifts.

🟢 [Done] Evaluate the fixed signed source in both three-cell frames at $10^{-8}$ and independently in the inner frame at $10^{-10}$. The weighted affine compatibility residual is 0.149225738913 in all three evaluations, above the $10^{-6}$ criterion. Thus this source fails the joint compatibility requirement on the three-cell mesh even though the homogeneous chain closes.

🟢 [Done] Implement `--rational-mesh` for the controlled knot comparison. Construct the radial nodes as integer ratios $i/3$ and the squared spline knots as $i^2/9$. Convert each ratio directly to working precision. Use the same nodes in the quadrature limits and collar primitives, and the same squared knots in the tensor and lapse/shift spline families. The binary-node mode remains available for the matched control.

The archived binary-node inner-frame compatibility map has Frobenius norm $3.82\times10^{15}$. Its absolute fixed-source residual of 0.149 corresponds to $\|Cw\|/(\|C\|_{\mathrm F}\|w\|)=3.91\times10^{-17}$. Keep the absolute residual as the acceptance criterion and record the normalized value to measure amplification. A two-cell dyadic-node control gives identical radial Gram factors through both assembly paths.

Use the 55-digit, $10^{-8}$ run above with `--cells 3 --rational-mesh --exact-products --max-stage 270` and the original eight `--profile-weights`. The two gauges can be run separately with `--audit-frame average` and `--audit-frame inner` and separate `--save-homogeneous-history` paths. The degree-six weights retain the zero coefficient of $P_7$.

🟢 [Done] Close both rational-node chains at stage 105 with 197 independent rows and multiplier rank 13. The operator residuals are $7.59\times10^{-45}$ and $1.50\times10^{-44}$ in the average and inner frames. The maximum bidirectional row-space projection defect across the archived common-coordinate stages is $6.92\times10^{-16}$. The sampled master field still drops from rank 36 to zero by stage 104. The independent metric and charge-completed momentum still fail at stages 6 and 7.

🟢 [Done] Isolate the effect of binary knot rounding with the signed source held fixed. The completed source shift Ward residual falls from order $10^{-16}$ to order $10^{-54}$. The terminal signed-source residual falls from 0.149225738913 to 0.0197544279229 in both frames, a reduction of about 87 percent. The terminal compatibility-map norm remains $3.82\times10^{15}$, and the normalized residual falls to $5.18\times10^{-18}$. The rational-node result remains above the absolute $10^{-6}$ criterion.

### Terminal ADM compatibility of the fixed source

The spatial metric source on each face is the sum of the angular curvature row and the radial proper-distance primitive. The same collar integrand supplies the normal embedding source. For each Legendre mode, assemble these terms as $S_k$ in the configuration space before the lapse projection. If $T$ maps the lapse tangent space to the original configuration and $q$ selects the configuration from phase space, the source covector is $q^{\mathsf T}T^{\mathsf T}S_k$. Its Hamiltonian vector is $F_k=Jq^{\mathsf T}T^{\mathsf T}S_k$ for the canonical Poisson matrix $J$. The drift $D=JH$ uses the ADM Hessian, including bulk spatial, embedding, kinetic and shift-momentum terms. The initial rows on the lapse tangent space impose the null kinetic momenta, shift equations and their primary momenta, dressed frame charges, matching and the chosen gauge. The allowed multiplier image $M$ is generated by the physical primary rows before gauge fixing. Both sectors are pulled back to the common chart.

For one source take $v=(\sin \pi t,\cos \pi t)^{\mathsf T}$, $K=\bigl(\begin{smallmatrix}0&\pi\\-\pi&0\end{smallmatrix}\bigr)$, and $Cz+Qv=0$, where $C$ has orthonormal rows. Write $\dot z=Dz+M\lambda+Bv$ with $B=(F_k,0)$. If $P$ projects onto the orthogonal complement of the retained image of $CM$, differentiating the constraints eliminates the freely chosen multipliers. Substituting $z=-C^{\mathsf T}Qv+y$ with $Cy=0$ gives

$$
PCD(I-C^{\mathsf T}C)y + P(CB+QK-CD C^{\mathsf T}Q)v=0.
$$

The first term generates additional homogeneous constraints until its retained rank is zero. At closure the sine and cosine coefficients of the second term must vanish for the fixed linear combination of sources. Each newly retained left singular mode of the first term propagates the corresponding component of the second term into the next affine row, with both divided by the same singular value. The implementation separately evaluates the terminal condition from the assembled ADM drift, drive, and particular state.

The same derivation gives a linear functional of the original ADM source before any harmonic rows are introduced. Encode the sine and cosine columns as $\widehat Q=Q_{\sin}+iQ_{\cos}$. Let $W_j$ map $F_k$ to $\widehat Q$ at stage $j$, and let $L_j$ be the row block of retained left singular vectors divided by their singular values. Starting with $W_0=0$, define

$$
U_j=P_j C_j + P_j(i\pi I-C_j D C_j^{\mathsf T})W_j,\qquad
W_{j+1}=\begin{pmatrix}W_j\\ L_j U_j\end{pmatrix}.
$$

At closure $A_k=(\operatorname{Re}U_jF_k,\operatorname{Im}U_jF_k)^{\mathsf T}$, with each component stacked over the constraint rows. Thus the signed scalar in the next test is obtained by applying this terminal functional to $Jq^{\mathsf T}T^{\mathsf T}\sum_k S_kw_k$. All $W_j$ and $U_j$ depend on the homogeneous ADM constraints and drift. The source weights enter only through the final linear combination.

🟢 [Done] Extract the dominant signed combination from the baseline rational-node archive. Let $A_k$ be the stacked terminal sine and cosine column for mode $k$ and set $\beta_k=A_0^{\mathsf T}A_k/\|A_0\|^2$. Then the component along $A_0$ is $\|A_0\|\sum_k\beta_kw_k$. The two frames give $\|A_0\|=3.72947851832290\times10^{15}$ and $\sum_k\beta_kw_k=5.29683381359146\times10^{-18}$ for the fixed weights. The component orthogonal to $A_0$ has norm below $5.4\times10^{-41}$ in the baseline archives. The obstruction lies in the cosine component at the reported precision.

🟢 [Done] Implement an independent Gauss–Legendre order override with `--quadrature-order`. The default for eight profiles stays at 20 nodes per interval. Compare $(55,20)$ decimal digits and nodes with $(70,20)$ and $(55,28)$ while holding the rational mesh, collar, source weights and rank cutoffs fixed.

The Gram, bulk spatial and bulk smearing integrands are piecewise polynomials in $r$. Quartic splines in $r^2$ give terms of degree at most 26 in these assemblies after cancellation of the factor $r^2$ against the spatial Hessian denominator. The proper-distance primitive integrates a polynomial on each split interval. Both quadrature orders cover these polynomial degrees. The remaining source integration includes inverse powers of $r$ on the collar, so its convergence still needs the independent order check.

🟢 [Done] Evaluate the terminal ADM condition in both frames for each independent refinement. The direct particular-state evaluation agrees with the accumulated terminal forcing to $9.32\times10^{-40}$ or better at $(55,28)$ and $6.94\times10^{-55}$ or better at $(70,20)$ in the matrix norm. The retained constraint chain closes at stage 105 in all four runs with 197 rows and multiplier rank 13. The terminal archived row spaces of the two frames agree to $6.82\times10^{-16}$ in the bidirectional projection diagnostic for each refinement.

| Decimal digits | Gauss nodes | Homogeneous residual, average / inner | Fixed-source residual, both frames | Terminal master rank |
|---:|---:|---:|---:|---:|
| 55 | 20 | $7.59\times10^{-45}$ / $1.50\times10^{-44}$ | 0.01975442792291574709 | 0 |
| 70 | 20 | $3.99\times10^{-60}$ / $3.34\times10^{-59}$ | 0.01975442792291574709 | 0 |
| 55 | 28 | $1.61\times10^{-44}$ / $4.20\times10^{-44}$ | 0.01975442792291574709 | 0 |

🟢 [Done] The largest change from the baseline fixed-source norm is $6.13\times10^{-40}$ under precision refinement and $2.40\times10^{-32}$ under quadrature refinement. The nonzero signed cosine combination persists. This identifies an incompatibility between the fixed profile and the retained finite-mesh ADM equations at the tested cutoffs. The independent metric and charge-completed momentum still fail at stages 6 and 7. The relative norm of the terminal sampled master map is below $2\times10^{-16}$ in every run.

### Nested radial and constraint-space refinement

🟢 [Done] Add a nested rational four-cell mesh per face by preserving the three-cell nodes and inserting $5/6$ in the inner face and $7/6$ in the outer face. Both inserted nodes lie outside the collar $[7/8,9/8]$. The old spline pieces restrict to the subdivided elements, so the coarse lapse and shift spaces embed in the new test spaces with the same endpoint conditions and continuity. This keeps all test breaks on the tensor mesh.

Use the three-cell archive as the $(3,3)$ reference, with the first count denoting tensor cells and the second lapse and shift test cells per face. Compare it with $(4,3)$ to isolate tensor refinement at fixed tests. Compare $(4,3)$ with $(4,4)$ to isolate test-space refinement at fixed tensor mesh. Assemble both new configurations with `--cells 4 --rational-mesh --nested-four --test-cells 3` or `--test-cells 4`, 55 decimal digits, 20 Gauss nodes, and the existing multiplier and preservation-row cutoffs. Keep the degree-six source coefficients and collar fixed.

🟢 [Done] Verify the test-space inclusion in the assembled functions. A sampled fit using the values and derivatives of the coarse tests gives relative residuals $1.16\times10^{-15}$ for the lapse space and $1.50\times10^{-15}$ for the shift space. The lapse and shift dimensions increase from $(13,38)$ to $(17,50)$. The norms of the lapse-restricted shift Hessian are $1.27\times10^{-53}$ for $(4,3)$ and $1.21\times10^{-53}$ for $(4,4)$, consistent with retaining the existing multiplier treatment. The corresponding kinetic nullities are 12 and 16.

For each closed chain, split its archived terminal compatibility map into sine and cosine blocks. Apply the same coefficient vector before taking either norm. Record the absolute cosine norm for comparison with the previous source criterion and the map-normalized cosine norm to track changes in the amplification through preservation. Compare the sampled master rank and the independent phase-data residuals separately.

🟢 [Done] Close the $(4,3)$ chains at stage 137 in both frames with 229 independent rows and multiplier rank 13. The sampled master field drops from rank 48 to 4. The fixed-source cosine norm is $1.33031383956\times10^{17}$ in each frame, while the sine norm is below $4.2\times10^{-23}$. The leading compatibility column has norm $3.33\times10^{20}$ and its oriented normalized source coefficient is $3.99831\times10^{-4}$. Both the amplification and the normalized mismatch grow from the $(3,3)$ reference when the tensor mesh is refined at fixed tests.

🟢 [Done] Close the $(4,4)$ chains at stage 137 in both frames with 253 independent rows and multiplier rank 13. The sampled master field drops from rank 48 to zero, with a terminal relative map norm of $4.63\times10^{-16}$. The fixed-source cosine norm is $1.39963671124\times10^{17}$ in each frame and the sine norm is below $3.9\times10^{-25}$. The independent metric and charge-completed momentum first fail at stages 6 and 7 for both four-cell settings. The two frames agree in the terminal bidirectional row-space projection to $1.12\times10^{-15}$ for $(4,3)$ and $8.39\times10^{-16}$ for $(4,4)$.

| Tensor / test cells per face | Closure stage | Independent rows | Sampled master rank | Fixed-source cosine norm | Signed coefficient relative to the zeroth cosine column |
|---|---:|---:|---:|---:|---:|
| 3 / 3 | 105 | 197 | 0 | $1.97544\times10^{-2}$ | $5.29683\times10^{-18}$ |
| 4 / 3 | 137 | 229 | 4 | $1.33031\times10^{17}$ | $3.99831\times10^{-4}$ |
| 4 / 4 | 137 | 253 | 0 | $1.39964\times10^{17}$ | $3.99831\times10^{-4}$ |

🟢 [Done] Separate the two refinement effects on the signed cosine equation. With fixed tensor cells, the normalized coefficient vector $\beta$ changes by less than $1.17\times10^{-54}$ in either frame. The increase in the absolute source norm by a factor of 1.05211 follows the increase of the zeroth cosine column from $3.32719\times10^{20}$ to $3.50057\times10^{20}$. The test-space refinement removes the four reachable sampled directions while preserving the normalized source compatibility equation at the measured precision.

### Classification of the four sampled master directions

🟢 [Done] Use the archived terminal constraints to restrict the canonical form. For an orthonormal tangent basis $N$ with $CN=0$, calculate $\Omega_N=N^{\mathsf T}J^{-1}N$. On the average frame the $(4,3)$ tangent has dimension 109 and symplectic rank 34, while the $(4,4)$ tangent has dimension 101 and symplectic rank 2. These ranks describe the full homogeneous phase space after quotienting its characteristic kernel.

🟢 [Done] Add a phase-coordinate snapshot and an independent projection of the extra tests. Reassemble the coarse chart and verify its initial row space and Hamiltonian drift against the archive. In those coordinates export the fine lapse on the metric and on its velocity. For the fine shift row, differentiate the kinetic Legendre transform with respect to a fine shift at the coarse state, retaining the mixed fine/coarse shift Hessian. Restrict these covectors to $N$ and compare the sampled master map on their kernels. Test whether the master map annihilates the characteristic kernel of $\Omega_N$ before interpreting a bracket of the sampled observables.

🟢 [Done] Evaluate the direct projections in both frames at coarse closure. The master map has four independent gauge-invariant components, with characteristic restriction below $1.47\times10^{-14}$ and reduced mutual bracket norm below $1.47\times10^{-14}$. Its restricted row space and that of the fine lapse metric tests agree to $6.19\times10^{-14}$ in the bidirectional projection. The mixed fine/coarse shift Hessian has norm $1.35\times10^{-53}$.

| Added tests on the closed coarse tangent | Restricted test rank | Remaining sampled master rank |
|---|---:|---:|
| Lapse on the metric | 4 | 0 |
| Lapse on the metric velocity | 4 | 4 |
| Shift | 12 | 4 |
| Lapse on the metric and velocity | 8 | 0 |
| Both lapse tests and shift | 16 | 0 |

Reproduce the direct projection with an archived $(4,3)$ state for each gauge and a matching coarse snapshot produced with `--project-refined-tests --max-stage 0`. Pass the snapshot and the average and inner closure archives in that order to `experiments/einstein_terminal_sector_projection.py`.

🟢 [Done] Close the two single-sector chains in the average frame using `--refine-test-sector lapse` and `--refine-test-sector shift` with `--nested-four --test-cells 3`. Keep the source and tensor mesh fixed, using 55 digits, 20 Gauss nodes, and multiplier cutoff $10^{-8}$. Both homogeneous chains close at stage 137. Lapse refinement gives 233 independent rows and sampled master rank zero. Shift refinement gives 253 independent rows and sampled master rank four, with the terminal relative master-map norm unchanged at 0.273 to the reported precision.

🟢 [Done] Match the canonical ranks from the direct projections to those from the full chains. On the coarse quotient the additional normalized test rows are invariant along the characteristic directions to $1.11\times10^{-15}$ and their joint reduced bracket norm is below $2.38\times10^{-16}$ in both frames. The eight independent lapse metric and velocity tests and the twelve shift tests span sixteen joint rows. The measured symplectic ranks after imposing lapse, shift or both are respectively 18, 10 and 2. The single-sector closure computations reproduce the first two ranks in the average gauge. The signed-source residuals are $1.39963\times10^{17}$ for lapse refinement and $1.33031\times10^{17}$ for shift refinement.

| Four-cell test configuration | Symplectic rank | Sampled master rank |
|---|---:|---:|
| Coarse lapse and shift | 34 | 4 |
| Refined lapse only | 18 | 0 |
| Refined shift only | 10 | 4 |
| Refined lapse and shift | 2 | 0 |

### Proper lapse moments at the inserted knots

🟢 [Done] Construct an explicit basis for the lapse-space increment. In $s=r^2$, at each inserted knot $a=r_*^2$ take $(s-a)_+^3$ and $(s-a)_+^4$. Subtract the cubic Hermite polynomial matching value and first derivative at $s=1,4$. Each corrected function has zero seam and wall jets. Its designated third or fourth derivative jumps by $6$ or $24$ at the inserted knot. A coarse spline has zero jumps there. Subtracting these jumps from any refined wall-compatible lapse function leaves a coarse lapse function, so the four corrected functions form a basis of the quotient of fine by coarse lapse tests.

The augmented and standard 17-function lapse bases agree in the sampled value and derivative spans with bidirectional relative defects below $6.28\times10^{-47}$ at 55 digits on both subdivisions.

For a corrected radial function $f(s)$, the original bulk lapse row in the tensor chart is the quadrature of $(4/5)r^2$ times the angular contraction of the tensor amplitudes with

$$
\left(2f-4s f',\ f+2s f',\ 2sf'-f-s(14f'+4sf''),\ f\right).
$$

The angular contraction uses weights $(1,12,2,12)$. The two seam jets vanish for the added functions, so the embedding term in those four lapse rows is zero. Pair the same smearing on both faces and pull the row back by the coarse configuration lift $Tq$. This assembles the jump moments from the original ADM bulk tests. Their restrictions to the closed tangent can then be compared with the sampled master map without choosing a basis of characteristic directions.

🟢 [Done] Add `--trace-lapse-knots` to export the four moments after the original coarse lapse rows, and `--nested-knots 3/4 5/4` for an alternate tensor subdivision. Keep the three-cell lapse and shift trial spaces in both coarse closure runs. Hold the collar $[7/8,9/8]$, the signed degree-six profile, 55 digits, and 20 Gauss nodes fixed. The analyzer `einstein_terminal_sector_projection.py ARCHIVE --trace-knots` reports the mutual kernel defects and the surviving master rank with each knot's pair imposed separately.

🟢 [Done] Both average-frame homogeneous chains close at stage 137 with 229 independent rows and multiplier rank 13 at cutoff $10^{-8}$. On each closed tangent the sampled master rank is four and the symplectic rank is 34. Each inserted knot contributes two independent lapse metric rows and leaves two reachable master directions when imposed alone. Together the four moments have the same kernel as the sampled master map within the precision of the exported matrices.

| Inserted radial knots | Smallest normalized moment singular value | Master on moment kernel | Moments on master kernel | Fixed source compatibility residual |
|---|---:|---:|---:|---:|
| $5/6,7/6$ | $1.88\times10^{-3}$ | $1.07\times10^{-15}$ | $6.43\times10^{-16}$ | $1.33\times10^{17}$ |
| $3/4,5/4$ | $2.52\times10^{-4}$ | $8.45\times10^{-16}$ | $7.48\times10^{-16}$ | $1.40\times10^{16}$ |

The kernel defects use the ambient operator norms. The alternate subdivision repeats the projection on a closed coarse-test tangent in the average frame. The fixed source fails terminal compatibility on both meshes, so the projection yields no sourced transfer amplitude.

🟢 [Done] Reconstruct the regular inner master profiles $\Psi=r^3(1-r^2)^p$ for $p=3,8$ with zero outer data. Set $K=\Psi'+3\Psi/r$ and $H=6\Psi/r-2K+rK'$. The linearized scalar curvature is identically zero. At the seam $H$, $K$ and $K'$ match the outer data, which removes the distributional scalar constraint. The four bulk lapse moments vanish for the exact profiles.

The lapse row is a tensor under the angular Gram pairing. Its coordinates in the spline tensor chart are $(-12f'-4sf'',2f,4f',4f'')$, with derivatives in $s=r^2$. Each coefficient belongs to the piecewise quartic tensor space on the matched subdivision. Consequently the Gram-orthogonal tensor projection preserves each moment exactly, even when it changes the master profile or seam data. For $p=8$ the relative tensor projection errors are $2.57\times10^{-3}$ and $3.96\times10^{-3}$. The projected and unprojected moments differ by less than $1.5\times10^{-54}$ at 55 digits using 30 Gauss nodes per cell. At 20 nodes the quadrature difference from that reference is below $2.3\times10^{-53}$, while at eight nodes it reaches $2.26\times10^{-10}$. The raw projection of the higher-power profile develops nonzero inner seam traces. This check precedes junction and Hamiltonian preservation and does not settle their compatibility. Reproduce with `python3 -B experiments/einstein_lapse_initial_data.py`.

### Preservation of seam-matched master initial data

🟢 [Done] Construct time-symmetric initial states on both subdivisions at the fixed collar half-width $1/8$. Keep the $p=3$ reconstruction exact. For $p=8$, minimize the metric Gram error over master profiles $r^3 F(r^2)$ with $F$ in the piecewise quartic $C^2$ space spanned by interior truncated cubics and quartics and the wall quartic $(1-s)^4$. This space gives $H=K=K'=0$ at the seam and the same relations between $H$, $K$, and $\Psi$ as the continuum reconstruction. The relative $p=8$ metric approximation errors are $0.1140$ and $0.2566$ on the two meshes. Report this approximation separately from the subsequent ADM constraint residuals.

🟢 [Done] Add `--seam-master-controls` to the traced-lapse archive run. Lift both profiles into the ADM chart and evaluate the original frame-charge, flux, energy, shift and kinetic-null groups. At each stage compare the rank of the reachable sampled master field with and without the four additional metric rows. Evaluate the lapse moment velocity after resolving the stage multipliers and also check the part that cannot be removed by the remaining multipliers. Decompose the first rejecting row into the bulk spatial, embedding potential, kinetic and shift-momentum parts of the Hamiltonian, and track the row back through derivatives of the original primary groups.

🟢 [Done] Both controls pass the starting constraints and preservation stages 1–5 in the average frame on both meshes. The starting residuals for the original primary groups are at most $1.28\times10^{-54}$ at 55 digits. Stage 6 adds a single unit row that rejects both profiles.

| Inserted radial knots | Stage 6 row on $p=3$ | Stage 6 row on $p=8$ |
|---|---:|---:|
| $5/6,7/6$ | $5.26854\times10^{-5}$ | $4.89574\times10^{-7}$ |
| $3/4,5/4$ | $1.01795\times10^{-5}$ | $2.59120\times10^{-6}$ |

The bulk spatial Hamiltonian accounts for the full stage 6 contraction on these time-symmetric controls to the displayed precision. The embedding potential contracts below $8\times10^{-58}$, and the kinetic and shift-momentum terms are smaller still. The row comes from preserving a multiplier-orthogonal combination of previously retained constraints. In the charge-adapted decomposition its ancestry includes flux matching, energy matching, time and boost charges, and bulk shift and kinetic-null conditions. The primary-polynomial reconstruction uses derivatives through order six and has residual below $6.2\times10^{-51}$ on both meshes.

The four extra metric moments on the controls have Euclidean norm below $10^{-18}$ in the exported coordinates. On the last accepted tangent, at stage 5, the unresolved first time derivatives have norm below $2.2\times10^{-21}$, while the minimum achievable tangency residual for the full stage 5 constraints ranges from $1.67\times10^{-6}$ to $3.42\times10^{-4}$. The resolved lapse moment velocities therefore do not diagnose the first failing conservation equation. The full sampled master rank remains 48 through stage 10, so exclusion of the two specified phase-space lifts is distinct from exclusion of all states with the same sampled master data.

Use the traced four-cell run with `--seam-master-controls --primary-charge-basis --uniform-multiplier-cutoff 1e-8 --exact-products --audit-frame average --max-stage 137`. Keep the degree-six source weights above, 55 working digits, and 20 Gauss nodes. A shorter archive with `--max-stage 10` can supply the states for `einstein_terminal_sector_projection.py TERMINAL --seam-controls SHORT`. The replay checks the drift, multiplier image, lapse test rows, master sampling, and common stored constraint rows before using the two archives together.

🟢 [Done] Replay both closed average-frame histories. The sampled $p=3,8$ target fields remain attainable by some state through stage 49 with the coarse lapse tests. Stage 50 adds one row and lowers the master rank from 48 to 47 on both meshes. On the stage 49 tangent the new row lies in the restricted master row space to $5.52\times10^{-13}$ and has metric-coordinate norm above $0.9995$ in its unit normalization. The relative projection errors for the two target fields first exceed $10^{-8}$ at this stage. They are $0.003212,0.0009222$ on the original subdivision and $0.007278,0.0003705$ on the alternate subdivision in order $p=3,8$.

| Preservation stage | Coarse master rank | Rank with four extra metric moments | Rank also imposing the unresolved first time derivatives |
|---|---:|---:|---:|
| 0–41 | 48 | 48 | 48 |
| 42 | 48 | 47 | 47 |
| 44 | 48 | 46 | 46 |
| 46 | 48 | 45 | 45 |
| 48 | 48 | 44 | 44 |
| 50 | 47 | 43 | 43 |
| 136, last independent stage | 4 | 0 | 0 |

Each of the four new rows at stages 42, 44, 46 and 48 removes a master direction when the metric moments are already imposed. After projecting out those moments and the earlier constraints, the new rows lie in the restricted master row space to $2.28\times10^{-13}$ or better. The resolved first time derivative conditions produce no further change in sampled master rank at any stage. These are projections on the homogeneous coarse-lapse history with the shift space fixed. The signed source still fails its separate terminal compatibility check.

🟠 [Next] Trace the first master-rank loss at stage 50 and the four earlier moment-conditioned losses to the discrete scalar and momentum identities. Compare their row-space overlaps on a finer tensor mesh with the same lapse and shift tests. Check whether an independently reconstructed, constraint-preserving master evolution keeps the regular radial profiles reachable.

### Relational tests for conformal structure and physical scale

🟢 [Done] Falsify the proposed universal pairwise mutual-information distance $d(A,B)=\ell_0\log(1+I_0/I(A:B))$ for positive $I_0$ and $\ell_0$. Take two independent fair bits $A$ and $C$ and two registers in $B$ that store their classical copies. The joint state is diagonal with four equiprobable entries. It gives $I(A:C)=0$ and $I(A:B)=I(B:C)=\log 2$. The proposed $d(A,C)$ diverges while both legs through $B$ are finite, violating the triangle inequality. Any metric reconstruction based on additional structure must state that structure and test it independently.

🟢 [Done] Verify a local retarded-response difference in the shared-vacuum control. For the real one-excitation Hamiltonian $H_1$ and Hermitian bond operators $X_x$ that create a unit excitation from the vacuum, $i\langle[X_x(t),X_y]\rangle=-2\operatorname{Im}(e^{-iH_1t})_{xy}$ for $t>0$ and $\hbar=1$. For distinct bonds this is zero in the projector model. For nearest neighbors with hopping matrix element $-J$ it starts at $-2Jt+O(t^3)$. The identical vacuum, including all its equal-time reductions, therefore allows different retarded responses even before taking a continuum limit.

🟠 [Next] Test causal reconstruction from dynamics. Use the existing bond-projector and positive-hopping Hamiltonians as a shared-vacuum control, measuring the retarded commutator $i\theta(t)\langle[A_x(t),B_y(0)]\rangle$ with a local bond excitation and a common time unit. The hopping control has a quadratic band edge at gap closure. Test the relativistic common-cone hypothesis in a candidate with propagating gapless clock and matter probes. Control operator overlap, volume, lattice spacing and time units. Require the same limiting cone after one common clock calibration. [Bravyi, Hastings and Verstraete](https://arxiv.org/abs/quant-ph/0603121)

🟠 [Next] Test conformal scale against a physical clock and ruler. Introduce a nondynamical positive reference scale $\chi$ as a diagnostic, with $g_{\mu\nu}\mapsto e^{2\sigma}g_{\mu\nu}$ and $\chi\mapsto e^{-\sigma}\chi$. The metric $\bar g_{\mu\nu}=(\chi/\chi_*)^2g_{\mu\nu}$ is invariant for fixed reference value $\chi_*$. Define the sphere, collar and fixed generalized volume using $\bar g$ in the scale-redundant version of the test. Compare a simultaneous rescaling of $g$ and $\chi$ with a variation that changes $\bar g$ at fixed $\chi$. Derive the scale Ward identity from the same regulated bulk and boundary action, including any explicit breaking terms. Match the Ward residual and the independent physical response before proposing a dynamical scale field. This test uses the Einstein branch and its existing fixed-volume controls.

For a clock variable held Weyl-inert, the local bulk test uses the functional-density combination $2g_{\mu\nu}\,\delta\Gamma/\delta g_{\mu\nu}-\chi\,\delta\Gamma/\delta\chi$. Vary the boundary terms and regulator as well. Check the identity first for a compactly supported scale variation and then for one that reaches the collar, keeping physical boundary data fixed. Compare elapsed clock periods and ruler lengths in dimensionless units when identifying physical scale changes.

🔴 [Later] Test the inertial response of a localized wave packet with the same Hamiltonian that defines the causal cone. Determine the small-momentum dispersion and response to a conserved gravitational source using independently fixed clock and ruler units. Compare inertial and gravitational coupling via the soft-source response for more than one probe. Keep cosmology after these tests, where any expansion claim must be expressed through dimensionless clock and ruler observables.

## Established results

| Test | Result |
|---|---|
| Nearest-neighbor Bell pairs | The diffusion window has spectral dimension three. Shortest paths converge locally to Manhattan distance. The diffusion metric is Euclidean, and the pullback of the BKM metric from single-vertex states is degenerate because those states are identical. |
| Dynamics of a fixed vacuum | A sum of bond projectors and a hopping Hamiltonian can share the same unique vacuum while producing different propagation. At critical positive hopping, the dispersive branch closes quadratically and the vacuum becomes degenerate. |
| Linearized gravity benchmark | First-class constraints leave two positive-energy transverse-traceless (TT) polarizations. The Hamiltonian constraint with a conserved matter source controls the static Newtonian response. A periodic Poisson problem requires a mean-zero density perturbation. An isolated positive mass uses asymptotically flat boundary conditions. |
| Planar entropy | The nearest-neighbor area density is proportional to $\lVert n\rVert_1$ and varies by a factor of $\sqrt3$ with the unit normal $n$. An asymptotically uniform distribution of bond directions makes the planar entropy density and long-wavelength diffusion isotropic. The baseline coefficient is set by the chosen bond entanglement. |

## 1. Curved boundaries in the flat reference model

🟢 [Done] Established the area law and controlled the lattice and bond-length errors for spheres and ellipsoids. Reproduce the checks with `python3 experiments/area_response.py`.

For a region $E$ and bond displacement $v$, the starting points of crossing bonds lie in $E\triangle(E-v)$. Averaging over the lattice origin in a unit cell makes the crossing count times $a^3$ exactly equal to the volume of this symmetric difference. At a fixed origin, any counting discrepancy lies within $O(a)$ of one of the two boundaries. For spheres and ellipsoids of size $r$ and fixed axis ratios, the volume error is $O(ar^2)$, uniformly in the origin.

For $E=T B_1$, an ellipsoid obtained from the unit ball, and $d=|T^{-1}v|\le2$,

$$
|E\triangle(E-v)|
=2\pi |\det T|\,d(1-d^2/12).
$$

With isotropic bond directions of length $L$, $m_a$ directions, and entropy $s_a=2\eta_0 a^3/(m_a L)$ per bond, the leading entropy is $\eta_0 A(E)$. This follows from the transformed area element $|\det T|\,|T^{-\mathsf T}u|d\Omega$. The exact sphere ratio in the origin-averaged, equal-length model is $S/(\eta_0 A)=1-L^2/(12r^2)$. Relative errors are $O(a/L)$, $O((L/r)^2)$, and the error from approximating the angular distribution and bond lengths. At the finest tested lattice, the maximum crossing-volume error over the two tested origins was 0.044% for the sphere and 0.082% for the ellipsoid.

🟠 [Next] Extend the result to a nonuniform reconstructed metric for a dynamically admissible perturbation. Resolve the $r^4$ curvature signal against the errors in the leading $r^2$ area term using the protocol below.

### Order of limits for a curvature measurement

Use $L_{\rm box}$ for the box size, $L_{\rm bond}$ for the interaction length, $a$ for the lattice spacing, $r$ for the physical radius of the reference ball, and $\epsilon$ for the dimensionless perturbation amplitude. Fix a macroscopic length $R_*$, set by the perturbation or curvature scales, independently of $r$. Fix the physical clock gap $\Omega$, the renormalization prescription, and the definition of the region before taking these limits.

For a matched observable $\mathcal O$ such as $S_{\rm UV}-\eta_0 A_h$, let $\Delta_\epsilon\mathcal O(r)$ be its difference from the reference vacuum. The two regions in this difference have the same physical volume. Take the limits in the following order, from innermost to outermost:

$$
\mathcal C_{\mathcal O}
=\lim_{r/R_*\to0}
\frac{R_*^2}{\eta_0 r^4}
\lim_{\epsilon\to0}
\frac{1}{\epsilon}
\lim_{\substack{L_{\rm bond}\to0\\a/L_{\rm bond}\to0}}
\lim_{L_{\rm box}\to\infty}
\Delta_\epsilon\mathcal O(r).
$$

First take the thermodynamic limit at fixed lattice and physical ball. Then take the continuum limit at fixed $r>0$ and $\epsilon$, with $a/L_{\rm bond}\to0$ along a declared regulator family. Form the first variation at fixed $r$ in that continuum theory, then take the small-ball limit. Match divergent coefficients and subtractions in the same regulator before the continuum limit. This ordering also avoids differentiating lattice boundary membership, which can change in steps at a fixed origin. A derivative taken first on an averaged or smoothly defined lattice region can replace this ordering only with a uniform estimate that justifies exchanging the derivative and continuum limit.

For a finite numerical sequence, set $t=r/R_*\to0$. With a finite positive area coefficient $\eta_0$, the curvature signal in the first variation has scale $\eta_0 r^4/R_*^2$. If an error multiplies the leading $\eta_0 r^2$ term, its dimensionless size must be $o(t^2)$. In particular, where the Section 1 estimates apply, require

$$
\frac{a}{L_{\rm bond}}=o(t^2),\qquad
\left(\frac{L_{\rm bond}}r\right)^2=o(t^2),\qquad
E_{\rm angular}+E_{\rm box}=o(t^2).
$$

Here $E_{\rm angular}$ includes angular quadrature and bond-length approximation errors, and $E_{\rm box}$ is the residual finite-volume error relative to the leading area scale. One sufficient schedule for these particular lattice and bond-length errors is $L_{\rm bond}/R_*=t^{2+\delta}$ and $a/L_{\rm bond}=t^{2+\delta}$ with $\delta>0$. This schedule supplements the hierarchy $a\ll L_{\rm bond}\ll r\ll R_*$. For a nonuniform metric, derive the error bounds for the actual reconstruction and include any additional terms. Bound the errors for the first variation itself. If the available error estimates bound only the two raw entropy values, the resulting error after division by $|\epsilon|$ must still be $o(t^2)$ on the normalized area scale. Control finite-difference bias separately. In particular, geometry and reference-state subtraction must be recomputed for each perturbation amplitude.

An infinite-clock-gap study is a separate limit. Record explicitly whether $\Omega\to\infty$ is taken at fixed $a$ before the continuum, after the continuum at fixed physical $\Omega$, or along a specified joint scaling $\Omega(a)$. Section 2 demonstrates that the first two orders need not agree.

### Nonuniform fixed-volume ball test

🟢 [Done] Isolated a curvature-order counterexample in the isotropic bond response with the leading uniform response removed at the ball center. Run [curved_ball_entropy_filter.py](experiments/curved_ball_entropy_filter.py).

In the equal-length isotropic bond family, multiply the reference entropy of each bond by $\lambda(x)=1+\epsilon f(x)$ at its midpoint. For bounded smooth $f$ and sufficiently small $\epsilon$, each change is realized by varying the Schmidt coefficients of the bond. Take the continuum limit at fixed ball size and perturbation amplitude according to the preceding protocol. The weighted bond midpoint approaches the crossing point as the bond length tends to zero, so the leading entropy in the reference coordinates is $\eta_0\int_{\partial B}\lambda\,dA_{\rm flat}$. This uses the isotropic direction distribution and the same origin-averaged counting prescription or its controlled fixed-origin limit. The limit here is sequential; the calculation does not assume the flat finite-bond $O((L_{\rm bond}/r)^2)$ error estimate for a general nonuniform reconstructed metric.

The diffusion principal symbol is $\lambda(x)\delta^{ij}$ with the reference diffusion-time normalization, so $h_{ij}=\lambda^{-1}\delta_{ij}$. The first derivatives of $\lambda$ also affect the drift, which does not enter the principal symbol. The induced area element in three spatial dimensions is $\lambda^{-1}dA_{\rm flat}$. Hence the entropy per unit physical area is $\eta_0\lambda^2$ in this continuum model. For the ball tracked at fixed physical volume, the reference integrand of $S_{\rm UV}-\eta_0 A_h$ vanishes pointwise. The boundary displacement therefore produces no term in the first variation of this difference:

$$
R_{\rm UV}(r)=2\eta_0 \int_{\partial B_r^{(0)}} f(x)\,dA_0.
$$

Choose $f(x)=\cos(kz)-1$ and center at $z=0$. This has $f(0)=0$ and $\Delta f(0)=-k^2$. It removes the $r^2$ term in the residual while the spatial scalar curvature changes by $\delta R^{(3)}=2\Delta f$. The exact spherical mean of $f$ is $\sin(kr)/(kr)-1$. Thus

$$
\delta A_h|_V=\frac{4\pi}{15}k^2r^4+O(k^4r^6),\qquad
R_{\rm UV}(r)=-\frac{4\pi}{3}\eta_0 k^2r^4+O(\eta_0 k^4r^6).
$$

For the area check, a conformal perturbation $h=(1-\epsilon f)I$ gives $\delta A_h|_V=A_0(\langle f\rangle_{\rm ball}-\langle f\rangle_{\rm surface})$, where $A_0=4\pi r^2$. This includes the boundary displacement needed to hold the physical volume fixed. At first order the same result applies to the geodesic ball because the round reference sphere is stationary for volume-preserving shape changes. Independent numerical angular and radial integrals over four radii give $R_{\rm UV}/(\eta_0\delta A_h|_V)\to-5$.

With $R_*=1/|k|$, the normalized curvature residual tends to $-4\pi/3$. A constant area coefficient fails on this state family if its tangent is admitted as a physical perturbation. The construction establishes a valid microscopic state variation and a nonzero geometric response. It does not show that a particular stable low-energy Hamiltonian admits the spatial profile in its physical sector. Accordingly, the dynamical candidate remains inconclusive unless its allowed perturbations are specified independently. In particular, removing only a homogeneous mode does not itself prove the required local entropy response on the remaining admissible profiles.

### Dynamical admissibility of the nonuniform bond perturbation

🟢 [Done] Constructed a positive local bond Hamiltonian, specified its low-energy window before the entropy test, and checked that the nonuniform tangent is admissible. The $r^4$ mismatch persists for this dynamical candidate. Run [low_energy_curved_ball.py](experiments/low_energy_curved_ball.py).

Use the isotropic bond-product reference states from the preceding test. Each unoriented displacement type has one bond anchored at each cubic lattice site. Write its reference state as $|\phi\rangle=\cos\theta_a|00\rangle+\sin\theta_a|11\rangle$ and choose the orthogonal excitation $|\chi\rangle=\partial_\theta|\phi\rangle$. For bond $e$, set $b_e^\dagger=|\chi\rangle_e\langle\phi|$ and $Q_e=I-|\phi\rangle_e\langle\phi|$. In each displacement type connect anchor sites that differ by one lattice step. The resulting independent hopping graphs have degree six. Their couplings have physical diameter of order $L_{\rm bond}+a$, which vanishes in the continuum limit. On a periodic box define

$$
H_a=(m+6J_a)\sum_eQ_e
-J_a\sum_{\langle e,e'\rangle}(b_e^\dagger b_{e'}+b_{e'}^\dagger b_e),
\qquad J_a=\mathcal D/a^2,\quad m,\mathcal D>0.
$$

The two-site hopping bound gives $H_a\ge m\sum_eQ_e$. The reference state is a unique zero-energy ground state at finite volume, and there is no zero-mode degeneracy. The $\chi$ one-excitation sector is exactly invariant. For every bond type its dispersion is

$$
E_a(\mathbf q)=m+4\mathcal D a^{-2}\sum_i\sin^2(q_i a/2)
\longrightarrow m+\mathcal D|\mathbf q|^2 .
$$

Define admissible first-order perturbations by the excited spectral subspace below a fixed physical energy $E_{\rm cut}$. Choose $E_{\rm cut}>m$ independently of the entropy calculation. The window may contain other excitations; the test tangent lies in the invariant one-excitation sector. Within this spectral window select $k$ so that $m+\mathcal D k^2<E_{\rm cut}$. Multiply the entropy at each bond midpoint by $1+\epsilon[\cos(kz)-1]$. The tangent is proportional to the sum of single $\chi$ excitations weighted by that profile. The bond midpoint only adds orientation-dependent phases to the two nonzero Fourier modes. The tangent therefore has spectral support exactly at $\mathbf q=0$ and $\mathbf q=\pm k\hat z$, below $E_{\rm cut}$ for all sufficiently fine lattices. This is an initial-state perturbation; it evolves under $H_a$ and is not a stationary source. A commensurate sequence of periodic boxes gives the thermodynamic limit of the profile. The spectral criterion is for the tangent of the state at the vacuum, the quantity used by the first-variation filter.

To verify that this perturbation need not become singular as the bond regulator is removed, choose the continuum path $a=L_{\rm bond}\exp(-\ell_*/L_{\rm bond})$ for a fixed physical length $\ell_*>0$ and grow the number of direction types $m_a$ polynomially in $\ell_*/L_{\rm bond}$. The reference entropy per bond is $s_a=2\eta_0a^3/(m_aL_{\rm bond})$. For the small Schmidt probability $p_a=\sin^2\theta_a$, one has $s_a\sim p_a\log(1/p_a)$ and the squared angular derivative with respect to the fractional entropy change is $\theta_a'^2\sim s_a/[4\log(1/p_a)]$. Since $L_{\rm bond}\log(1/p_a)\to3\ell_*$,

$$
\frac{m_a}{a^3}\theta_a'^2\ \longrightarrow\ \frac{\eta_0}{6\ell_*}.
$$

Thus the tangent norm per physical volume is finite and nonzero for a nonzero spatial mean of $f^2$. The quadratic energy per volume is finite as well, by the spectral bound. At fixed small amplitude the product states also have bounded energy density on this path. To see this, let $\alpha_e$ be the relative rotation of bond $e$, $u_e=\sin\alpha_e$, and $w_e=u_e\cos\alpha_e$. The energy equals $m\sum_e u_e^2+J_a\sum_{\langle e,e'\rangle}(w_e-w_{e'})^2+6J_a\sum_e u_e^4$. The first sum per volume is bounded by the squared angular derivative density, the second by smoothness of the midpoint profile and $J_a a^2=\mathcal D$, and the last vanishes as $a/m_a$ at fixed amplitude. This path is a chosen regulator family, not a dynamically predicted scale relation.

Take the continuum at fixed $r$ and small fixed $\epsilon$ and then take the first variation, as in the Section 1 protocol. For the matched physical ball centered at $z=0$, the previous area and entropy calculation applies because the Hamiltonian leaves the reference state and regional algebra unchanged. It yields

$$
\delta A_h|_V=\frac{4\pi}{15}k^2r^4+O(k^4r^6),\qquad
R_{\rm UV}=-\frac{4\pi}{3}\eta_0 k^2r^4+O(\eta_0k^4r^6).
$$

With the independent spectral window, the model therefore fails the Einstein entropy-response filter. This rules out the specified positive-hopping realization, not all possible bond dynamics. The numerical check uses $m=0.25$, $\mathcal D=0.5$, $k=0.8$, and $E_{\rm cut}=0.65$. The limiting energies of the uniform and nonuniform tangent components are $0.25$ and $0.57$. It verifies the Fourier action, the regulator scaling of the tangent, and the fixed-volume coefficient separately. The thermodynamic and continuum arguments are analytic.

## 2. First variations of entropy and the diffusion metric

### Uniform entanglement perturbation

🟢 [Done] Found a fixed-volume counterexample and determined its excitation energy in the regular positive-hopping model. Reproduce the checks with `python3 experiments/area_response.py` and `python3 experiments/uniform_mode.py`.

Uniformly scaling the bond entropies by $\lambda$ scales the unnormalized diffusion generator by $\lambda$. With the diffusion-time normalization fixed at the reference state, $h_\lambda=\lambda^{-1}h_1$. A ball of fixed physical radius $r$ therefore has coordinate radius $\sqrt\lambda r$. Its physical area is constant, while its leading entropy is $S_\lambda=\eta_0\lambda^2 A_h$. In the origin-averaged finite-length sphere calculation this becomes $S_\lambda=\eta_0 A_h[\lambda^2-\lambda L^2/(12r^2)]$. The entropy variation is already nonzero at order $r^2$. At a fixed origin on a finite lattice, crossing counts vary in steps, so differentiation is performed on the averaged formula or its continuum limit.

For a bond vacuum $\cos\theta|00\rangle+\sin\theta|11\rangle$, with $0<\theta<\pi/4$, the entropy derivative with respect to $\theta$ is nonzero. Its uniform tangent is the equal superposition of one orthogonal bond excitation. On a regular hopping graph of degree $z$, this is the bottom of the excitation band, with energy $m=\Delta-zJ$, where $\Delta$ is the local excitation cost and $J\ge0$ is the hopping strength. The operator bound $H\ge m\sum_e Q_e$, with $Q_e$ the projector onto the complement of the bond vacuum, proves that $m>0$ gaps every excitation. At $m=0$ the tangent is an exact zero mode, and for $m<0$ the bond vacuum is unstable. For a uniform bond rotation by $\epsilon$, the variational energy is $M[m\sin^2\epsilon+zJ\sin^4\epsilon]$ for $M$ bonds. At criticality this energy starts at fourth order even though the tangent is an exact zero mode.

### Traceless tensor perturbation

🟢 [Done] Tested whether excluding the uniform entropy perturbation is sufficient for local area matching. It is insufficient for equal-length independent bonds. Reproduce the angular and ellipsoidal checks with `python3 experiments/tensor_response.py`.

Let $Q$ be a real symmetric traceless matrix, and vary the bond entropies on the isotropic shell by the factor $1+\epsilon\,u^{\mathsf T}Qu$, where $u$ is the unit bond direction. This family is realized by varying the Schmidt coefficients of the pure bonds for sufficiently small $\epsilon$. Its angular mean variation vanishes. Normalize the baseline diffusivity to $I$ and keep that normalization fixed. The fourth spherical moment gives $\delta h^{-1}=(2/5)Q$, where $\delta\$ denotes differentiation in $\epsilon$ at zero. For a fixed coordinate plane with unit normal $n$, the induced metric area changes by $\delta dA_h/dA=(1/5)n^{\mathsf T}Qn$. Meanwhile, the bond-crossing entropy per coordinate area changes by

$$
\frac{\delta(dS/dA)}{\eta_0}
=2\langle |u\cdot n|u^{\mathsf T}Qu\rangle_{S^2}
=\frac14n^{\mathsf T}Qn.
$$

For $n$ along the polar axis, the normalized averages of $|u\cdot n|u_z^2$ and $|u\cdot n|u_x^2$ are $1/4$ and $1/8$. Tracelessness gives the result for any orientation. The local difference is therefore $\eta_0 n^{\mathsf T}Qn/20$. A sphere averages this difference to zero at first order. A volume-preserving ellipsoid can retain it. For $Q=\operatorname{diag}(1,-1,0)$ and the unit sphere deformed by $\exp(tQ)$, the derivative at $t=0$ of $\int n^{\mathsf T}Qn\,dA$ is $-64\pi/15$. The metric perturbation itself preserves volume at first order because $\operatorname{tr}Q=0$. This is a counterexample to local matching and to matching on general fixed-volume regions. Spherical entanglement equilibrium and the realization of a physical TT excitation remain separate tests.

A degree-four angular perturbation $P_4(u_z)$ also has zero diffusivity variation, by orthogonality to all polynomial angular components of degree at most two. For a plane normal to the polar axis its fractional entropy response is $2\int_0^1 zP_4(z)\,dz=-1/24$. Thus the second moment that defines the diffusion metric does not determine the full first variation of boundary entropy.

### Two-shell matching and the tensor polarization test

🟢 [Done] Constructed an exactly matched two-shell direction and tested whether rotational symmetry protects it or reduces it to two propagating modes. Reproduce the exact coefficient and quadratic-kernel checks with `python3 experiments/two_shell_response.py`.

Take two isotropic bond populations at lengths $L$ and $2L$, with the same number of directions and the same reference entropy per bond. Let $q_1$ and $q_2$ be their relative quadrupolar amplitudes, multiplying the same traceless tensor $Q$. The entropy weights are proportional to $sL$, and the diffusion weights to $sL^2$. The two coefficients of $n^{mathsf T}Qn$, after dividing the entropy response by $eta_0$, are

$$
C_{
m entropy}=rac{q_1+2q_2}{12},qquad
C_{
m metric}=rac{q_1+4q_2}{25},qquad
C_{
m entropy}-C_{
m metric}=rac{13q_1+2q_2}{300}.
$$

Thus $q=(-2,13)$ gives $C_{
m entropy}=C_{
m metric}=2$. The opposite signs are essential for this choice of reference shell populations and lengths. The microscopic bond entropies remain positive for sufficiently small perturbations. The matching fixes a relative amplitude in the response sector. It does not set the baseline gravitational coupling.

To test dynamical mode selection at quadratic order, introduce canonical traceless tensor coordinates in each shell, with their linear normalization chosen so that they represent the two relative quadrupolar amplitudes. Write $hat f=(-2,13)/sqrt{173}$ and $hat g=(13,2)/sqrt{173}$. For each tensor component, choose a unit kinetic term and the squared-frequency kernel

$$
K(mathbf k)=c_T^2|mathbf k|^2 I_2+M^2hat ghat g^{mathsf T},qquad M>0.
$$

It is positive semidefinite. The matched combination $hat f$ has $omega=c_T|mathbf k|$ and the orthogonal combination $hat g$ has $omega^2=M^2+c_T^2|mathbf k|^2$. This is a quadratic comparison model, and its kernel deliberately uses the amplitude ratio derived from area matching. The shell variables are independent of the scalar and degree-four sectors at this order if rotations are exact. A separate microscopic construction must establish those sectors and control their responses. The two shell copies transform in the same tensor representation, so rotations permit arbitrary real symmetric shell mixing. Even while retaining one zero eigenvalue, a rotation of the soft shell eigenvector away from $hat f$ generically produces a nonzero local area residual.

**Polarization obstruction.** Each soft shell combination contains five unconstrained components of a traceless symmetric spatial tensor. In an unconstrained quadratic model with a positive nonsingular kinetic matrix, an analytic spatial kernel, and exact rotational symmetry of the zero-momentum kernel, a gapless tensor eigenspace at zero momentum contains a full spin-two multiplet. Indeed, rotations act irreducibly on its five components, and the zero-momentum kernel acts as the identity in those tensor indices times a matrix acting on the shell indices. Continuity then gives at least five branches with energies tending to zero as momentum tends to zero. A finite gradient penalty for the divergence changes dispersions but leaves this counting intact. Leaving only two physical polarizations requires a mechanism outside these hypotheses, such as a gauge constraint that removes canonical degrees of freedom for nonzero momentum. The quadratic model above therefore passes the area test in its selected direction and fails the polarization test.

### Local constraint and dispersion test

🟢 [Done] Built a first-class constrained comparison model with two tensor polarizations and identified an obstruction to linear dispersion in its local traceless sector. Reproduce the constraint and dispersion checks with python3 experiments/tensor_constraint.py.

Use the matched shell combination as a traceless symmetric canonical field $q_{ij}$ with traceless momentum $p_{ij}$. Keep the orthogonal shell combination massive and decoupled. In the matched sector impose $C_i=-\partial_j p_{ij}=0$. The constraints commute and generate $\delta q_{ij}=\operatorname{ST}(\partial_i\xi_j)$, where $\operatorname{ST}$ symmetrizes and removes the trace. The gauge map has rank three at nonzero momentum, so five canonical pairs reduce to two. The spatially constant sector is excluded from this finite periodic comparison.

Take an isotropic, parity-even local quadratic Hamiltonian with ordinary positive kinetic term $p_{ij}p_{ij}/2$, no momentum-coordinate mixing, and a symmetric potential kernel on traceless tensors. Gauge invariance requires the kernel to annihilate the gauge shifts and ensures conservation of $C_i$. At order $|k|^2$, rotational covariance gives

$$
(K_2Q)_{ij}=a|k|^2Q_{ij}+b\,\operatorname{ST}(k_iQ_{j\ell}k_\ell).
$$

For momentum along the third axis, the two vector gauge directions have eigenvalue $|k|^2(a+b/2)$. The scalar gauge direction has eigenvalue $|k|^2(a+2b/3)$. Both must vanish, forcing $a=b=0$. A constant rotationally invariant kernel also vanishes if it annihilates the gauge shifts. The obstruction concerns this field content, constraint, and kinetic term.

A positive local kernel is $K_4=\kappa |k|^4\Pi^{\rm TT}(k)$ with $\kappa>0$. The factor $|k|^4$ cancels the projector denominators and makes the symbol polynomial. It annihilates the same gauge directions and gives $\omega=\sqrt{\kappa}|k|^2$ for each of the two physical modes. A kernel $c_T^2|k|^2\Pi^{\rm TT}$ would give linear dispersion but contains a spatial inverse Laplacian in the traceless variables. This comparison establishes two local constrained modes with quadratic dispersion.

The shell ratio is fixed by construction. The local algebraic area residual vanishes along the selected shell direction. Establishing entropy matching for a physical region still requires a prescription for its boundary under gauge transformations. The model also leaves the microscopic vacuum and the matter source constraint open.

### Local linear dispersion and gauge-allowed shell mixing

🟢 [Done] Restored the spatial trace in a local constrained comparison model, defined its area response for a tracked boundary, and tested a gauge-invariant coupling to the massive shell. Reproduce the checks with [gauge_shell_mixing.py](experiments/gauge_shell_mixing.py).

Take the full symmetric spatial metric perturbation $h_{ij}$ with conjugate momentum $\pi^{ij}$ and use the vacuum linearized Einstein Hamiltonian. Lapse and shift impose $C=\partial_i\partial_jh_{ij}-\nabla^2h_{ii}=0$ and $C_i=-2\partial_j\pi^{ij}=0$. These four linear first-class constraints leave two canonical pairs at nonzero spatial momentum. With the standard sign of the Einstein action the reduced vacuum Hamiltonian has positive kinetic and gradient energy and $\omega=c_T|k|$. The trace is part of the constrained field; it adds no propagating scalar in this benchmark. The construction assumes flat reference geometry and the linearized Einstein Hamiltonian.

For a specified surface, let $\zeta^i$ be its embedding displacement from a reference embedding and let $P^{ij}$ project onto the tangent plane. On a specified reference time slice its linear area variation is

$$
\delta A=\frac12\int dA_0\,P^{ij}
\left(h_{ij}+\partial_i\zeta_j+\partial_j\zeta_i\right).
$$

The tangential derivatives of $\zeta$ in this formula depend only on the boundary displacement. Under a spatial gauge transformation $h_{ij}\mapsto h_{ij}+2\partial_{(i}\xi_{j)}$ and $\zeta^i\mapsto\zeta^i-\xi^i$, the geometric result is unchanged. This verifies covariance after specifying which surface is tracked. A microscopic prescription for selecting that surface and defining its entropy remains necessary.

Now include a gauge-inert massive traceless tensor $b_{ij}$ representing the independent shell combination with a nonzero area residual. Use the reconstructed spatial metric as $h$ and take the leading residual to be $\beta n^i n^j b_{ij}$, with $\beta\ne0$ set by the shell normalization. A symmetry-allowed local interaction is proportional to $b^{ij}R^{(1)}_{ij}[h]$, with $R^{(1)}_{ij}$ the linearized spatial Ricci tensor. It commutes with the momentum constraints because $R^{(1)}_{ij}$ is invariant under the linear spatial gauge shift on flat space. It commutes with the Hamiltonian constraint because both depend only on coordinates. Thus the extra interaction preserves the linear constraint evolution.

On each TT component $R^{(1)}_{ij}=|k|^2 h_{ij}/2$. Absorb the factor of two and the field normalizations into the real mixing coefficient $\gamma$. With unit reduced kinetic terms the squared-frequency matrix in the TT sector is

$$
K(k)=
\begin{pmatrix}
c_T^2|k|^2 & \gamma|k|^2\\
\gamma|k|^2 & M^2+v^2|k|^2
\end{pmatrix}.
$$

For $M>0$, $c_T>0$, $v>0$, and $\gamma^2<c_T^2v^2$, this matrix is positive for nonzero $k$. The non-TT massive components decouple from the reduced vacuum TT modes at quadratic order by rotations about $k$. The light branch has

$$
\omega_-^2=c_T^2|k|^2-\frac{\gamma^2}{M^2}|k|^4+O(|k|^6),
\qquad
\frac{b^{\rm TT}}{h^{\rm TT}}=-\frac{\gamma}{M^2}|k|^2+O(|k|^4).
$$

The two light polarizations retain their linear limiting speed. Gauge symmetry permits a local area residual starting at two spatial derivatives, even though the derivative-free matching survives. The residual above is local; its integral on a specific boundary may cancel. In particular, a spherical angular average for a single transverse plane wave can vanish by rotational symmetry. The calculation therefore does not establish failure of spherical entanglement equilibrium. It shows that the two-derivative response must be tested separately from the leading area density. The model imports the metric constraints and selects the entropy observable by construction, so it is a comparison model for microscopic candidates.

### Static conserved source and a fixed-volume ball

🟢 [Done] Tested the static coupling and integrated the local entropy residual on a fixed-volume ball. The calculation is linear in a prescribed conserved source in the comparison model. Reproduce the checks with [static_ball.py](experiments/static_ball.py).

Use $T_{00}=\rho_k\cos(kz)$, $T_{0i}=T_{ij}=0$ on flat background. This source obeys linear conservation and has zero mean in a periodic box. It represents a density perturbation or an external probe. Use $g_{00}=-1-2\Phi$ and $h_{ij}=-2\Psi\delta_{ij}$ in static scalar gauge. Write $A_E=1/(16\pi G_0)$ for the independently specified Einstein-action coefficient and take the static energy mixing to be $g\,b^{ij}R^{(1)}_{ij}$ with unit-normalized massive-shell energy. The symbol $g$ here denotes the coupling, with its sign fixed by the static energy, and its normalization need not equal the reduced TT matrix element in the preceding section.

The lapse constraint gives $\nabla^2\Psi=4\pi G_0\rho$, unchanged by the mixing because the added interaction is lapse independent at this order. The trace-free spatial Ricci tensor is $(\partial_i\partial_j-\delta_{ij}\nabla^2/3)\Psi$. For $D=M^2+v^2 k^2$ and $Q_{ij}=\hat z_i\hat z_j-\delta_{ij}/3$, eliminating the massive static field gives

$$
\Psi_k=-\frac{4\pi G_0}{k^2}\rho_k,\qquad
b_{ij}=\frac{g k^2\Psi_k}{D}Q_{ij}\cos(kz).
$$

The trace spatial equation in this normalization is $4A_E\nabla^2(\Phi-\Psi)=g\partial_i\partial_j b_{ij}$. Its Fourier solution gives the coupling measured by the nonrelativistic potential,

$$
-\frac{k^2\Phi_k}{4\pi\rho_k}
=G_0\!\left[1+\frac{g^2 k^2}{6A_E D}\right].
$$

Thus the static curvature coupling is exactly $G_0$ at this order, and the force coupling tends to $G_0$ as $k\to0$ with a finite-wavelength correction. The entropy-area prescription gives $G_\eta=1/(4\eta_0)$ independently. Equality in the long-wavelength limit holds precisely if $4\eta_0G_0=1$. The two coefficients are separate inputs in this model, and the computation only tests their matching. No independent microscopic prediction of either coefficient is assumed.

Center the ball at the crest $z=0$ and fix its physical volume to the flat reference volume $4\pi r^3/3$. The area change from the metric and boundary displacement is $\delta A|_V=2A_0(\langle\Psi\rangle_{\rm ball}-\langle\Psi\rangle_{\rm surface})$, where $A_0=4\pi r^2$. This follows by imposing the volume constraint on the mean boundary displacement. The flat sphere is stationary against volume-preserving shape changes, so the first-order area result also applies to the corresponding geodesic ball. For $kr\ll1$, $\delta A|_V=-(32\pi^2/15)G_0\rho_k r^4+O(r^6)$ at fixed $k$.

For the independent local entropy residual $\beta n^i n^j b_{ij}$, the field $b$ is already linear in the source, so the first-order integral uses the unperturbed sphere. The constant angular term vanishes. The first surviving term follows from $\int_{S^2}(\mu^2-1/3)\cos(kr\mu)\,d\Omega=-(8\pi/45)(kr)^2+O((kr)^4)$. The resulting fixed-volume residual is

$$
\left.\delta S_{\rm UV}\right|_V-\left.\eta_0\delta A\right|_V
=\frac{32\pi^2\beta gG_0}{45D}\,k^2\rho_k r^4+O(r^6).
$$

At fixed nonzero $k$ this survives at the small-ball curvature order. Relative to $\eta_0\delta A|_V$ its leading coefficient is $-\beta g k^2/(3\eta_0D)$. The term vanishes in the long-wavelength source limit at fixed amplitude in the linear response coefficient, or when $\beta g=0$. A single constant tidal tensor on the reference sphere would miss this term. The numerical probe uses $\eta_0$ chosen to match $G_0$ at zero momentum and verifies both the finite-wavelength force correction and the $r^4$ residual scaling. The prescribed density mode does not itself provide a conformal matter state or its modular entropy. The calculation establishes a mismatch in the modeled UV response, while the full generalized entropy balance remains open.

### CFT modular response and the full first variation in the comparison model

🟢 [Done] Evaluated the vacuum-subtracted CFT state contribution for a static conserved density mode. It cancels the area term at the matched Einstein coupling and leaves the massive-shell entropy residual. Reproduce the quadrature with [cft_ball_balance.py](experiments/cft_ball_balance.py).

Use a free massless Weyl fermion in 3+1 dimensions. In a large infrared box take two positive-energy one-particle modes of the same helicity and momenta $\mathbf p_\pm=(p_\perp,0,\pm k/2)$, with $p_\perp>0$. Their energies are equal, $E=\sqrt{p_\perp^2+k^2/4}$. Form the equal-weight sum and difference of the two one-particle states, choosing their relative phase so that the spinor overlap is real. Each superposition is stationary. For unit-normalized spinors the overlap magnitude is $p_\perp/E$, so the energy-density interference is nonzero. For each state form a positive statistical mixture of the vacuum and that excitation and differentiate the two mixture paths at zero admixture. Their difference removes the common homogeneous stress tensor and selects $\delta\langle T_{00}\rangle=\rho_k\cos(kz)$. Averaging the prepared mixtures over rotations about the wave axis projects onto the scalar sector. Conservation of the free stress tensor ensures that the nonzero Fourier mode satisfies $k\,\delta T^{z\nu}=0$. Transverse stresses need not vanish and can affect the lapse equation, but do not enter the Hamiltonian constraint or the vacuum ball's state modular response. The box is a normalization regulator for the stationary Fourier mode. The modular kernel used below is the infinite-flat-space vacuum kernel, and the comparison is made per unit Fourier amplitude in that limit.

For the reference sphere of radius $r$, the CFT entanglement first law on the fixed flat background gives

$$
\delta S_{\rm matter}
=2\pi\int_{B_r}w\,\delta\langle T_{00}\rangle\,d^3x,
\qquad
w=\frac{r^2-|x|^2}{2r}.
$$

This is the state variation of vacuum-subtracted matter entropy, with the usual ball modular Hamiltonian for the fermionic CFT. A shift of the surface acting on this already first-order matter integrand contributes only at second order. Geometry-dependent vacuum terms belong to the assumed UV/geometry response in this comparison. [Casini, Huerta, and Myers, spherical vacuum modular flow](https://arxiv.org/abs/1102.0440) · [Jacobson, state and geometry variations](https://arxiv.org/abs/1505.04753)

Use $\nabla^2\Psi=4\pi G_0\,\delta\langle T_{00}\rangle$. At the boundary $w=0$ and $\partial_nw=-1$, while $\nabla^2w=-3/r$ in the bulk. Integration by parts gives

$$
\delta S_{\rm matter}
=\frac{1}{2G_0}\left(\int_{\partial B_r}\Psi\,dA_0-\frac{3}{r}\int_{B_r}\Psi\,dV_0\right)
=-\frac{\delta A|_V}{4G_0}.
$$

The last identity uses the fixed-volume area formula in the preceding section. It holds to first order for smooth scalar profiles in this comparison, without expanding in $kr$. Denote the integrated massive-shell term from the preceding section by $\delta S_b$. The modeled total entropy variation is

$$
\delta S_{\rm gen}|_V
=\left(\eta_0-\frac{1}{4G_0}\right)\delta A|_V+\delta S_b.
$$

At $4\eta_0G_0=1$, the entire area contribution cancels at linear order and the residual for the cosine mode is

$$
\delta S_{\rm gen}|_V
=\frac{32\pi^2\beta g G_0}{45(M^2+v^2k^2)}\,k^2\rho_k r^4+O(r^6).
$$

It is nonzero for generic nonzero $\beta g k^2\rho_k$. In the small-ball coefficient, a constant change of $\eta_0$ can compensate it at one chosen wave number, but cannot compensate the different $k$ dependence across the source family. The result is for the assumed entropy functional $\eta_0 A+S_b+S_{\rm matter}$. It does not determine additional geometry-dependent vacuum or regulator terms of a microscopic model. The numerical check independently integrates the modular weight and the shell angular profile, and tests both matched and mismatched area coefficients.

### Curvature compensation across static wavelengths

🟢 [Done] Derived the curvature term that cancels the leading long-wavelength residual, and determined the obstruction to exact matching with a finite local curvature expansion. Reproduce the coefficient checks with [curvature_compensation.py](experiments/curvature_compensation.py).

Keep the matched normalization $4\eta_0G_0=1$. On the specified static slice let $\mathcal R_{ij}$ be the trace-free linearized spatial Ricci tensor. A boundary term proportional to $n^i n^j\mathcal R_{ij}$ is well defined at first order on the tracked sphere. The background curvature is zero, so the first-order integrand may be evaluated on the reference sphere. The massive-shell equation is $(M^2-v^2\nabla^2)b_{ij}=-g\mathcal R_{ij}$. Hence for a single source wave number the remaining entropy, after the matter-area cancellation, is

$$
\delta S_b=-\frac{\beta g}{M^2+v^2 k^2}\, I_{\mathcal R},
\qquad
I_{\mathcal R}=\int_{\partial B_r}n^i n^j\mathcal R_{ij}\,dA_0.
$$

For the cosine density mode, $I_{\mathcal R}$ is of order $k^2\rho_k r^4$ at fixed $k$ and small $kr$. Add a candidate geometric entropy term $\alpha I_{\mathcal R}$. A unique constant $\alpha=\beta g/M^2$ cancels the leading long-wavelength coefficient when $\beta g\ne0$. The remaining response is

$$
\delta S_{\rm gen}|_V
=\frac{\beta g\,v^2 k^2}{M^2(M^2+v^2 k^2)}\,I_{\mathcal R}.
$$

It is of order $k^4\rho_k r^4$ at long wavelength. It remains at order $r^4$ if the small-ball limit is taken at fixed nonzero $k$. A second geometric term proportional to the spatial Laplacian of $\mathcal R_{ij}$ can remove the next power of $k^2$. These are distinct derivative and small-ball expansions.

Within the static metric-only class of boundary terms obtained by applying a finite polynomial $P(-\nabla^2)$ to this trace-free Ricci tensor before contraction with the normal, exact matching on a continuum of wave numbers requires $(M^2+v^2 k^2)P(k^2)=\beta g$. For $v\ne0$ and $\beta g\ne0$ no finite polynomial satisfies this identity. Exact cancellation in this channel instead has kernel $\beta g(M^2-v^2\nabla^2)^{-1}$, with the same spatial boundary conditions as the massive field. This static metric response can be represented using a local expression while retaining the massive field explicitly. It corresponds on shell to a contribution $-\beta\int n^i n^j b_{ij}\,dA_0$. The calculation specifies the required contribution but gives no microscopic reason for its coefficient. It does not classify all independent boundary invariants or all possible microscopic entropy functionals.

### Wald curvature test for two action completions

🟢 [Done] Computed the binormal curvature response of two covariant interactions. The one that preserves the previous static response gives zero explicit Wald correction. The one with a nonzero correction changes the static equations. Reproduce the contractions with [wald_shell_response.py](experiments/wald_shell_response.py).

Introduce a scalar clock with timelike gradient and unit slice normal $u$. Take $b^{\mu\nu}$ to be spatial and trace free. The intrinsic interaction is $-g b^{ij} R^{(3)}_{ij}$ in the action, with the intrinsic Ricci tensor of the clock slice. It reproduces the static energy mixing $+g b^{ij}R^{(1)}_{ij}[h]$ of the comparison model.

In an orthonormal frame with $u=e_0$ and outward normal $n=e_1$, vary $t=R_{0101}$ and its symmetry-related components while keeping the other independent components and fields fixed. The explicit Wald density of a curvature-dependent Lagrangian scalar is $-2\pi\,\partial\mathcal L/\partial t$ in these conventions. The Einstein term gives $4\pi A_E=1/(4G_0)$ because $\partial R/\partial t=-2$. The intrinsic Ricci interaction gives zero: its Gauss expression projects the Riemann tensor entirely into the slice, and its extrinsic-curvature terms contribute nothing to this explicit curvature derivative. This interaction therefore supplies no term $-\beta b_{nn}$ through the tested curvature derivative. [Wald, Noether-charge entropy](https://arxiv.org/abs/gr-qc/9307038)

Replacing the interaction by $-g b^{\mu\nu}R_{\mu\nu}$ with the spacetime Ricci tensor produces a nonzero result. The curvature variation gives $\partial R_{00}/\partial t=1$ and $\partial R_{11}/\partial t=-1$. Since $b$ is spatial, the Wald density becomes $-2\pi g b_{nn}$. Its coefficient equals the previously required $-\beta$ precisely if $\beta=2\pi g$. Neither covariance nor the area matching fixes this equality.

The replacement also changes the static shell source because $R^{(1)}_{ij}=R^{(3,1)}_{ij}-\partial_i\partial_j\Phi$. The shell now responds to the trace-free Hessian of $\Psi-\Phi$ instead of that of $\Psi$. The lapse dependence adds a term proportional to $\partial_i\partial_j b^{ij}$ to the Hamiltonian constraint. The previous CFT matter-area cancellation used the original constraint and cannot be carried over. In the two-operator interpolation between intrinsic and spacetime Ricci, retaining the original off-shell static interaction for arbitrary $\Phi,\Psi,b$ requires the coefficient of the spacetime term to vanish. Its explicit Wald correction then vanishes as well.

This calculation isolates the explicit curvature derivative. A preferred clock need not be regular and invariant at a bifurcation surface, and a fixed-volume ball is not such a horizon. Clock, boundary, replica, and generalized-volume contributions are outside this test. [Bueno et al., generalized volume in causal-diamond equilibrium](https://arxiv.org/abs/1612.04374)

### Static equilibrium with spacetime Ricci mixing

🟢 [Done] Recomputed the static equations and the fixed-volume CFT entropy balance with the same spacetime-Ricci interaction. The explicit Wald contribution cancels the change in the matter-area balance produced by that interaction. An independent shell entropy remains. Run [spacetime_ricci_balance.py](experiments/spacetime_ricci_balance.py) to check the field equations and the sphere integrals.

Use the static scalar sector on the clock slice with $g_{00}=-1-2\Phi$, $h_{ij}=-2\Psi\delta_{ij}$, and the action interaction $-g b^{ij}R_{ij}^{(1)}$. The shell is spatial and traceless, has static stiffness $M^2-v^2\nabla^2$, and vanishes on the reference background. Let $A_E=1/(16\pi G_0)$ and denote the spatial stress trace by $P=\delta\langle T^i{}_i\rangle$. Varying lapse and spatial trace, respectively, gives

$$
4A_E\nabla^2\Psi+g\,\partial_i\partial_j b^{ij}=\rho,\qquad
4A_E\nabla^2(\Phi-\Psi)-g\,\partial_i\partial_j b^{ij}=P.
$$

The first equation contains the lapse term missing from the intrinsic-Ricci comparison. Their sum gives $4A_E\nabla^2\Phi=\rho+P$. For the static Weyl state in the previous test, the stress tensor is traceless at this order, so $P_k=\rho_k$. The coefficient of $\rho+P$ is the usual Einstein coefficient. Inferring a force coupling from $\rho$ alone for this relativistic source would introduce a factor of two from its pressure. A pressureless external perturbation has $P=0$, $\Phi=\Psi$, and no induced shell in this sector.

For the cosine scalar mode, write $b_{ij}=b_k(\hat z_i\hat z_j-\delta_{ij}/3)\cos(kz)$, $D=M^2+v^2k^2$, and $\sigma_k=\Phi_k-\Psi_k$. The static shell equation and the trace equation give

$$
b_k=-\frac{g k^2\sigma_k}{D},\qquad
\sigma_k=-\frac{P_k}{4A_E k^2+2g^2 k^4/(3D)}.
$$

Fix the physical volume of the ball in the matter metric $g_{\mu\nu}$. Use the same vacuum-subtracted CFT state contribution and the same boundary tracking as before. With $w=(r^2-|x|^2)/(2r)$ and $I_b=\int_{\partial B_r} n_i n_j b^{ij}dA_0$, integration by parts gives

$$
\int_{B_r} w\,\partial_i\partial_j b^{ij}dV_0=I_b.
$$

Here $w=0$ and $\partial_n w=-1$ on the sphere, and the bulk Hessian of $w$ is pure trace, so its contraction with $b$ vanishes. Applying the modified lapse constraint to the modular response yields the exact first-order identity

$$
\delta S_{\rm matter}=-4\pi A_E\,\delta A|_V+2\pi g I_b.
$$

The explicit Wald entropy from this same action is $-2\pi g I_b$. In the comparison functional with area coefficient $\eta_0$, matter entropy, explicit Wald entropy, and independent shell contribution $\beta I_b$, the balance is therefore

$$
\delta S_{\rm gen}|_V=(\eta_0-4\pi A_E)\,\delta A|_V+\beta I_b.
$$

The cancellation holds before the small-ball expansion and for any smooth $b$ in this static scalar calculation. Choosing $\beta=2\pi g$ does not remove the full residual when the equations of motion and Wald entropy are changed together. At $\eta_0=4\pi A_E$, nonzero $\beta g P_k k^2$ gives a remaining small-ball term $-(8\pi/45)\beta b_k k^2r^4+O(r^6)$. The numerical experiment checks the scalar equations exactly and integrates the entropy terms at three wave numbers.

A separate check follows from the linear metric shift $h^{E}_{ij}=h_{ij}+(g/A_E)b_{ij}$. The first variation of the Einstein action generates $-g b^{ij}R_{ij}^{(1)}$ with this shift, up to boundary terms and terms quadratic in $b$ needed in the transformed shell action. The volume shift vanishes at first order by tracelessness. The area shift is $-(g/2A_E)I_b$, so the Einstein area density evaluated on the shifted metric gives precisely the explicit Wald correction. This check does not change the metric to which the matter CFT is coupled.

The result applies to the stipulated linear static sector and entropy functional. It does not calculate possible additional clock, boundary, or regulator contributions on the sphere, and $\beta$ is still independent of the action coefficients.

### Microscopic entropy of a linearly driven Gaussian shell

🟢 [Done] Quantized the massive sector with a spatial oscillator regulator and evaluated its independent state entropy. For a positive quadratic Hamiltonian with a linear static drive, its boundary entropy has no source-dependent contribution. Separately checked that the classical curvature term survives shell elimination once. Run [gaussian_shell_entropy.py](experiments/gaussian_shell_entropy.py).

Use independent spatially local canonical variables for the massive shell on a fixed clock slice. At fixed background metric and cut, regulate the theory as a tensor product of oscillator Hilbert spaces. On this regulated space the stable Hamiltonian is

$$
H[J]=\tfrac12 p^{\mathsf T}p+\tfrac12 b^{\mathsf T}K b+J^{\mathsf T}b,
\qquad K>0.
$$

The static force represents the curvature source, and the mean is $\bar b=-K^{-1}J$. Completing the square, the ground state is $|\Omega_J\rangle=D(\bar b)|\Omega_0\rangle$, with $D(\bar b)=\exp(-i\bar b^{\mathsf T}p)$. Since the generator is a sum of local momenta on disjoint oscillator sites, $D=D_B\otimes D_{\bar B}$ for every regulated region $B$. This factorization holds even when the stiffness couples across the cut and $K^{-1}J$ has support on both sides. Partial trace then gives

$$
\rho_B(J)=D_B\rho_B(0)D_B^\dagger,\qquad S_B(J)=S_B(0).
$$

The equality holds at finite regulator and to all orders in the linear force for a fixed stiffness and cut. Consequently the coefficient of an independent state-entropy term $\beta\int_{\partial B}n_i n_j\bar b^{ij}dA$ is zero in this microscopic realization of the shell sector. The same source-only result holds if the background or cut is varied in both the forced and unforced comparisons using the same geometry and stiffness at each step. It leaves the vacuum entropy variation due to changing the geometry, stiffness, or cut undetermined. [Katsinis et al., entanglement in harmonic coherent states](https://arxiv.org/abs/2206.05781)

The two-site verification has nonzero vacuum entanglement because the symmetric and antisymmetric normal modes have different stiffnesses. It checks that the entropy is constant for three different means. Varying a stiffness at zero mean gives a nonzero entropy derivative in the same regulator. Thus a covariance-changing response can carry independent entropy that cannot be inferred from the mean alone. The earlier bond-qubit perturbation changes Schmidt coefficients and is outside the displacement calculation. Imposing a gravitational constraint that changes the regional algebra is also outside this proof.

For the action comparison, eliminate the shell at its classical stationary point, keeping the metric and any prescribed linear source as independent variables before variation. In a presentation where the shell operator is $K$ and its linear source is $J$, the saddle action contains the quadratic response in $J$ obtained by completing the square. The chain rule at the saddle gives $\partial_t S_{\rm eff}=(\partial_t S)|_{\bar b}$ for an independent variation of the normal-plane curvature $t$, since the shell equation removes the term proportional to $\partial_t\bar b$. Applied to the explicit spacetime-Ricci vertex of the preceding section, this reproduces the same $-2\pi g\bar b_{nn}$ curvature contribution, with $\bar b$ now expressed using its Green function. This is a check on that vertex, not a local Wald formula for a nonlocal action. It also follows from the preceding linear metric shift. Adding both versions of the vertex contribution would count it twice. The Gaussian fluctuation determinant and changes in the vacuum entropy with geometry require their own calculation.

With $\beta=0$ for the source-dependent shell entropy in this regulator and $\eta_0=4\pi A_E$, the previously calculated matter, area, and explicit curvature terms cancel at first order in the static comparison. This does not derive $\eta_0=4\pi A_E$ from the same microscopic vacuum. Nor does it settle the geometry-dependent contribution or the definition of regions in the coupled constrained system.

### One-loop vacuum entropy and Newton coupling in the same regulator

🟢 [Done] Matched the leading vacuum area term and the Einstein-action renormalization for a massive Gaussian scalar in four dimensions. This is a regulator benchmark for the shell calculation. Reproduce the coefficient and quadrature checks with [heat_kernel_matching.py](experiments/heat_kernel_matching.py).

Use a real scalar with Euclidean operator $\mathcal D=-\nabla^2+M^2+\xi R$ and the same proper-time lower bound $\epsilon^2$ in the smooth determinant and replica calculations. Define

$$
I(M,\epsilon)=\int_{\epsilon^2}^{\infty}\frac{ds}{s^2}e^{-M^2s}.
$$

On a smooth background the heat trace has the linear curvature coefficient $(1/6-\xi)sR$ multiplying $(4\pi s)^{-2}$ and the mass factor. In the one-loop effective action $W=-\frac12\int ds\,\operatorname{Tr}(e^{-s\mathcal D})/s$, this gives
$-\frac{1/6-\xi}{32\pi^2}I\int\sqrt g\,R$. The Einstein action in Euclidean signature is $-(16\pi G)^{-1}\int\sqrt g\,R$ in these conventions. Therefore,

$$
\Delta(1/G)=\frac{1-6\xi}{12\pi}I(M,\epsilon).
$$

For minimal coupling, use the planar replica cone of opening angle $2\pi n$ times the flat surface. The portion of the heat trace beyond $n$ copies of the smooth trace is $(n^{-1}-n)A e^{-M^2s}/(48\pi s)$. Applying $(n\partial_n-1)W_n$ at $n=1$ gives

$$
S_{\rm plane}=\frac{A}{48\pi}I(M,\epsilon)
=\frac{A}{4}\Delta(1/G)\quad(\xi=0).
$$

The area term is local, so its variation for a tracked smooth surface at fixed proper cutoff and mass is $I\,\delta A/(48\pi)$. A locally planar short-distance expansion suffices for this term. Curvature-dependent logarithms and finite entropy terms on a ball are separate. In the generalized entropy one may use the bare Einstein area coefficient and include the scalar contribution explicitly, or absorb this same area term into the renormalized coefficient. The equality also holds for any common finite proper-time band, by linearity in $I$. [Solodukhin, conical heat kernel and entropy renormalization](https://arxiv.org/abs/1104.3712)

Nonminimal coupling is a diagnostic for the regional prescription. The flat-space canonical plane entropy is unchanged because $R=0$ in the unreplicated Hamiltonian. A regulated geometric cone that includes the curvature at its tip instead adds
$S_{\rm contact}=-2\pi\xi A\langle\phi^2\rangle_\epsilon$, where the flat coincident function is $\langle\phi^2\rangle_\epsilon=I/(16\pi^2)$. With that addition, $S_{\rm plane}+S_{\rm contact}=A\Delta(1/G)/4$ also for $\xi\ne0$. For example, at $\xi=1/6$ the smooth Einstein coefficient has zero shift in this regulator even though the canonical plane entropy is positive. The contact term is part of the gravitational replica response; it is not a change of the flat reduced density matrix. [Solodukhin, nonminimal one-loop renormalization](https://arxiv.org/abs/hep-th/9504022)

The shell in the earlier model is a spatial traceless tensor with a preferred clock, not a minimally coupled covariant scalar. This benchmark does not justify multiplying the scalar result by five. It also does not fix the finite Einstein coefficient or predict $G_0$. Its operational consequence is that the shell comparison must use the same quadratic operator and regularization on smooth and replicated geometries, with any contact terms included once.

### Clock regularity and the planar tensor replica

🟢 [Done] Identified an obstruction to smoothing the replicated clock in the normal plane. Computed the flat canonical Rényi trace and the smooth ultrastatic curvature coefficient for a specified spatial tensor operator. Run [clock_replica.py](experiments/clock_replica.py) for the winding and normalization checks.

On the flat slice take a real unconstrained spatial symmetric traceless tensor with five components. For an ultrastatic Euclidean metric $d\tau^2+h_{ij}dx^idx^j$ and clock $T=\tau$, use the positive quadratic operator
$\mathcal D_b=-\partial_\tau^2+v^2\nabla_h^*\nabla_h+M^2$ on the spatial symmetric traceless bundle. Here $\nabla_h^*\nabla_h$ is the nonnegative Bochner Laplacian and $v>0$. There is no curvature endomorphism in this comparison. The regional algebra on the flat slice is the tensor product of the five oscillator components at each regulated site. This specifies the massive shell sector, with no gravitational constraint or fluctuating clock included in its regional algebra.

For the canonical replica trace, cyclically glue the flat components across the cut in their original Cartesian frame. With $x'=x/v$ this is five scalar Gaussian planar replicas. The physical surface has area $A$ and the rescaled surface area is $A/v^2$. Using the same operator proper-time bound $\epsilon^2$ as in the smooth determinant, the area coefficient is

$$
\frac{S_{\rm can}}{A}=\frac{5}{48\pi v^2}\,I(M,\epsilon).
$$

This canonical gluing computes the specified regional trace without constructing a smooth geometric replica of the clock. The smooth ultrastatic heat trace has volume prefactor $v^{-3}(4\pi s)^{-2}$ and curvature term $5s v^2R[h]/6$ inside that prefactor. The one-loop curvature term in the Euclidean action is

$$
W_R=-\frac{5I(M,\epsilon)}{192\pi^2 v}\int d\tau\,d^3x\,\sqrt h\,R[h].
$$

An ultrastatic calculation only fixes the displayed combination: the spacetime and spatial Ricci scalars agree there. Treating this coefficient as an Einstein coefficient of the original metric would yield an area density $5I/(48\pi v)$, which differs from the canonical density when $v\ne1$. This comparison does not identify a Newton coupling. Both factors are consistent with the effective metric $d\tau^2+v^{-2}h_{ij}dx^idx^j$ on this background: its integrated curvature is $v^{-1}$ times the displayed integral and its area is $A/v^2$. The comparison at $v=1$ alone cannot distinguish geometric completions.

To test the missing geometric replica, use a transverse cap disk with smooth polar angle $\theta$ of period $2\pi$. On its outer circle the angular coordinate of the copied plane is $n\theta$ for integer replica index $n$. Take the pullback of the same flat Euclidean Cartesian clock direction on every sheet, and require the clock to stay in the normal two-plane. Relative to a Cartesian frame on the cap, the polar basis rotates by $\theta$ while the copied clock components in that basis have angle $\pi/2-n\theta$. The clock winding is $1-n$. A continuous nowhere-zero planar vector on a disk restricts to a degree-zero boundary map into the circle. Hence this clock cannot extend smoothly with nonzero norm for $n>1$ under the stated boundary condition.

A second proof for an invariant clock scalar is local. At the fixed surface, the replica group rotates the normal plane by $2\pi/n$. Invariance forces the normal components of $dT$ to vanish there. If the clock also preserves translations along the planar surface, its tangential derivatives vanish too. The projector built from $u=dT/|dT|$ is then undefined at the tip. This proof assumes a real Euclidean clock and the stated replica and tangential symmetries. A clock that tilts along the surface and breaks that symmetry, or an extension whose norm may vanish, is outside the obstruction and needs its own operator and measure. [Lewkowycz and Maldacena, smooth replica covers](https://arxiv.org/abs/1304.4926)

### Tensor vacuum determinant on non-ultrastatic backgrounds

🟢 [Done] Specified a minimal smooth completion of the Gaussian tensor operator and extracted independent spatial-curvature and kinetic coefficients. Compared them with the canonical planar entropy from the same proper-time band and the same physical metric. Run [tensor_gravity_matching.py](experiments/tensor_gravity_matching.py).

Fix a smooth reference foliation and use a positive constant shell speed $v$ in units where the matter limiting speed is one. The physical Lorentzian metric has lapse $N$, shift $N^i$, and spatial metric $h_{ij}$. Choose the shell effective metric $\widetilde g$ with the same lapse and shift and spatial metric $\widetilde h_{ij}=v^{-2}h_{ij}$. On the Euclidean continuation use a metric-compatible connection on the rank-five spatial traceless tensor bundle and a pure Bochner Laplacian of $\widetilde g$, with mass $M$ and no curvature endomorphism. This is an explicit extension of the ultrastatic operator. The foliation is a prescribed background in this calculation, and other choices of endomorphism or clock couplings can change the result.

The smooth heat trace at linear curvature contains $5\widetilde R/6$. The connection curvature first affects higher heat coefficients in this minimal operator. The positive coefficient multiplying the induced Lorentzian Einstein term of $\widetilde g$ is therefore

$$
C=\frac{5}{192\pi^2}\int_{\epsilon^2}^{\infty}\frac{ds}{s^2}e^{-M^2s}.
$$

The same comparison can be made on a finite proper-time band. The zeroth-derivative term is assumed subtracted by matching the flat background. [Vassilevich, smooth Laplace-type heat coefficients](https://arxiv.org/abs/hep-th/0306138)

The spatial scalar curvature rescales as $\widetilde R^{(3)}=v^2R^{(3)}$, and $\sqrt{\widetilde h}=v^{-3}\sqrt h$. With $v$ constant, the mixed extrinsic curvature $\widetilde K^i{}_j$ equals $K^i{}_j$ because the lapse and shift are unchanged. Dropping the usual bulk total divergence in the ADM decomposition yields

$$
\Gamma_{\rm ind}^{(2)}
=C\int dt\,d^3x\,N\sqrt h\left[
v^{-1}R^{(3)}+v^{-3}(K_{ij}K^{ij}-K^2)\right].
$$

A curved ultrastatic background isolates the first coefficient. A spatially flat time-dependent background can isolate the second. This resolves the ambiguity in the earlier ultrastatic comparison for this chosen completion. [Arnowitt, Deser, and Misner, canonical Einstein action](https://arxiv.org/abs/gr-qc/0405109)

Add a bare two-derivative Einstein term for the matter metric with positive coefficient $A_0$. In the sector with a flat reference, no additional clock terms, and minimal matter coupling to that metric, define

$$
A_R=A_0+C/v,\qquad A_K=A_0+C/v^3,\qquad
\frac{\eta_{\rm can}}{4\pi}=A_0+C/v^2.
$$

The third expression combines the bare Einstein entropy with the canonical planar shell entropy evaluated using the physical area. In the static lapse equation, $K_{ij}=0$, so the linear spatial curvature response to a prescribed nonrelativistic source defines $G_{\rm static}=1/(16\pi A_R)$. The TT kinetic and gradient terms give $c_T^2=A_R/A_K$ relative to matter, and the entropy normalization predicts $4\eta_{\rm can}G_{\rm static}=(A_0+C/v^2)/(A_0+C/v)$. For $C>0$, both quantities equal one only at $v=1$ in this minimal completion. The pure induced limit gives $c_T=v$, as expected from the effective metric. The canonical area discrepancy is fixed in sign by $C(v^{-2}-v^{-1})$. If the only geometric entropy term kept is the area term, an additional area density $4\pi C(v^{-1}-v^{-2})$ would be required to match the static coefficient. The calculation does not derive such a term.

This is a smooth determinant and canonical planar comparison, with the same shell operator on the flat slice. It does not use a smooth clock replica at the cone tip or calculate all curvature-dependent entropy terms on a ball. No finite Einstein coefficient is predicted, and no counterterm is set by the static response. For $v\ne1$ it identifies two necessary mismatches in the specified minimal completion, before a full entropy-response gate is attempted. At $v=1$ the leading coefficients agree in this calculation, while the nonuniform ball, replica prescription in curved geometry, and constraint closure of a dynamical clock remain open.

### Curvature-squared benchmark for the luminal tensor completion

🟢 [Done] Isolated the curvature-squared response fixed by the rank part of the smooth tensor heat coefficient. Evaluated its spherical entropy at fixed physical volume and tested the generalized-volume cancellation in the corresponding local $f(R)$ theory. Run [curvature_squared_ball.py](experiments/curvature_squared_ball.py).

Set $v=1$ in the smooth minimal Bochner completion. In four dimensions the connection-independent part of the next heat coefficient, per component and up to a total derivative, is

$$
\frac{1}{180}(R_{\mu\nu\rho\sigma}^2-R_{\mu\nu}^2)+\frac{1}{72}R^2
=\frac{1}{120}C_{\mu\nu\rho\sigma}^2-\frac{1}{360}E_4+\frac{1}{72}R^2 ,
$$

where $C_{\mu\nu\rho\sigma}$ is the Weyl tensor and $E_4$ is the Euler density. The full bundle coefficient also includes $\operatorname{tr}(\Omega_{\mu\nu}\Omega^{\mu\nu})/12$ for the projected connection curvature $\Omega_{\mu\nu}$. Isolate the $R^2$ term of the rank contribution. For a shared proper-time band $s\in[s_1,s_2]$ its Lorentzian coefficient is

$$
B_R=\frac{5}{2304\pi^2}\int_{s_1}^{s_2}\frac{ds}{s}\,e^{-M^2s}.
$$

This is an induced local coefficient in the band. It is not the finite renormalized $R^2$ coupling of an unspecified microscopic theory. For a local short-distance entropy comparison the band satisfies $\sqrt{s_2}\ll r$ and the curvature varies slowly on this scale. A small-ball extrapolation at fixed band cannot extend through $r\sim\sqrt{s_2}$. [Vassilevich, smooth heat-kernel coefficients](https://arxiv.org/abs/hep-th/0306138)

Use first an ultrastatic reference perturbed by constant spatial sectional curvature $\mathcal K$. The full scalar curvature is $6\mathcal K$, the spacetime Weyl tensor vanishes, and the geodesic sphere in its spatial slice is umbilic. For the metric-curvature part of the usual squashed-cone geometric entropy, the Weyl surface term therefore vanishes and the Euler term has zero first change at fixed sphere topology. The $R^2$ interaction gives $8\pi B_R\int_{\partial B_r}R\,dA$. At fixed physical volume its first change is $8\pi B_RA_0\,\delta R$, where $A_0=4\pi r^2$, so it is proportional to $r^2\delta R$. The area shift is $\delta A|_V=-4\pi r^4\delta\mathcal K/5$. Hence the metric $R^2$ contribution by itself is of lower order in ball radius than the Einstein area response. This statement concerns the indicated geometric entropy term and does not identify the full canonical entropy of the clock-tensor replica. [Fursaev, Patrushev, and Solodukhin, quadratic invariants on squashed cones](https://arxiv.org/abs/1306.4000)

For a controlled comparison take the local action $A_E R+B_R R^2$ and a flat reference, with $A_E$ the matched Einstein coefficient. Its independently defined $f(R)$ generalized volume is $W=V+(3B_R/A_E)\int_B R\,dV$ to first order. At fixed $W$, the volume displacement changes the Einstein area entropy by $-(24\pi B_R/r)\int_B\delta R\,dV_0$. This removes the constant-curvature entropy term exactly and leaves

$$
8\pi B_R\left(\int_{\partial B_r}\delta R\,dA_0
-\frac3r\int_{B_r}\delta R\,dV_0\right)
=\frac{32\pi^2B_R}{15}r^4\Delta\delta R(0)+O(r^6)
$$

for a smooth profile. This is a change of the fixed geometric quantity in a specified higher-derivative model, not a correction obtained by fitting the original area test. [Bueno et al., generalized volume for $f(R)$, Appendix B](https://arxiv.org/abs/1612.04374)

For the isolated static scalar sector of this $f(R)$ comparison, the linear lapse equation is $2A_E\delta G_{00}-4B_R\Delta\delta R=\delta\langle T_{00}\rangle$. The same CFT modular weight $w=(r^2-|x|^2)/(2r)$ takes the $B_R$ part of the source to minus the displayed surface-minus-volume term, by integration by parts. Thus the curvature correction and its matter modular response cancel at fixed $W$ in this static comparison, including nonconstant $\delta R$. The numerical check uses a cosine curvature profile, tests the constant part separately, and reproduces the $r^4$ term at four radii.

The projected-connection test below supplies a canonical comparison on the same regulated cut. Testing the complete tensor determinant still requires the remaining base-metric response and a regional prescription for a dynamical clock.

### Projected connection entropy on the two ball prescriptions

🟢 [Done] Computed the smooth projected-connection coefficient and the first variation of its canonical replica contribution with the same proper-time band. Checked both fixed physical volume and the previously specified $f(R)$ generalized volume. Run [projected_connection_entropy.py](experiments/projected_connection_entropy.py) and [curvature_squared_ball.py](experiments/curvature_squared_ball.py).

Use the luminal minimal Bochner operator and compare it with the same base metric, cut, and regulator but a trivial connection on five internal components. The reference is a flat slice with a constant clock, trivial internal frame, and cyclic gluing by the identity on the fiber. The connection on an ultrastatic curved background is the spatial Levi-Civita connection acting on symmetric traceless tensors. For an orthonormal spatial rotation generator $J$ of unit angle, the generator $J_{(2)}$ on the five tensor components has weights $-2,-1,0,1,2$, and $\operatorname{tr}J_{(2)}^2=-10=5\operatorname{tr}J^2$. Rotational invariance fixes the trace of the product for arbitrary spatial generators. In particular, on an ultrastatic slice,

$$
\operatorname{tr}(\Omega_{\mu\nu}\Omega^{\mu\nu})
=-5\,R^{(3)}_{ijkl}R^{(3)ijkl}.
$$

The smooth one-loop coefficient of this spatial Riemann-square term in the Lorentzian effective action is $-5J/(384\pi^2)$, where $J=\int_{s_1}^{s_2}e^{-M^2s}\,ds/s$. This follows from the bundle heat coefficient $\operatorname{tr}\Omega^2/12$ in the same band as the preceding rank calculation. The term can affect the spatial field equations even though its contribution to the static linear lapse equation about flat space vanishes. On static slices with zero shift the spatial connection curvature is independent of the lapse, and the lapse multiplies an expression already quadratic in the perturbation. [Vassilevich, Laplace-type heat coefficients](https://arxiv.org/abs/hep-th/0306138)

For the canonical replica use the pulled-back spatial connection on every sheet and no separate rotation at the seam. At the flat reference the replicated operator is $D_{n,0}=D^{\rm scalar}_{n,0}\otimes I_5$. The variation due only to the connection is a sum of scalar differential operators times traceless internal generators. The fiber trace of each such term vanishes, so the first variation of the heat trace at each proper time is

$$
\delta_\Omega\operatorname{Tr}e^{-sD_n}
=-s\,\operatorname{Tr}\!\left(e^{-sD_{n,0}}\delta_\Omega D_n\right)=0.
$$

This holds before the proper-time integral, on each regulated replica, for an arbitrary cut and a smooth metric perturbation about the flat trivial connection. It can also be obtained directly for the von Neumann entropy: the reference state and the component-blind regional algebra are invariant under simultaneous constant internal rotations. The only first-order entropy functional of the connection perturbation is its group average, and the average of each rotation generator is zero. This check does not require analytic continuation of the integer identities alone. Variations of the base metric and displacement of the cut enter both comparison operators equally at first order; the response isolated here is their difference. A finite Gaussian replica graph verifies the linear cancellation for one through four sheets and exhibits a nonzero change at quadratic order.

For the same static sector the explicit geometric Wald test also gives zero for the projected-connection term. Its curvature derivative is fully spatial when the clock and its projections are held fixed, so contraction with the normal-plane binormal vanishes. Likewise its explicit contraction with $u_a u_d h_{bc}$ in the metric curvature generalized-volume formula vanishes. These are checks of the spatial operator, not a derivation of a full generalized volume for a dynamical clock. A geometric cap that rotates the fiber already on the flat replicas, or that changes the regional algebra, is a different prescription and is not covered by the canonical trace argument. [Wald, curvature entropy](https://arxiv.org/abs/gr-qc/9307038) · [Bueno et al., generalized volume](https://arxiv.org/abs/1612.04374)

The first-order difference due to the connection is consequently zero through $r^4$ at both fixed $V$ and the independently specified $f(R)$ fixed $W$ of the previous benchmark, because the identity holds cut by cut. For the sum of the isolated $R^2$ term and the projected-connection response, the fixed-volume entropy still has the $8\pi B_R A_0\delta R(0)$ term at $r^2$. With $W$ held fixed it loses that leading term and retains the $r^4\Delta\delta R$ term for a nonuniform profile. The latter cancels the matter modular contribution in the tested static $f(R)$ comparison; the projected connection adds no new term or linear lapse source to that check. Constant curvature gives no such term at fixed $W$. This comparison keeps a finite proper-time band within its local curvature regime.

🟠 [Next] Match any tip prescription beyond identity gluing on nonuniform curved backgrounds. The following section tests the Weyl term in the static metric-sector comparison. A covariant generalized volume for the complete clock theory and the full tensor entropy filter remain open.

### Weyl entropy and the nonuniform static ball balance

🟢 [Done] Computed the Weyl-squared entropy from the same finite proper-time band as the scalar curvature term. Tested the geometric and CFT modular terms against the lapse constraint on nonuniform balls. Run [weyl_ball_balance.py](experiments/weyl_ball_balance.py).

Keep the luminal minimal Bochner operator. For the rank part of the smooth heat coefficient, the $C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}$ term in the Lorentzian action has coefficient

$$
B_C=\frac{5}{3840\pi^2}\int_{s_1}^{s_2}\frac{ds}{s}\,e^{-M^2s}.
$$

The same band and scale separation $\sqrt{s_2}\ll r$ apply on the ball. Use the local comparison action $A_E R+B_R R^2+B_C C^2$ and keep the Euler term as a separate topological entropy constant for spheres, with its topological completion. The generalized volume below is the one for the displayed dynamical action. The previous identity-glued connection test gives no additional linear entropy term. This calculation isolates the metric-curvature sector and does not define an alternative clock-cap or tip prescription. [Vassilevich, heat coefficients](https://arxiv.org/abs/hep-th/0306138)

Let $E_{ij}=\delta C_{0i0j}$ in the orthonormal rest frame of the reference ball. It is symmetric and traceless. The metric squashed-cone entropy contains an extrinsic term quadratic in the trace-free extrinsic curvatures. Both trace-free parts vanish on a round sphere in the flat reference, so that term has no first variation even when the perturbed sphere is not umbilic. The first-order Weyl contribution is therefore the binormal curvature term

$$
\delta S_C=-16\pi B_C\int_{\partial B_r} n^i n^j E_{ij}\,dA_0.
$$

The normalization uses the Lorentzian binormal with squared norm $-2$. A spatially constant $E_{ij}$ averages to zero; odd angular terms also vanish. For a smooth nonuniform profile,

$$
\delta S_C=-\frac{64\pi^2B_C}{15}r^4\,\partial_i\partial_jE_{ij}(0)+O(r^6).
$$

The geometric sphere displacement gives no additional Weyl term at first order because the reference Weyl tensor is zero. [Fursaev, Patrushev, and Solodukhin, Weyl term on a squashed cone](https://arxiv.org/abs/1306.4000)

For a static scalar perturbation with $g_{00}=-1-2\Phi$ and $h_{ij}=-2\Psi\delta_{ij}$, one finds $E_{ij}=\tfrac12\operatorname{ST}(\partial_i\partial_j(\Phi+\Psi))$ and $\delta R=4\nabla^2\Psi-2\nabla^2\Phi$. Here $\operatorname{ST}$ removes the spatial trace. Take $\Psi=\psi_k\cos(kz)$ and $\Phi=2\Psi$. Then $\delta R=0$ and $E_{ij}$ is nonuniform and nonzero. The static linear stress tensor inferred from the covariant metric action is conserved and traceless in this scalar mode; its transverse pressures add to its density and its modulated longitudinal pressure vanishes. The previously constructed rotationally averaged Weyl-fermion density mode has this stress structure and may be normalized to the source amplitude.

Using the same action, the flat-reference linear lapse equation in this sector is

$$
2A_E\delta G_{00}-4B_R\nabla^2\delta R
  +8B_C\,\partial_i\partial_jE_{ij}
=\delta\langle T_{00}\rangle .
$$

For the CFT vacuum modular weight $w=(r^2-|x|^2)/(2r)$, two integrations by parts give
$\int_{B_r}w\,\partial_i\partial_jE_{ij}\,dV_0
=\int_{\partial B_r}n^i n^jE_{ij}\,dA_0$.
The interior term is zero because the Hessian of $w$ is pure trace. The Weyl part of $\delta S_{\rm matter}=2\pi\int w\,\delta\langle T_{00}\rangle$ cancels $\delta S_C$ exactly at this order, before the small-radius expansion. The Weyl term in the generalized volume vanishes since its curvature derivative is trace free and $h_{bc}=g_{bc}+u_bu_c$. Thus the pure-Weyl example has no residual at either fixed physical volume or fixed generalized volume. [Casini, Huerta, and Myers, ball modular flow](https://arxiv.org/abs/1102.0440) · [Bueno et al., generalized volume and linear constraints](https://arxiv.org/abs/1612.04374)

When the scalar-curvature sector is also varied, the constraint-level comparison gives

$$
\left.\delta S_{\rm gen}\right|_V=\frac{24\pi B_R}{r}\int_{B_r}\delta R\,dV_0,\qquad
\left.\delta S_{\rm gen}\right|_W=0,\quad
W=V+\frac{3B_R}{A_E}\int_B R\,dV .
$$

The formulas use the matched Einstein density $4\pi A_E$, the metric entropy of the displayed action, and the state modular response. At fixed $V$ there is generally an $r^2$ term. Even when $\delta R(0)=0$, a nonzero $\Delta\delta R(0)$ leaves $(16\pi^2 B_R/5)r^4\Delta\delta R(0)$ at fixed $V$. This residual is from $R^2$, while the Weyl contribution has already canceled. Holding $W$ removes the scalar term through the Einstein area change. The mixed numerical profile $\delta R=q(\cos(kz)-1)$ is a test of the lapse and entropy identities, not a claim that this scalar mode solves all field equations with a traceless CFT source. The numerical test integrates the surface terms and modular response separately at four radii.

🟠 [Next] The next section extends the linear constraint identity to time-dependent geometry for an aligned clock. A full regulated variational identity still requires the clock regional algebra and its boundary terms.

### Time-dependent metric response and clock energy on the ball

🟢 [Done] Extended the linear constraint comparison to time-dependent metric perturbations on a clock-aligned slice. Identified the missing modular term for a specified classical clock action and checked that the lapse argument depends on observer alignment. Run [clock_aligned_ball.py](experiments/clock_aligned_ball.py).

Let the clock scalar be $T=t+\chi$ around the flat reference. Take $u_\mu=-\partial_\mu T/\sqrt{-g^{\alpha\beta}\partial_\alpha T\partial_\beta T}$ and let $P$ project onto its spatial subspace. Extend the shell connection as the projected spacetime Levi-Civita connection on the spatial traceless tensor bundle. The curvature of the projected connection on the spatial vector bundle consists of the spacetime curvature projected on its two internal indices, plus a term quadratic in $\nabla P$. Since $R_{\mu\nu\rho\sigma}$ and $\nabla P$ are zero in the reference, the linear curvature is just the representation of $\delta R_{\mu\nu ij}$ with spatial internal indices in the unperturbed clock frame. A perturbation of the clock projector contributes only at higher order. This derivation uses the chosen projected connection and does not require a static metric.

Through quadratic order in the perturbations the connection-induced action is proportional to $\delta R_{\mu\nu ij}\delta R^{\mu\nu ij}$. It includes time derivatives of the spatial metric and shift, but no linearized lapse field $h_{00}$ appears in $\delta R_{\mu\nu ij}$. Consequently this term makes no contribution to the linear lapse constraint in the clock frame, even when the metric evolves. The same first-order component-trace argument as for the static canonical replica gives zero connection entropy for the clock-aligned cut with a trivial reference fiber frame and identity sewing. The numerical check evaluates all projected curvature components of a lapse perturbation and exhibits a nonzero time-dependent curvature component from a spatial metric perturbation.

On the clock-aligned round reference ball the linear Gauss relation is $\delta G_{uu}=\delta R^{(3)}/2$ because the reference extrinsic curvature is zero. In the metric part of the linear lapse equation the $R^2$ derivative term reduces to a spatial Laplacian and the Weyl term to the spatial double divergence of $\delta C_{uiuj}$. Antisymmetry removes temporal derivatives in the contracted Weyl term. Thus the previous integrations by parts apply at each reference time, with the same flat reference ball modular weight. At fixed $W=V+(3B_R/A_E)\int_B R\,dV$, the geometric entropy variation is

$$
\delta S_{\rm geom}|_W
=-2\pi\int_{B_r}w\,\delta\rho_{\rm total}\,dV_0,\qquad
w=\frac{r^2-|x|^2}{2r},
$$

when the aligned linear lapse constraint holds for the displayed effective metric theory. Here $\delta\rho_{\rm total}$ includes any independent clock stress in that constraint. This identity refers to each reference slice and does not assume time independence of the metric profiles. [Arnowitt, Deser, and Misner, constraint decomposition](https://arxiv.org/abs/gr-qc/0405109) · [Bueno et al., ball variational identity](https://arxiv.org/abs/1612.04374)

As an explicit classical clock convention, use an irrotational dust action
$S_T=\tfrac12\int\sqrt{-g}\,\lambda(X-1)$ with $X=-g^{\mu\nu}\partial_\mu T\partial_\nu T$. Its multiplier fixes $X=1$, and its stress tensor on that constraint is $\lambda\,\partial_\mu T\partial_\nu T$. Around $T=t$, $\lambda=0$, the clock energy variation is $\delta\rho_T=\delta\lambda$. The norm constraint gives $\dot\chi=\Phi$ for $h_{00}=-2\Phi$, and the linear clock equation gives $\partial_t\delta\lambda=0$. The clock can therefore carry a spatially varying density in the linear lapse constraint. This is a classical stress and synchronization prescription, not a quantum clock vacuum or regional algebra. [Husain and Pawlowski, dust time and the gravitational Hamiltonian](https://arxiv.org/abs/1108.1145)

If only the CFT modular response is included, the difference at fixed $W$ is

$$
\delta S_{\rm geom}|_W+\delta S_{\rm CFT}
=-2\pi\int_{B_r} w\,\delta\rho_T\,dV_0
=-\frac{8\pi^2}{15}\delta\rho_T(0)r^4+O(r^6).
$$

This is the response missing from a CFT-only entropy accounting, not a derivation of the dust entropy. A smooth static density Fourier component verifies the coefficient by direct quadrature. It may be treated as the modulated part of a nonnegative density profile if that restriction is imposed on the classical dust. Whether quantum clock entropy or a change in the physical regional prescription supplies the required contribution remains undecided.

The alignment restriction is essential to the lapse argument. In an observer frame tilted relative to the clock, a clock-spatial basis vector can have a nonzero observer-time component. A lapse perturbation of the tilted observer can then enter the projected curvature. The script gives an explicit nonzero component for such a boost. Therefore the aligned cancellation does not establish an observer-independent variational identity for this clock theory.

🟠 [Next] The next section tests the proposed clock-energy response in an independent quantum scalar probe. The coupled clock state and the tilted geometric response still require their own calculation before the full tensor gate can be applied.

### Quantum clock stress versus its modular response

🟢 [Done] Computed an exact clock-state modular response in a regulated quantum reference model and compared it with the local energy variation. Identified why it cannot supply a universal clock term in the ball identity. Run [quantum_clock_modular.py](experiments/quantum_clock_modular.py).

The preceding dust action does not select a clock vacuum by itself. Its quadratic clock-sector expansion about $T=t$ and $\lambda=0$ on a prescribed metric is $\int\delta\lambda(\dot\chi-\Phi)\,d^4x$. At fixed flat metric this has symplectic term $\delta\lambda\dot\chi$ and no restoring Hamiltonian. Thus it supplies a conjugate pair and the required stress variation but no distinguished Gaussian clock state or regional modular generator. Coupling it to the metric constraints could change the physical state space; this observation concerns the isolated quadratic clock sector. [Husain and Pawlowski, deparametrization with dust](https://arxiv.org/abs/1108.1145)

To test the proposed modular response independently, use a free minimally coupled real scalar clock $\varphi$ quantized with a spatial oscillator regulator, and remove any homogeneous oscillator zero mode by the infrared prescription. Use a local coherent background with $\partial_t\bar\varphi=q\ne0$ and $\nabla\bar\varphi=0$ on the test slice. Smooth finite-volume or compactly supported initial data can realize that profile on a ball. The scalar is an explicit quantum clock probe, with its normalization set by $q$. Its coherent background carries nonzero stress, so this test holds the geometry fixed and does not identify it with the zero-density flat dust solution. The regional algebra contains the scalar canonical variables on the chosen cut; it does not postselect on scalar field values.

Perturb the initial data by $\delta\langle\varphi\rangle=0$ and $\delta\langle\pi_\varphi\rangle=f(x)$, using a coherent displacement of amplitude $\epsilon$. In the locally homogeneous background the minimally coupled stress responses are $\delta T_{00}=q f$, $\delta T_{ij}=q f\delta_{ij}$, and $\delta T_{0i}=0$ on that slice. They are linear in $\epsilon$, with $\delta$ denoting the coefficient. The displacement is generated by local scalar coordinates and factorizes across the spatial cut. If $\rho_{B,0}$ is the regional coherent reference and $K_{B,0}=-\log\rho_{B,0}$, then

$$
\rho_{B,\epsilon}=D_B(\epsilon f)\rho_{B,0}D_B^\dagger(\epsilon f),
\qquad
S(\rho_{B,\epsilon})=S(\rho_{B,0}),\qquad
\left.\frac{d}{d\epsilon}\langle K_{B,0}\rangle_\epsilon\right|_0=0 .
$$

The reference modular operator is the undisplaced one conjugated by the reference displacement. Its quadratic form uses centered momenta, so its expectation begins at order $\epsilon^2$. In contrast, the physical scalar energy uses uncentered momenta and has a nonzero linear cross term with the clock background. This resolves the difference without invoking entropy from a replica-tip insertion. The exact two-site test uses an entangled Gaussian reference with nonzero regional entropy and checks the distinct orders in $\epsilon$. [Katsinis and Pastras, coherent-state Gaussian modular operators](https://arxiv.org/abs/2206.05781)

In a region with smooth $f$ and $f(0)\ne0$, the energy moment that the aligned ball comparison would require is
$2\pi\int_{B_r}w\,\delta T_{00}\,dV_0=(8\pi^2/15)qf(0)r^4+O(r^6)$.
The independent scalar-state entropy computed here supplies none of it. Substituting the vacuum CFT ball weight for the modular Hamiltonian of this clock reference would give a spurious linear response. This is a counterexample to that substitution, not an application of the flat-dust gravity identity to the stressed scalar background.

For an observer of four-velocity $v^\mu=(\gamma,\gamma\mathbf u)$ the local density variation in the same scalar probe is $\delta T_{\mu\nu}v^\mu v^\nu=(2\gamma^2-1)qf$ at the specified point. A fixed tilted flat slice also admits the free-field displacement test for its own regional canonical algebra. This compares the observer dependence of local stress with the probe's state-entropy variation. It does not compute the gravitational lapse, geometric entropy, or dynamical clock selection of that tilted boundary.

🟠 [Next] The following section tests an aligned physical clock state in a coupled Einstein-scalar background. The higher-derivative and tilted clock tests remain open.

### A coupled quantum clock on an expanding reference slice

🟢 [Done] Solved the linear Einstein and scalar-clock constraints on a backreacting background. Defined a regulated regional algebra of the reduced scalar mode and computed its modular response for a physical momentum perturbation. Run [coupled_clock_ball.py](experiments/coupled_clock_ball.py).

Use the two-derivative action $\int\sqrt{-g}[M_{\rm Pl}^2 R/2-(\partial\varphi)^2/2]$, with $M_{\rm Pl}^2=(8\pi G)^{-1}$ and no extra matter. The spatially flat expanding solution has $3M_{\rm Pl}^2H^2=\dot{\bar\varphi}^{\,2}/2$ and $\varepsilon_H=-\dot H/H^2=3$. The monotone scalar is the clock. The slice is defined by its value, and coordinates are fixed in comoving scalar gauge $\delta\varphi=0$ with the scalar spatial shear in $h_{ij}$ set to zero. Use the Einstein generalized volume, which equals the physical volume $W=V$ in this action. This is the leading two-derivative comparison, so the $R^2$ and Weyl generalized-volume terms of earlier sections are outside this calculation.

Write $h_{ij}=a_{\rm FLRW}^2(1+2\zeta)\delta_{ij}$, $N=1+\alpha$, and $N_i=\partial_i\psi$. The linear momentum and Hamiltonian constraints for nonhomogeneous scalar modes give

$$
\alpha=\frac{\dot\zeta}{H},\qquad
\psi=-\frac{\zeta}{H}+\sigma,\qquad
\Delta\sigma=a_{\rm FLRW}^2\varepsilon_H\dot\zeta .
$$

An infrared boundary convention fixes the homogeneous solutions of the elliptic equation. The reduced scalar quadratic action is
$M_{\rm Pl}^2\int a_{\rm FLRW}^3\varepsilon_H
[\dot\zeta^2-a_{\rm FLRW}^{-2}(\nabla\zeta)^2]\,dt\,d^3x$,
with canonical momentum $\pi_\zeta=2M_{\rm Pl}^2a_{\rm FLRW}^3\varepsilon_H\dot\zeta$. Both coefficients are positive on the specified background. The tensor perturbations are held in their reference state. [Maldacena, comoving-gauge constraints and scalar action](https://arxiv.org/abs/astro-ph/0210603)

Select a reference clock reading and a center on a marked integral curve of the clock normals. The physical region is the geodesic ball of fixed physical volume in its uniform-clock slice at that reading. In the regulated linear comparison, use the local canonical algebra of the reduced $\zeta,\pi_\zeta$ variables in the fixed spatial gauge anchored at the center and at the infrared boundary. Choose the Gaussian state of the instantaneous positive reduced Hamiltonian in a Dirichlet box, which removes the zero oscillator without deleting a local canonical variable. This is an initial-state prescription at the chosen clock reading. It does not assume an invariant vacuum throughout the expansion.

Displace only the reduced momentum, with $\delta\zeta=0$ and smooth $\delta\dot\zeta\ne0$, for instance a nonzero cosine mode in the infinite-volume test. The intrinsic spatial geometry and the ball boundary do not shift at this reading to first order. The displacement operator is the exponential of a sum of local $\zeta$ coordinates. It factorizes between the ball and the complement of the regulated reduced algebra. Hence the clock and scalar-geometry regional state is unitarily equivalent to its reference, with $\delta S_{\rm red}=0$ and $\delta\langle K_{B,0}\rangle=0$ at first order. The script obtains $K_{B,0}$ from the restricted covariance on a finite three-dimensional Dirichlet lattice. For a momentum displacement it finds a nonzero modular expectation at quadratic order and no linear term. The exact first-order statement follows from the factorized displacement, not from a fixed-site approximation to a changing cut. An exact nonlinear relational algebra and gravitational edge data are not fixed by this prescription.

The clock energy still changes. With $K=3H$ on the reference and the convention $K_{ij}=\mathcal L_u h_{ij}/2$, the solved initial data give

$$
\delta\rho_\varphi=-\dot{\bar\varphi}^{\,2}\alpha,\qquad
\delta K=-\varepsilon_H\dot\zeta,\qquad
\delta R^{(3)}=0 .
$$

The linear Hamiltonian constraint on the expanding slice is

$$
\delta R^{(3)}+4H\delta K=\frac{2}{M_{\rm Pl}^2}\,\delta\rho_\varphi.
$$

Thus $\delta\rho_\varphi=2 M_{\rm Pl}^2 H\delta K$ for the specified perturbation. In contrast to the earlier flat spacetime reference, the background extrinsic curvature here is nonzero. The variation seen by the intrinsic area formula is the energy combination $\delta\rho_\varphi-2M_{\rm Pl}^2H\delta K$, not the clock energy density alone. At the chosen reading the area at fixed $W=V$ and the reduced entropy are both unvaried. Applying the flat-background ball formula only to the clock density would have generated a spurious term. In the constraint rewritten in ball form, the two weighted moments

$$
2\pi\int_{B_r}w\,\delta\rho_\varphi\,dV_0,\qquad
-2\pi\int_{B_r}w\,2M_{\rm Pl}^2H\delta K\,dV_0
$$

cancel exactly. Each would separately scale as $r^4$ for a nonzero density at the center. The free clock-mode modular energy does not supply this cancellation. The numerical experiment solves the constraints with rational parameters for a mode and integrates the two moments at four radii.

🟠 [Next] The next section tests a constrained perturbation with nonzero intrinsic curvature and a moving relational cut. Higher-derivative matching follows after the moving-cut vacuum response is controlled. The present result is an aligned momentum test in the coupled Einstein-scalar model, not the full entropy gate for the clock-tensor candidate.

### Intrinsic curvature and a moving clock-defined boundary

🟢 [Done] Solved a second physical perturbation of the coupled Einstein-scalar model, tracked its fixed-volume geodesic ball, and separated the reduced-state modular response from reference entropy due to the moving cut. Run [moving_clock_ball.py](experiments/moving_clock_ball.py).

Keep the expanding scalar-clock reference and the initial-state and regional prescriptions of the preceding section. Normalize $a_{\rm FLRW}=1$ at the selected clock reading. In the reduced physical phase space, displace the configuration with $\delta\zeta=f(\varrho)=\sin(k\varrho)/(k\varrho)-1$ and keep $\delta\dot\zeta=0$ on this slice, where $\varrho$ is the coordinate distance from the marked center. A smooth envelope can be chosen equal to one over the test balls, or the test can be made with the indicated local profile and a distant infrared boundary. The constant term sets the perturbation to zero at the center and can be included in a local test profile with an envelope. It need not be treated as an independent homogeneous oscillator.

The solved nonhomogeneous constraints give $\delta\alpha=0$ and $\delta\psi=-f/H$, with the infrared convention for the homogeneous part. Consequently

$$
\delta\rho_\varphi=0,\qquad
\delta K=\Delta f/H,\qquad
\delta R^{(3)}=-4\Delta f.
$$

In particular $\delta R^{(3)}(0)=4k^2$ while $\delta R^{(3)}+4H\delta K=0$. The two constraints admit these configuration initial data. The reference is still an expanding clock background, so a nonzero intrinsic curvature variation is compatible with zero instantaneous energy-density variation.

The spatial metric on the slice is conformal to the original coordinates. Spherical symmetry makes the physical geodesic ball a coordinate sphere with a varying coordinate radius $R(\epsilon)$. At fixed $W=V$ and reference physical radius $r$, let $A_0=4\pi r^2$ and denote the surface and volume averages on the reference sphere by $f_\Sigma$ and $f_B$. Varying the volume and area gives

$$
\delta R=-r f_B,\qquad
\delta A|_V=2A_0(f_\Sigma-f_B)
=-\frac{8\pi}{15}k^2r^4+O(r^6).
$$

The geometry is also checked by solving the fixed-volume condition for the finite conformal metric $e^{2\epsilon f}\delta_{ij}$ at positive and negative amplitudes and differentiating at zero. At the finest tested radius the area coefficient approaches its $r^4$ limit. The weighted expansion contribution satisfies
$\delta(A/4G)|_V=2\pi\int w\,2M_{\rm Pl}^2H\delta K\,dV_0$ for this profile, using the same weight as before. This sign and normalization follow from the solved constraint with zero clock-density change and are checked by independent radial quadrature.

The configuration displacement is generated by the reduced momentum. On any one fixed coordinate region it factorizes across that region and preserves its reference entanglement spectrum. Thus the first-order modular energy and the state entropy relative to the undisplaced Gaussian on the **same** coordinate region vanish. This statement also applies to comparing the two states on the moved coordinate region at each $\epsilon$. The total first variation of the reduced entropy is a separate shape response:

$$
S_{\rm red}(\rho_\epsilon,B_\epsilon)-S_{\rm red}(\rho_0,B_0)
=S_{\rm red}(\rho_0,B_\epsilon)-S_{\rm red}(\rho_0,B_0).
$$

Here $B_\epsilon$ denotes the coordinate representation of the tracked physical ball. At a finite site regulator this identity holds for each selected set of sites; a continuous shape variation requires a continuum or smoothed-cut prescription. Keeping only the Einstein area and same-cut state entropy gives a nonzero $r^4$ response. This is a diagnostic of that comparison, not the total renormalized generalized entropy of the moving ball.

The instantaneous reference Gaussian for the massless reduced scalar is equivalent on the flat reference slice to the free scalar vacuum after constant canonical rescaling. For example, at fixed coordinate cutoff its round-sphere logarithmic term is $-(1/90)\log(R/\epsilon_{\rm coord})$. This piece changes under the coordinate displacement by $-\delta R/(90r)$, even though the same-cut state entropy is unchanged. A cutoff fixed in proper distance, or a matched gravitational entropy counterterm, must be handled with the spatial metric variation as well. The coordinate-cut example cannot fix the renormalized shape contribution in the physical comparison. [Casini and Huerta, scalar sphere logarithm and concentric-sphere mutual information](https://arxiv.org/abs/1512.06182)

🟠 [Next] The following section evaluates the vacuum shape response with a fixed proper-distance collar. The full microscopic matching and higher-derivative generalized volume still require an independent calculation.

### Proper-distance collar and the moving vacuum contribution

🟢 [Done] Computed the collar contribution from the area and logarithmic terms of the reduced scalar reference vacuum. Matched the power divergence to a local Einstein area subtraction with the same collar scale. In this specified comparison the fixed-volume $r^4$ term does not cancel. Run [proper_distance_collar.py](experiments/proper_distance_collar.py).

Keep the clock-aligned Einstein-scalar configuration perturbation $f(\varrho)=\sin(k\varrho)/(k\varrho)-1$. The spatial metric at the selected clock reading is $e^{2\epsilon f}\delta_{ij}$ and the central geodesic sphere has coordinate radius $R(\epsilon)$ fixed by its physical volume. Define the inner and outer cuts $R_\pm$ at signed radial proper distances $\pm d/2$ from this sphere, with $d$ fixed. Take the spatial continuum at nonzero $d$ and then $d/r\to0$ at fixed $r$ before extracting the small-ball coefficient. The first variations are

$$
\delta R_\pm=\delta R-\int_r^{r\pm d/2}f(\varrho)\,d\varrho,
\qquad \delta R=-r f_B .
$$

Use half the mutual information of the interior of $R_-$ and the exterior of $R_+$ as the regulated entropy. The state is a displacement of the instantaneous flat reference Gaussian, and the displacement factorizes for both regions and their union. Only the change of the cuts enters this mutual information. The reference scalar vacuum uses $\xi=(R_++R_-)/[2(R_+-R_-)]$. Its area and logarithmic contributions are $s_2\xi^2+s_{\log}\log\xi$ with $s_2=4\pi(0.0055351600)$ and $s_{\log}=-1/90$. This calculation uses the established short-collar coefficients. Any additional remainder with vanishing logarithmic derivative as $\xi\to\infty$ has zero limiting first variation here. The script checks the geometry and the variation of these terms without recomputing the full mutual information spectrum. [Casini and Huerta, concentric-sphere scalar coefficients, Section 4.2](https://arxiv.org/abs/1512.06182)

The logarithmic scale varies as

$$
\delta\log\xi
=f(r)-f_B+d^2\left[\frac{f''(r)}{24}-\frac{f'(r)}{8r}\right]+O(d^4)
$$

at fixed $r$. The leading area divergence in the entropy variation is $(s_2/4\pi d^2)\delta A|_V$. The $O(d^2)$ shape correction also matters because it multiplies $d^{-2}$. Subtracting the divergent local area term leaves

$$
\delta S_{\rm vac}^{\rm sub}
=s_{\log}\,[f(r)-f_B]
+\frac{s_2r^2}{12}\left(f''(r)-\frac{3f'(r)}r\right).
$$

The second term belongs to the specified symmetric proper-distance collar.

The local Einstein action coefficient $A_E(d)$ gives conical entropy density $4\pi A_E(d)$. Hold the renormalized coefficient $A_{E,R}=M_{\rm Pl,R}^2/2$ fixed and use the same $d$ to impose $4\pi A_E(d)=4\pi A_{E,R}-s_2/(4\pi d^2)$. This local renormalization condition cancels the collar power divergence. It does not supply an independent calculation of the smooth gravitational determinant regulated by the collar. In particular, additive local surface functionals cancel in the separated-region mutual information, so independent finite gravitational counterterms cannot be extracted from it alone.

For this profile, $f(r)-f_B=-k^2r^2/15+k^4r^4/210+O(r^6)$. The $r^4$ coefficient of the finite $s_2$ term is zero because the derivative combination annihilates the $r^4$ monomial in $f$. Including the renormalized Einstein area and the unchanged same-cut state entropy gives

$$
\delta S_{\rm comparison}|_V
=k^2\left(\frac{s_2}{18}+\frac1{1350}\right)r^2
-\left(\frac{16\pi^2M_{\rm Pl,R}^2}{15}k^2+\frac{k^4}{18900}\right)r^4
+O(r^6).
$$

The two displayed $r^4$ contributions have the same sign for positive $M_{\rm Pl,R}^2$ and nonzero $k$. The numerical check uses four collar widths and four ball radii. The result is for the calculated reduced vacuum terms and the Einstein area matching, with no additional finite geometric terms specified. The full coupled gravitational response remains open until the smooth determinant and finite boundary terms are derived in a physically matched regulator.

🟠 [Next] The following section evaluates the usual local metric curvature-squared entropy on the moving-ball data. The common microscopic regulator and finite clock-dependent terms still require independent derivation.

### Local curvature-squared matching on the moving clock data

🟢 [Done] Tested the ordinary covariant curvature-squared entropy terms on the solved Einstein-scalar initial data. Used two nonuniform profiles to separate them from the collar logarithm. Run [clock_curvature_counterterms.py](experiments/clock_curvature_counterterms.py).

Keep the two-derivative expanding scalar-clock solution and the configuration displacement at the selected clock reading, with $a_{\rm FLRW}=1$, $\delta\zeta=f$, $\delta\dot\zeta=0$, $\delta\alpha=0$, and $\delta\psi=-f/H$. The constraint gives $\delta R^{(3)}=-4\Delta f$ and $\delta K=\Delta f/H$. These are generally nonzero. The spacetime curvature that enters a covariant local entropy term is different. The trace-reversed Einstein-scalar equation gives $R_{\mu\nu}=M_{\rm Pl}^{-2}\partial_\mu\varphi\,\partial_\nu\varphi$. In the uniform-clock frame this gives $R_{ij}^{(4)}=0$ and $R^{(4)}=-\dot{\bar\varphi}^{\,2}/(M_{\rm Pl}^2N^2)$. Because the lapse is unperturbed on this slice, $\delta R^{(4)}=0$ there.

To compute the electric Weyl tensor, use the spatially projected Gauss equation in the clock frame:

$$
E_{ij}=\left[R^{(3)}_{ij}+K K_{ij}-K_i{}^k K_{kj}-\tfrac12 R^{(4)}_{ij}\right]^{\rm TF}.
$$

Here the trace-free part of the intrinsic Ricci perturbation is $-(\partial_i\partial_j f)^{\rm TF}$. The linear extrinsic-curvature combination gives $H\delta K^{\rm TF}_{ij}=(\partial_i\partial_j f)^{\rm TF}$ from the solved shift. Thus $\delta E_{ij}=0$ throughout the slice. The linear magnetic Weyl tensor vanishes as well because the shear is a spatial Hessian and its symmetrized curl is zero. This cancellation does not require spherical symmetry. The test uses a nondiagonal Hessian as well as an isotropic Hessian. [Arnowitt, Deser, and Misner, constraints and spatial geometry](https://arxiv.org/abs/gr-qc/0405109)

Consider a local entropy functional from metric terms $A_E R+B_R R^2+B_C C^2+B_E E_4$, at fixed physical volume, using the same collar definition as in the previous section. In the usual metric replica prescription on a spherical cut, the $R^2$ entropy changes by $8\pi B_R\bar R^{(4)}\,\delta A$ because $\delta R^{(4)}=0$ on the slice. This has the same area dependence as the Einstein term; it can be included once in a reference entropy-area density $\eta_{\rm ref}=4\pi A_E+8\pi B_R\bar R^{(4)}$. The Weyl entropy has zero first variation: both the spacetime Weyl perturbation and the background trace-free extrinsic curvatures vanish for this sphere. The Euler entropy depends only on the sphere topology and has zero first variation. Thus this metric curvature-squared sector provides no separate shape term at fixed physical volume when evaluated on the specified initial data. It does not fix $\eta_{\rm ref}$ from an independent static measurement. [Fursaev, Patrushev, and Solodukhin, curvature-squared replica terms](https://arxiv.org/abs/1306.4000)

For a radial profile $f=c_2 r^2+c_4r^4+O(r^6)$ at the center, the half-mutual-information collar comparison gives the following $r^4$ coefficient after the leading $r^2$ term is accounted for:

$$
\left[\delta S_{\rm comparison}|_V\right]_{r^4}
=\frac{16\pi}{5}\eta_{\rm ref}c_2+\frac47s_{\log}c_4.
$$

The finite power-collar term annihilates the $r^4$ monomial. In addition to the original profile, take
$f=(\mathrm{sinc}(kr)-1)-(\mathrm{sinc}(2kr)-1)/16$, with $\mathrm{sinc}(x)=\sin(x)/x$. It has $c_2=-k^2/8$ and $c_4=0$. This removes the logarithmic $r^4$ contribution without removing the geometric area response. For positive independently matched $\eta_{\rm ref}$ the nonzero coefficient is then $-2\pi\eta_{\rm ref}k^2/5$. The script checks the two profiles over four radii.

The calculation evaluates the curvature-squared entropy terms on the leading Einstein-scalar initial data. If the higher-derivative operators are included in the field equations, their corrections to the constrained geometry and to a possibly different fixed geometric quantity must also be computed at the same order. This result therefore classifies the local metric entropy terms on these data. It does not exclude clock-dependent operators, higher derivatives of curvature, edge contributions, or a different vacuum selected in a completed microscopic theory.

🟠 [Next] The following section tests a specified induced action that couples to both intrinsic curvature and clock expansion. More general clock operators and higher-derivative corrected constraints remain open.

### Induced clock-foliation terms on the moving ball

🟢 [Done] Added a specified induced action that couples directly to intrinsic spatial curvature and clock expansion. Re-solved the scalar constraints with those coefficients and tested the fixed-volume $r^4$ response using the area entropy of the same heavy-field proper-time band. Run [clock_induced_ball.py](experiments/clock_induced_ball.py).

Use the clock-defined effective metric of the Gaussian tensor determinant, with $\widetilde h_{ij}=v^{-2}h_{ij}$, unchanged lapse and shift, and $v>0$ constant. Fix a finite proper-time band $[s_1,s_2]$ in the effective metric, with $\sqrt{s_2}\ll r$ and both metric and clock smooth at that scale away from the cut. Let $C=5(192\pi^2)^{-1}\int_{s_1}^{s_2}e^{-M^2s}\,ds/s$. Retain the two-derivative part and match away the zeroth-derivative term. Combine the induced $\widetilde R$ term with the bare physical Einstein term and a minimally coupled massless scalar clock. The gravity action in clock-adapted coordinates is

$$
\Gamma_{\rm grav}^{(2)}
=\int N\sqrt h\left[A_R R^{(3)}
  +A_K(K_{ij}K^{ij}-K^2)\right]\,dt\,d^3x,\qquad
A_R=A_0+C/v,\quad A_K=A_0+C/v^3.
$$

Both coefficients are positive for $A_0,C>0$. The two induced pieces are linked by the specified determinant; their coefficients are not fit to a ball. The calculation uses the usual smooth ADM decomposition, including the same convention for its discarded bulk total divergence as in the earlier matching. [Vassilevich, Laplace-type heat coefficients](https://arxiv.org/abs/hep-th/0306138) · [Arnowitt, Deser, and Misner, canonical decomposition](https://arxiv.org/abs/gr-qc/0405109)

The lapse constraint is $A_RR^{(3)}+A_K(K^2-K_{ij}K^{ij})=\rho_\varphi$. The homogeneous reference obeys $\bar\rho_\varphi=6A_K H^2$. In uniform-clock scalar gauge, the nonhomogeneous momentum constraint still gives $\alpha=\dot\zeta/H$, since $A_K$ is constant and the scalar momentum density normal to the slice vanishes. For $\delta\zeta=f$, $\delta\dot\zeta=0$, at a reference reading with $a_{\rm FLRW}=1$, the solution is

$$
\alpha=0,\qquad \psi=-\frac{A_R}{A_K}\frac{f}{H},\qquad
\delta K=\frac{A_R}{A_K}\frac{\Delta f}{H},\qquad
\delta R^{(3)}=-4\Delta f,\qquad \delta\rho_\varphi=0 .
$$

This changes the shift and expansion of the earlier data when $v\ne1$, while the intrinsic conformal geometry at the chosen reading is still set by $f$. To obtain the reduced quadratic scalar action, rescale the lapse by $\widehat N=c_gN$ with $c_g^2=A_R/A_K$. The smooth gravity action is then Einstein with coefficient $\widehat A=\sqrt{A_R A_K}$ in the rescaled metric. In uniform-clock gauge the massless clock kinetic term takes the standard comoving form after $\widehat\varphi=\sqrt{c_g}\varphi$. The resulting $\zeta$ action has time-kinetic coefficient $2A_Ka_{\rm FLRW}^3\varepsilon_H$ and spatial gradient coefficient $2A_Ra_{\rm FLRW}\varepsilon_H$ in the physical time convention. Here $\varepsilon_H=3$ for the homogeneous massless clock. The instantaneous vacuum on the flat slice has the same regional entropies as the massless scalar after a constant local canonical rescaling. The configuration displacement preserves the same-cut state entropy. [Maldacena, uniform-field constraint reduction](https://arxiv.org/abs/astro-ph/0210603)

For the heavy determinant's entropy use canonical fiber gluing and retain its local leading cone area term, with the same $s_1,s_2$ used in $C$. The area in its effective metric is $A_h/v^2$. Therefore its entropy is $4\pi C A_h/v^2$, and including the physical Einstein term gives the density $\eta_{\rm band}=4\pi(A_0+C/v^2)$. This derives the area contribution used here from the regulated heavy sector. Neither the coefficient of $R^{(3)}$ by itself nor the smooth lapse rescaling is an independent prescription for sewing the physical cut. The reduced scalar keeps its separate proper-distance collar and its previously specified local area subtraction. Here $A_0$ includes any matched reference contribution used for that subtraction, and the heavy band is counted only once. A common microscopic matching of the complete light and heavy entropy, including their finite boundary terms, is outside this leading-area calculation. [Solodukhin, proper-time cone entropy](https://arxiv.org/abs/1104.3712)

At fixed physical volume use the two-sinc profile of the previous section, with $c_2=-k^2/8$ and $c_4=0$ in its central expansion. The area is $\delta A|_V=-(2\pi/5)k^2r^4+O(r^6)$. The area-subtracted light vacuum collar has no $r^4$ coefficient on this profile, and the same-cut light state entropy is unchanged. Thus the retained response is

$$
\left[\delta S_{\rm comparison}|_V\right]_{r^4}
=-\frac{2\pi}{5}\,\eta_{\rm band} k^2\ne0.
$$

The time- and space-curvature couplings change the constraint coefficients without producing cancellation in this comparison. The script checks three speeds, including the luminal reference, and solves the updated lapse equation before testing the entropy. Its proper-time band is shorter than the squared radii in the numerical window. The calculation is a two-derivative and leading-area test, rather than a strict small-ball limit through the proper-time scale or a proof for arbitrary foliation-dependent operators. Additional local curvature or clock terms and their entropy may contribute beyond the retained order.

🟠 [Next] The next section computes the four-derivative terms of the luminal member, solves the corrected constraints, and tests the retained local entropy. The nonluminal member and independent finite clock terms remain open.

### Four-derivative shell terms and the corrected moving-ball constraint

🟢 [Done] Derived the four-derivative terms from the same heavy-tensor proper-time band and solved the corrected scalar lapse and momentum constraints for the luminal member. Recomputed the local boundary entropy on that data. Run [higher_derivative_clock_ball.py](experiments/higher_derivative_clock_ball.py).

Set $v=1$, so the matter and shell effective metrics agree. Write $A=A_0+C$ for the matched two-derivative coefficient and define
$J=\int_{s_1}^{s_2}e^{-M^2s}\,ds/s$ in the same band that gives $C=5(192\pi^2)^{-1}\int_{s_1}^{s_2}e^{-M^2s}\,ds/s^2$. The Lorentzian higher-derivative Lagrangian from the minimal rank-five Bochner operator is

$$
\frac{J}{32\pi^2}
\left[5\left(\frac{R^2}{72}+\frac{C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}}{120}
-\frac{E_4}{360}\right)
+\frac{\operatorname{tr}(\Omega_{\mu\nu}\Omega^{\mu\nu})}{12}\right].
$$

Here $C_{\mu\nu\rho\sigma}$ is the Weyl tensor, distinct from the coefficient $C$. Denote the scalar and Weyl couplings by $B_R=5J/(2304\pi^2)$ and $B_C=5J/(3840\pi^2)$. Use the same treatment of the integrated total derivative and the topologically completed Euler term as in the curved-ball calculation. Use identity fiber gluing for the heavy regional trace and the usual metric cone prescription for the rank part. Work on the perturbative branch continuously connected to the Einstein-scalar solution. In a constraint term already proportional to a four-derivative coefficient, evaluate the higher time derivatives using the leading equations, rather than keeping extra modes of a truncated action. [Vassilevich, four-derivative heat coefficient](https://arxiv.org/abs/hep-th/0306138) · [Fursaev, Patrushev, and Solodukhin, geometric cone curvature terms](https://arxiv.org/abs/1306.4000)

Choose the positive-expansion reference and the initial comoving scalar data $\zeta=f$, $\dot\zeta=0$ at $a_{\rm FLRW}=1$. This notation refers to the perturbation coefficient. At zeroth order in $B_R,B_C$, $\bar R=-6H^2$, $\dot{\bar R}=-6H\bar R$, $\delta K_0=\Delta f/H$, and $\delta R$ and the electric and magnetic Weyl tensors vanish on the test slice. They need not remain zero in time. In particular, $\delta\dot R=-2\bar R\,\Delta f/H$ follows from the clock trace equation and the leading scalar evolution $\ddot\zeta=\Delta f$ at the chosen time. The clock-projected spatial bundle has a trivial reference connection on flat FLRW slices in a comoving orthonormal frame. At linear order its spatial connection is that of the spatial metric, and the temporal internal rotation from a scalar shift is zero. Thus the quadratic connection-curvature action in this scalar calculation is independent of lapse and longitudinal shift. It does not correct these two constraints. Its canonical entropy variation also vanishes by the component trace under the stipulated gluing.

Let $U^{R}_{\mu\nu}$ and $U^{C}_{\mu\nu}$ be the metric Euler tensors of $R^2$ and Weyl-squared, so the field equation reads $2(A G_{\mu\nu}+B_R U^{R}_{\mu\nu}+B_C U^{C}_{\mu\nu})=T_{\mu\nu}$ in the metric sector. Work with projections onto the normalized clock normal $n$ and the slice. The $R^2$ tensor is $2R R_{\mu\nu}-g_{\mu\nu}R^2/2+2(g_{\mu\nu}\Box-\nabla_\mu\nabla_\nu)R$. The nonzero contributions to the order-reduced constraint at the chosen reading are

$$
\delta U^R_{nn}=-24\bar R\,\Delta f,\qquad
\delta U^R_{ni}=\frac{4\bar R}{H}\partial_i\Delta f,\qquad
\delta U^C_{ni}=-8H\partial_i\Delta f,\qquad
\delta U^C_{nn}=0.
$$

For the Weyl momentum contribution, the Weyl-squared variation is conformally covariant on the four-dimensional conformally flat background. In the flat conformal frame at the chosen reading the nonzero term is $4\partial_j\delta\dot E_{ij}$, where $\delta\dot E_{ij}=-3H(\partial_i\partial_j f)^{\rm TF}$. The lapse contraction contains only spatial derivatives of $E_{ij}$ and vanishes on this slice. [Bueno et al., curvature-action variation](https://arxiv.org/abs/1612.04374) · [Conformal weight of the Bach tensor](https://link.springer.com/article/10.1140/epjc/s10052-024-13168-9)

The corrected homogeneous lapse equation at fixed $H$ is $\bar\rho_\varphi=6AH^2+324B_RH^4$ at this order. In the linear density variation, use $\delta\rho_\varphi=-12AH^2\alpha$ because the lapse perturbation $\alpha$ is already of first order in the higher-derivative coefficients. The momentum equation fixes $\alpha$ and the lapse equation then fixes $\psi$, with the same infrared convention as before:

$$
\alpha=\frac{12B_R+4B_C}{A}\Delta f,\qquad
\psi=-\frac{f}{H}\left(1+\frac{12B_R\bar R}{A}\right),\qquad
\delta K=-3H\alpha-\Delta\psi .
$$

The correction induces a nonzero clock energy variation even though it was zero in the two-derivative comparison. The script checks both updated constraints exactly for the example Fourier amplitude.

For the boundary calculation the intrinsic slice data $f$ are held fixed by the initial-data choice, so the physical fixed-volume area variation is the same geometric functional of $f$. The $R^2$ entropy shifts the reference area density by $8\pi B_R\bar R$. Its additional term proportional to $B_R\delta R$ is second order in four-derivative coefficients, since $\delta R$ vanished at leading order. Likewise the Weyl entropy is zero at the retained order, even though the Weyl momentum contribution changed the lapse. The connected fiber heat trace has no linear contribution on the specified replica. The local geometric result is $\eta_{\rm ref}\delta A|_V$, with $\eta_{\rm ref}=4\pi(A+2B_R\bar R)$.

For a one-loop comparison, retain the leading reduced scalar vacuum collar response of the previous section. In a loop expansion a heavy one-loop change of the light vacuum determinant is a mixed higher-loop correction. The regional algebra, clock conditioning, and collar subtraction are those specified earlier. For the two-sinc profile with no central quartic monomial the retained light collar has zero $r^4$ coefficient. Therefore the retained fixed-volume coefficient is

$$
\left[\delta S_{\rm comparison}|_V\right]_{r^4}
=-\frac{2\pi}{5}\eta_{\rm ref}k^2 .
$$

It is nonzero in the perturbative regime with $\eta_{\rm ref}>0$. The numerical check uses a common band $[10^{-6},2\times10^{-6}]$ for the heavy induced Einstein coefficient and both curvature-squared couplings. It verifies the coefficient over four radii in the local band regime. This test includes solved higher-derivative constraints and the corresponding local entropy, at fixed physical volume, for $v=1$. It does not derive the finite terms of a unified microscopic collar prescription, evaluate additional clock interactions, or establish the result at $v\ne1$.

🟠 [Next] The next section supplies a common proper-time Gaussian benchmark and an action-derived fixed volume. The physical inhomogeneous light determinant still has to be computed.

### Shared proper-time band and the Einstein-frame volume test

🟢 [Done] Matched a light and heavy Gaussian comparison in a common proper-time band, derived its local boundary terms and a fixed generalized volume from the retained action, and tested the corrected constraints. The actual inhomogeneous reduced clock determinant remains open. Run [shared_regulator_clock_ball.py](experiments/shared_regulator_clock_ball.py).

Stay in the luminal member and use the expanding clock-aligned reference. At leading order the reduced scalar on homogeneous flat FLRW has constant $\varepsilon_H=3$. Its quadratic action on that reference becomes the massless minimally coupled scalar action after a constant canonical normalization. This equivalence fixes the homogeneous operator. To conduct a shared-regulator benchmark, **choose** its off-reference extension to be the minimal covariant scalar operator $D_l=-\nabla^2$. For the five heavy components use the previously specified projected Bochner operator $D_h=-\nabla_\Omega^2+M^2$. Take a single finite proper-time band on the same metric, with identity gluing for the internal bundle, and the metric cone prescription for the rank terms. This defines a common Gaussian comparison. It is not yet a derivation of the physical light Hessian on the inhomogeneous constrained background. [Maldacena, reduced scalar dynamics](https://arxiv.org/abs/astro-ph/0210603) · [Vassilevich, Laplace-type coefficients](https://arxiv.org/abs/hep-th/0306138)

Write $I_l,I_h$ for $\int_{s_1}^{s_2}ds\,e^{-m^2s}/s^2$ at masses $0,M$, and $J_l,J_h$ for the integrals with $ds/s$. After matching the cosmological term, the smooth coefficients are

$$
A_E=A_0+\frac{I_l+5I_h}{192\pi^2},\qquad
B_R=\frac{J_l+5J_h}{2304\pi^2},\qquad
B_C=\frac{J_l+5J_h}{3840\pi^2}.
$$

The Euler coefficient is $-(J_l+5J_h)/(11520\pi^2)$ and the projected connection contributes $J_h\operatorname{tr}\Omega^2/(384\pi^2)$ in the action. Use the topologically completed Euler contribution and the same total-derivative convention as before. The cone area response is $(I_l+5I_h)/(48\pi)$ per unit area, exactly $4\pi(A_E-A_0)$. The band contributions are accounted for once through the matched action and its boundary terms; the separate light mutual-information collar is not added to this benchmark. For fixed band bounds these contributions are finite, but this is not a claim about all finite terms of the renormalized theory. [Solodukhin, proper-time entropy and coupling renormalization](https://arxiv.org/abs/1104.3712)

For a specified generalized volume use the Einstein-frame volume of the $F(R)=A_E R+B_R R^2$ sector. This is defined from the action by its auxiliary scalar $F'(R)$, not by imposing stationarity on the test ball. Normalize the conformal transformation to the spatially homogeneous reference at the chosen clock reading. For $F'(\bar R)>0$ this gives

$$
W_E=\int_B\left[\frac{F'(R)}{F'(\bar R)}\right]^{3/2}dV,\qquad
\delta W_E=\delta V+\frac{3B_R}{A_E+2B_R\bar R}\int_B\delta R\,dV_0 .
$$

This coincides at first order with the normalized curvature-derivative expression of the $f(R)$ comparison. The Weyl curvature derivative is trace free and has zero volume-projection contribution, while the explicitly spatial projected connection has zero contraction with the clock normal in that projection. The Euler term is treated topologically. This defines a fixed geometric quantity in the specified local action. It does not assert that the maximally symmetric causal-diamond first law already holds on expanding FLRW with a fluctuating clock. [Bueno et al., $f(R)$ generalized volume](https://arxiv.org/abs/1612.04374)

Re-solve the luminal expanding-background constraints of the preceding section with the total $A_E,B_R,B_C$. At $\zeta=f,\ \dot\zeta=0$ on the chosen reading, the corrected lapse is $(12B_R+4B_C)\Delta f/A_E$ and the shift potential is $-f(1+12B_R\bar R/A_E)/H$. The scalar energy changes through this lapse, and the checked normal and momentum constraints include these corrections. On the leading constrained data $\delta R=\delta C_{\mu\nu\rho\sigma}=0$ on the slice. The corrected scalar curvature perturbation enters $\delta W_E$ multiplied by $B_R$ and the corrected Weyl perturbation enters the entropy multiplied by $B_C$. Both effects are beyond first order in the four-derivative couplings for this profile. Thus fixed $W_E$ gives the same ball displacement as fixed $V$ at the retained order.

The finite $R^2$ boundary response in the band is $8\pi B_R\bar R\,\delta A|_V$. The Weyl and Euler variations and the identity-sewn projected-connection term add no first-order response on these data. For the two-sinc profile in the previous section the retained result is therefore

$$
\left[\delta S_{\rm band+local}|_{W_E}\right]_{r^4}
=-\frac{8\pi^2}{5}(A_E+2B_R\bar R)\,k^2 .
$$

The same-cut displacement has zero linear state modular response in the Gaussian comparison. This nonzero coefficient is verified with the corrected constraints and four ball radii in the short proper-time regime. There is also a perturbative obstruction independent of the numerical band: with a nonzero bare Einstein term and quantum and finite curvature corrections treated as loops, the leading coefficient is $-8\pi^2 A_0 k^2/5$. A candidate cancellation order by order would need another term at that same classical order, or a different leading fixed-quantity prescription. This observation does not apply to a purely induced theory with no tree Einstein term.

The result leaves open the actual shared microscopic clock-tensor question. To replace $D_l$ by the true reduced light operator, expand the coupled action to quadratic order in quantum fluctuations about the spatially inhomogeneous constraint solution, include the measure from eliminating lapse and shift, and derive the branched regional trace. Agreement of homogeneous covariances alone does not fix that operator or its finite boundary terms. The remaining long proper-time and possible clock-dependent contributions are also outside this local band result.

🟠 [Next] The following sections derive the inhomogeneous bulk scalar block and its canonical Gaussian measure. The common regulated boundary trace remains to be evaluated.

### Reduced light Hessian on inhomogeneous clock data

🟢 [Done] Derived the first-order-in-background scalar bulk Hessian by constraint elimination and the induced configuration measure of the reduced canonical theory. Found an explicit kinetic response that differs from the minimal scalar extension used in the shared-band benchmark. The branched determinant and its finite boundary coefficient remain open. Run [inhomogeneous_clock_hessian.py](experiments/inhomogeneous_clock_hessian.py).

Work at the leading Einstein-scalar order for the light one-loop operator. In uniform-clock gauge put $h_{ij}=a_{\rm FLRW}^2e^{2\zeta}\delta_{ij}$ in the scalar sector, keeping the original metric variable that specifies the cut. Let $A=M_{\rm Pl}^2/2$, $N_i$ be the covariant shift, and $E_{ij}=(\dot h_{ij}-2D_{(i}N_{j)})/2$. With the ordinary Einstein boundary convention the scalar-gauge bulk ADM action is

$$
S=\int dt\,d^3x\,\sqrt h
\left[N A R^{(3)}+
\frac{A(E_{ij}E^{ij}-E^2)+\dot{\bar\varphi}^{\,2}/2}{N}\right].
$$

The inhomogeneous background profile is $\zeta=\epsilon f(t,x)$, with $f$ evolving by the leading equation and with $\dot f=0$ at the test reading. Write the fluctuation as $z$, and use the fixed infrared inverse of the coordinate Laplacian in
$\alpha[q]=\dot q/H$ and $\psi[q]=-q/H+a_{\rm FLRW}^2\varepsilon_H\Delta^{-1}\dot q$.
The complete scalar-to-scalar quadratic **bulk form through first order in $\epsilon$** has the following coefficient-extraction representation:

1. In the ADM action substitute $\zeta=\epsilon f+t z$, $N=1+\alpha[\epsilon f+t z]$, and $N_i=\partial_i\psi[\epsilon f+t z]$.
2. Expand to total degree three and extract the coefficient of $t^2$, retaining $\epsilon^0$ and $\epsilon^1$. Polarize this form in $z$ to define the Hessian. Time and space derivatives act before the coefficient extraction. This definition preserves the original field variable and avoids integrating by parts across the future replica cut.

The representation eliminates the lapse and shift for the bulk scalar block to the stated order. Corrections to their homogeneous linear solution multiply a constraint already zero on that solution and first affect the substituted cubic action only at higher degree. Equivalently this is the first derivative of the auxiliary Schur complement. A background scalar can mix the reduced scalar and tensors at quadratic order. A mixed insertion has zero first trace against a block-diagonal reference operator with independent sewing, but block-diagonal sewing must be checked for the constrained regional algebra. The extraction here gives the scalar diagonal block and makes no assertion of full regional factorization. [Maldacena, constraint substitution through cubic order, Section 3.2](https://arxiv.org/abs/astro-ph/0210603)

The auxiliary lapse stiffness illustrates why the homogeneous extension fails. At fixed $h$, set $\delta N=\bar N\alpha$, $e_{ij}=\delta E_{ij}$, and $Q_0=A(\bar E_{ij}\bar E^{ij}-\bar E^2)+\dot{\bar\varphi}^{\,2}/2$. The quadratic terms in these auxiliary variables are

$$
\frac{\sqrt h}{\bar N}\left[
Q_0\alpha^2-2A\alpha(\bar E^{ij}-\bar Eh^{ij})e_{ij}
+A(e_{ij}e^{ij}-e^2)\right].
$$

On the leading constrained background $Q_0=\bar N^2 A R^{(3)}$, so the first term vanishes in flat FLRW and is generally present on the perturbed slice. The reduced kinetic form $\mathcal M_f$ is the velocity-velocity Hessian of the extracted action. At the test reading, an independent expression for its quadratic form is obtained by setting $z=0$, $\dot z=w$, $e_{ij}=h_{ij}w-D_{(i}s_{j)}$, and $s_i=3\partial_i\Delta^{-1}w$ at $a_{\rm FLRW}=1$. Insert these in the displayed form with $\alpha=w/H$. The script differentiates the result at zero background amplitude. For an explicit noncollinear Fourier test $f=\cos z_{\rm coord}$ and $w=\cos x_{\rm coord}(1+\cos z_{\rm coord})$, the variation of the velocity-quadratic action density divided by $A$ is $31.75$ in the chosen units. A minimal scalar with the same homogeneous kinetic normalization on the perturbed metric gives $9.00$. Both agree at zero background amplitude. This is a bulk operator comparison, not a new curvature coefficient inferred from entropy.

### Reduced measure and the remaining replica calculation

In the reduced scalar phase-space convention the canonical momentum is conjugate to the original $\zeta$ variable, as follows from the trace part of $\pi^{ij}\delta h_{ij}$. Use the canonical Liouville measure in these variables at a finite time-sliced regulator. Gaussian integration of the reduced momentum multiplies the configuration measure by $(\det\mathcal M_f)^{1/2}$ on each time step, up to a common normalization. At first order its log variation is $\tfrac12\operatorname{Tr}(\mathcal M_0^{-1}\delta\mathcal M)$. This is the measure of the reduced scalar canonical model. It is not permission to discard the determinants from an unreduced gauge-fixed covariant integral if that integral is used instead.

On a finite bulk regulator where $\mathcal O_f$ is the Euclidean quadratic form and $\mathcal M_f$ the measure metric, the normalized determinant is that of $\mathcal M_f^{-1/2}\mathcal O_f\mathcal M_f^{-1/2}$ with its induced domain. Since the inverse spatial Laplacian enters the reduced kinetic form, normalizing the field this way need not commute with restricting it to a ball. Consequently the canonical cyclic sewing of the original variables cannot just be reused as scalar identity sewing for the normalized field. The lapse and shift Green functions, the physical regional algebra, and the induced measure must be implemented on the sewn regulator before taking the shared proper-time trace.

If that replica operator is $D_n$ with the canonical measure included, the needed first variation in the same band would be $\tfrac12\int_{s_1}^{s_2}ds\,\operatorname{Tr}(e^{-sD_{n,0}}\delta D_n)$ before taking the replica derivative. The bulk Hessian above determines inputs to this trace but does not determine the sewn domains and boundary operators. A scalar Laplace-type coefficient from the earlier minimal extension is therefore not a calculation of the finite boundary term for the true reduced clock. No full fixed-generalized-volume $r^4$ cancellation is decided here. The previous nonzero classical coefficient for a separate bare Einstein term remains a perturbative check, with the same limitations on the leading boundary prescription. [Vassilevich, operator and boundary dependence of heat coefficients](https://arxiv.org/abs/hep-th/0306138)

The domain transformation can be fixed at finite time spacing. If the original configuration variable obeys $z^+=P_Bz^-$ across the seam, with $P_B$ the cyclic permutation of the retained sites, then $y^\pm=\mathcal M_\pm^{1/2}z^\pm$ obeys

$$
y^+=\mathcal M_+^{1/2}P_B\mathcal M_-^{-1/2}y^- .
$$

The two measures need not be the same if the data differ on the two sides. Even with the same mass matrix on both sides, this transformation does not reduce to $P_B$ if the mass matrix mixes sites across the cut. A finite coupled Gaussian transfer comparison in [reduced_clock_sewing.py](experiments/reduced_clock_sewing.py) implements both domains with the same proper-time band. The one-sheet response agrees; at two sheets the linear band-action responses are $-0.046293670$ for the transported canonical seam and $+0.015549479$ if the permutation is left unchanged. This benchmark isolates the change in replica domain. It is not a numerical estimate of the finite sphere coefficient of the constrained clock.

🟠 [Next] The next section evaluates the transported seam insertion of the inhomogeneous ADM kinetic operator on a lattice ball. The complete sewn trace and the finite ball coefficient remain to be extracted.

### Induced replica seam of the reduced clock on a spherical cut

🟢 [Done] Applied the transported sewing rule to the actual first-order ADM kinetic block for a radially inhomogeneous clock profile on a spatial lattice. Evaluated the seam insertion in a common finite proper-time band for the light block and the heavy reference. The full ball determinant and generalized-volume coefficient remain open. Run [reduced_clock_ball_seam.py](experiments/reduced_clock_ball_seam.py).

To isolate this term, freeze the clock data at the test reading. Use the constrained velocity form of the preceding section, divide by the homogeneous coefficient, and write the normalized mass metric $\mathcal M=I+\epsilon M_1+O(\epsilon^2)$. Construct $M_1$ from the spatial derivative matrices, the fixed inverse Laplacian on nonconstant modes, and the chosen profile $f$. At $a_{\rm FLRW}=1$, the fields used in the velocity form are $w=\dot z$, $s_i=3\partial_i\Delta^{-1}w$, and $\alpha=w/H$. The implemented matrix reproduces the prior noncollinear Fourier test of the bulk kinetic form. The test relative to the physical region uses a sampled radial sinc-minus-one profile tapered outside the ball. Its periodic spectral regulator projects out the homogeneous part of the *mass variation*, while a positive reference oscillator regulator retains a full local site algebra. The ball is the set of lattice sites inside the clock-slice sphere at the reference amplitude. For small enough variation no site changes membership. This construction evaluates the sewing insertion at that set of sites; it does not approximate the moving-cut derivative by that fact.

For $n$ integer sheets let $P_B$ be the canonical cyclic permutation. Its first transported variation is $\delta\widetilde P_B=[M_1,P_B]/2$, with $M_1$ repeated across sheets. In the replica Fourier basis the unperturbed seam in branch $j$ is $I+(e^{2\pi i j/n}-1)\Pi_B$, where $\Pi_B$ is the spatial projector onto the sites in the ball. The normalizations use the same frozen mass metric on each side. Each Euclidean time-link action is a squared difference of adjacent normalized variables. Vary the final link by the transported seam, leaving the bulk Hessian fixed to extract the domain contribution. For each branch this gives an explicit Hermitian operator insertion $\delta D_{\rm seam}$ and a band variation

$$
\delta W_{\rm seam}(n)
=\frac12\int_{s_1}^{s_2}ds\,
\operatorname{Tr}(e^{-sD_{n,0}}\delta D_{\rm seam}).
$$

In the finite numerical test use the same dimensionless band $[0.02,0.04]$ and time lattice for the two reference field operators. With 125 spatial sites and four temporal steps the results are:

| Reference radius | Sites in ball | $\delta W_{\rm seam}(1)$ | $\delta W_{\rm seam}(2)$ | $\delta W_{\rm seam}(3)$ |
|---:|---:|---:|---:|---:|
| 0.27 | 7 | 0 | +0.280214 | +0.423390 |
| 0.38 | 19 | 0 | -0.087399 | -0.134431 |

The two-sheet trace insertion agrees with a separate central difference that transports the seam by the exact square root of the perturbed mass matrix. The heavy reference has a site-local mass metric from the volume element, which commutes with the site projector. Its transported-seam contribution is zero in this same band. This heavy statement is only about the domain change from kinetic normalization. The heavy field can still have a bulk curvature response and the ordinary cone entropy.

The contrast establishes that the original-variable sewing can change the light proper-time replica response even when the reference is a local Gaussian. The displayed entries are **integer-replica action variations from one insertion**, not von Neumann entropies or finite coefficients of $r^4$. Two radii on one coarse lattice do not resolve a small-ball expansion. A replica derivative at one requires the normalized physical replica family, not an interpolation of these entries alone. The full regulated calculation also needs the remaining inhomogeneous time and spatial Hessian insertion, smooth-background subtraction, the continuum moving-cut response at fixed generalized volume, and any scalar-tensor regional constraint contribution. None of these is determined by the isolated insertion. Consequently no full fixed-generalized-volume cancellation is decided here.

🟠 [Next] The next section implements the full frozen-reading quadratic transfer matrix. The time-dependent and continuum moving-cut traces remain open.

### Frozen-reading transfer matrix and the canonical replica derivative

🟢 [Done] Constructed the finite transfer Hamiltonian of the reduced scalar, including its position, velocity, and mixed forms. Evaluated the canonical $n=1$ derivative and compared separate integer-replica band traces with the heavy field at the same regulator. Run [reduced_clock_transfer.py](experiments/reduced_clock_transfer.py).

At the selected clock reading use $a_{\rm FLRW}=1$, $\dot f=0$, and freeze the background coefficients for a transfer comparison. Compute the scalar quadratic fluctuation form from the cubic ADM action by subtracting the constant term and extracting the term quadratic in the fluctuation around the nonuniform $f$. The implementation retains the intrinsic spatial-curvature terms, clock kinetic energy, longitudinal shift, and all velocity-position cross terms. Its velocity block agrees with the independent kinetic extraction used in the seam test. Use the standard reduced quadratic-action convention at the homogeneous reference and the direct cubic ADM extraction for the change. This is a specified canonical convention at one reading. It does not evolve the background or determine a boundary prescription for the full time-dependent path integral.

In original reduced clock variables $z,p$ write the quadratic Lagrangian as
$\dot z^{\mathsf T}\mathcal M\dot z/2+\dot z^{\mathsf T}Bz-z^{\mathsf T}Kz/2$. Its canonical momentum is $p=\mathcal M\dot z+Bz$ and the frozen Hamiltonian is

$$
H_{\rm fr}=\tfrac12(p-Bz)^{\mathsf T}\mathcal M^{-1}(p-Bz)+\tfrac12z^{\mathsf T}Kz .
$$

Use symmetric operator ordering and the canonical Hilbert space of the finite oscillator sites. The background perturbation is small enough that the Hamiltonian is positive. The transfer operator is $e^{-\Delta\tau H_{\rm fr}}$. Integrating over $p$ in the short-step kernel gives the configuration measure proportional to $(\det\mathcal M)^{1/2}$ and gives an imaginary mixed derivative in the Euclidean action. This kernel sews the original variables on the sites inside the cut. A change to normalized variables transports the seam as in the preceding section.

For the canonical Gaussian transfer trace use the ground-state limit of the frozen Hamiltonian. Obtain the regional occupation numbers $b_j=\nu_j-\tfrac12$ from its restricted covariance. They determine the normalized fractional trace for real $n$ near one:

$$
W_n^{\rm can}=-\log\operatorname{Tr}\rho_B^n
=\sum_j\log[(1+b_j)^n-b_j^n].
$$

The derivative at one is the Gaussian entropy and is checked directly against the derivative of the fractional trace, without fitting integer replicas. A two-sided change of the inhomogeneous background gives first variations $-0.377703421$ and $-0.505796764$ for the seven-site and nineteen-site balls. They are unbanded finite-regulator state comparisons on fixed sets of sites. They are not finite gravitational boundary coefficients.

Independently, put the full change of the frozen quadratic form on a four-step Euclidean time regulator, using midpoint links and the canonical measure. Include the transported seam in both the velocity and potential terms. Compare the heavy reference on the same regulator and proper-time band $[0.02,0.04]$. For the heavy test include the base-metric kinetic, gradient, and mass variations. The identity-sewn connection has zero first trace at the trivial reference. For both fields subtract $n\delta W_1$ from the integer-replica band variation. The resulting first variations are:

| Reference radius | Light, $n=2$ | Light, $n=3$ | Heavy rank five, $n=2$ | Heavy rank five, $n=3$ |
|---:|---:|---:|---:|---:|
| 0.27 | -0.075035 | -0.112641 | +0.003127 | +0.004884 |
| 0.38 | -0.017884 | -0.043499 | +0.003657 | +0.005753 |

The band-restricted determinant is a different observable from the complete normalized canonical fractional trace. An analytic continuation of the partial band contributions must be tied to a common physical prescription; the canonical formula for the complete transfer trace does not give that continuation by itself. In particular, the finite one-sheet subtraction cancels the replicated smooth contribution for the same time regulator but does not prove that any remaining number is a universal continuum surface term.

Both calculations use a $3^3$ spatial grid with a fixed set of sites at each radius and a positive infrared oscillator convention. The data do not control the change in site membership when the physical ball moves, the time evolution of the clock background, or possible scalar-tensor sewing from the constrained regional algebra. The two radii therefore do not isolate an $r^4$ coefficient. No conclusion about the cancellation of the finite fixed-$W$ residual follows from these checks.

🟠 [Next] The next section implements time-dependent canonical transfer on a shared spatial regulator and tests boundary tracking. The common renormalized continuum response remains open.

### Evolving clock transfer and a moving-boundary lattice diagnostic

🟢 [Done] Implemented time-dependent Gaussian transfer operators for the light and heavy sectors in original canonical variables, computed their normalized canonical $n=1$ derivatives on a common spatial regulator, and separated the reference shape response of the moving ball. The continuum entropy matching remains open. Run [evolving_clock_transfer.py](experiments/evolving_clock_transfer.py).

Use the luminal Einstein-scalar reference with $a_{\rm FLRW}(t)=t^{1/3}$ between $t=0.9$ and $1$ in the chosen units. Evolve the leading inhomogeneous clock-slice background by its linear scalar equation, with a radially tapered sinc profile and $\dot f=0$ at the final clock reading. Use the same periodic box of length $1.8$ and the same spatial spectral regulator for both sectors. The spatially constant scalar mode has the infrared convention of the transfer comparison; a lattice mean is removed from the sampled deformation. The light Hessian is extracted from the constrained cubic ADM form at each time step, including the background rate $\dot f$ in the lapse and shift. At $a_{\rm FLRW}=1$ and $\dot f=0$ the implementation agrees with the independent frozen-reading Hessian.

The heavy field is a rank-five Gaussian bundle on the same leading geometry. Its kinetic, potential, and mixed matrices include the volume-element, lapse, and shift variations. In the trivial comoving reference frame the five component covariances agree, and the terms linear in the internal projected connection have zero first-order entropy trace with component-blind regional sewing. The rank-five results below use five times the base-metric response. All reported entropy variations are first order in the prescribed background deformation.

For each sector take a specified initial Gaussian, namely the homogeneous instantaneous vacuum at $t=0.9$, and use it in all perturbed evolutions. Propagate the centered covariance by midpoint symplectic transfer with $JH(t)$ in the original canonical variables. Each discrete step is checked to preserve the canonical symplectic form. The momentum measure is the canonical phase-space one; converting to a configuration kernel would again require the kinetic determinant and the transported domain. At the final reading compute the normalized fractional trace from the restricted Gaussian covariance of the physical site algebra. The numerical $n=1$ derivative agrees with the direct Gaussian entropy. This common-regulator calculation uses a spatial cutoff and the complete canonical trace, not an interpolation of a truncated proper-time determinant. The common initial state on the finite regulator has not been shown to have the required ultraviolet behavior on the inhomogeneous continuum background.

Track the physical sphere using the previously defined action-based $W_E$. At the retained order for these data $\delta R^{(4)}=0$ at leading order, so the radius variation at fixed $W_E$ is the fixed-volume result $\delta R_{\rm coord}=-r f_B$. On all three tested lattices the two displaced sphere radii select the same sites as each other. Thus the canonical state variation at that fixed center has no contribution from changes in site membership. It is unsafe to treat this zero discrete crossing count as the physical shape derivative.

As a separate shape calculation, average the center of the **homogeneous reference** over one lattice cell. Let $S_0(B)$ be its regional entropy and let $B_{\mathbf n}$ be the set of sites strictly inside the radius-$r$ sphere centered at $r\mathbf n$, excluding the origin. A boundary crossing adds the origin, and translation invariance relates all lattice sites to this one. The first shape variation of the center-averaged reference entropy is then

$$
\delta S_{\rm shape}
=\frac{r^2\,\delta R_{\rm coord}}{a^3}\int_{S^2}
\left[S_0(B_{\mathbf n}\cup\{0\})-S_0(B_{\mathbf n})\right]d\Omega .
$$

The integral keeps the regulator dependence of the finite reference entropy. This is a shape diagnostic under the declared center average. It cannot simply be added to a state derivative taken at only the centered cut. A common averaged observable must also average perturbed states with the same translation prescription.

At the larger radius $r=0.67$ the numerical results are:

| Spacing | Light state response, centered | Heavy state response, centered | Light reference shape response | Heavy reference shape response |
|---:|---:|---:|---:|---:|
| 0.600 | -3.240375 | +0.790005 | +0.015113 | +0.047269 |
| 0.360 | -11.944221 | +3.371235 | +0.046972 | +0.192904 |
| 0.257 | +232.207971 | +14.560293 | +0.107227 | +0.479072 |

The small-radius case $r=0.46$ is also evaluated. Halving the time step at $a=0.36$ changed the centered state responses by at most about $0.0431$ in absolute value, much smaller than the spatial refinement changes. The sphere quadrature was varied on the coarser two spatial grids. There is no controlled continuum plateau. The raw entropies have not been matched to the gravitational determinant in this common spatial scheme, and the spatial dependence may include regulator and initial-state effects. These observations neither prove nor rule out cancellation of the renormalized $r^4$ term at fixed generalized volume.

🟠 [Next] The next section implements a first-adiabatic-order state and a common center average. Independent gravitational matching and a controlled continuum response remain open.

### Adiabatic initial data and a common average of the moving cut

🟢 [Done] Replaced the common homogeneous initial state by a background-matched first-adiabatic-order Gaussian. Evaluated the state and moving-boundary terms with the same cell-center average on three spatial cutoffs. Tested why the known first-order reduced operator is insufficient for matching the smooth gravitational counterterms. Run [adiabatic_clock_ball.py](experiments/adiabatic_clock_ball.py) and [lattice_counterterm_identifiability.py](experiments/lattice_counterterm_identifiability.py).

At the initial clock reading diagonalize each positive, inhomogeneous phase-space Hamiltonian $H$ and construct its instantaneous pure covariance $V_0$. The first adiabatic correction $V_1$ in the tangent space of pure Gaussian covariances solves

$$
\dot V_0=(JH)V_1+V_1(JH)^{\mathsf T}.
$$

In the basis that diagonalizes $i H^{1/2}JH^{1/2}$, the off-diagonal pure tangent connects the opposite frequency signs. Solve those entries by dividing the transformed $\dot V_0$ by $-i(\omega_i-\omega_j)$, where the eigenvalues $\omega_i$ are signed. In particular the denominators are frequency sums in absolute value for the mixing of positive and negative frequencies. Set the other entries to zero, then project the positive candidate covariance to the pure Gaussian manifold so the regulator obeys the uncertainty relation exactly. This projection changes the construction beyond the linear adiabatic term. The numerical evolution checks $VJV=J/4$ at the initial and final readings and checks the first-order transport equation in the paired spectral block. The prescription matches the finite-lattice background and its first time derivative. A first-order construction alone does not prove a continuum Hadamard property or sufficient ultraviolet control for the renormalized entropy.

For the region at the final clock reading, average the actual retained site set over centers $c$ in one lattice cell, with the same fixed inhomogeneous profile for both parts of the response. The geometry is the conformal perturbation $f$ of the final slice. Define $f_B(c)$ as its average over the unperturbed radius-$r$ ball about $c$, and let

$$
L(c,n)=\int_0^r f(c+s n)\,ds .
$$

The coordinate displacement of the geodesic boundary at fixed volume is
$\delta R(c,n)=\langle L(c,n)\rangle_{S^2}-r f_B(c)-L(c,n)$.
A first-order geodesic length can be evaluated on the reference radial segment; path deflections first enter at higher order for fixed endpoints. The mean displacement satisfies the physical volume constraint including the conformal metric variation. As above, fixed $W_E$ and fixed $V$ give this same geometry at the retained order in four-derivative couplings for these data.

Evaluate the state part by averaging its entropy derivative on the unperturbed site sets centered at $c$. Evaluate the shape part by integrating the entropy increment of the site that crosses the cut, with the same center-cell prescription and with the directional displacement $\delta R(c,n)$ inside the integral. Translation invariance is used only to evaluate the *reference* entropy increment at the origin. In the displacement weight the center is mapped back into the original cell and the actual inhomogeneous profile is evaluated there. Thus the measured combination uses one cell average for both parts, unlike the preceding centered-state comparison. The calculation retains the prescribed physical site algebra and normalized canonical fractional traces. Center and angular quadratures are varied separately within two combined numerical settings.

At $r=0.67$ the sums of the state and shape derivatives, with the finer quadratures, are:

| Spatial spacing | Light clock | Heavy rank five |
|---:|---:|---:|
| 0.600 | -0.599132 | +0.124442 |
| 0.360 | -0.104221 | +1.201198 |
| 0.257 | +43.610937 | +2.990797 |

At $r=0.46$ the light results are approximately $0.346415$, $2.444661$, and $7.417648$. These are bare finite-lattice derivatives. They differ from the earlier experiment in both the initial state and the cut average, so the change cannot be attributed to either modification alone. There is still no controlled spatial-cutoff plateau. The run does not fit an $r^4$ coefficient.

### What is needed for the lattice gravitational subtraction

A same-lattice entropy subtraction requires an independent smooth-action match, including its response at second order in a metric perturbation. The spatial integral of the scalar curvature has zero first variation about a flat periodic slice. In a fixed proper-time band the second variation of a smooth determinant contains both a two-insertion term from $\delta D$ and a single insertion of $\delta^2D$. For example, taking $D_\epsilon=D_0+\epsilon V+\epsilon^2 Q$, changing $Q$ leaves every first-order replica insertion unchanged but changes the smooth determinant's second derivative by $\int_{s_1}^{s_2}ds\,\operatorname{Tr}(e^{-sD_0}\Delta Q)$. The numerical check uses the same type of spatial spectral lattice and a gradient-squared $Q$, and verifies that the change survives at both tested spacings while the first variation is unchanged. This is an identifiability test, not an added term in the proposed theory.

For the physical reduced light operator, this second insertion requires the metric dependence of the constrained Hessian to second order, including the corresponding measure. The cubic bulk reduction supplies the first insertion only. Assigning a lattice Newton counterterm from the first-order entropy or importing its value from the continuum proper-time comparison would bypass the required independent match. Thus the gravitational divergence subtraction in this spatial regulator and the continuum fixed-$W_E$ cancellation are not yet established.

### Quartic constraint elimination and the smooth action response

🟢 [Done] Computed the second background variation of the reduced scalar Hessian and its canonical measure at a fixed clock reading. Evaluated the smooth determinant response on the same spatial spectral lattice used in the preceding ball tests. Reproduce the calculation with [quartic_clock_reduction.py](experiments/quartic_clock_reduction.py) using NumPy and PyTorch.

Let $q=(\zeta,\dot\zeta)$ and $b=(\alpha,s_i)$ denote the scalar initial data and all four ADM auxiliaries. Write $S_k$ for the homogeneous degree-$k$ ADM action on the uniform-clock slice, $C=\partial_b^2 S_2$ on the mean-zero auxiliary space, and $b_1(q)$ for the linear constraint solution. With $g=P_{\ne0}\partial_b S_3(q,b_1)$ the second-order correction and quartic action are

$$
b_2=-C^{-1}g,\qquad
S_{4,\mathrm{red}}=S_4(q,b_1)-\tfrac12g^{\mathsf T}C^{-1}g .
$$

The latter follows from substituting $b_2$ into $g^{\mathsf T}b_2+\tfrac12 b_2^{\mathsf T}Cb_2$. Terms containing $b_3$ multiply the vanishing linear constraint. The implementation includes the transverse shift and the spatial connection. It checks both projected constraints and recovers the existing cubic Hessian. This calculation uses the frozen scalar diagonal block. The homogeneous constraint and scalar–tensor mixing remain open.

At background $q=\epsilon f$, the fluctuation Hessian has derivatives $H_1=S_{3,\mathrm{red}}''(f)$ and $H_2=2S_{4,\mathrm{red}}''(f)$, where primes denote fluctuation Hessians. The kinetic blocks $M_i$ give the canonical configuration weight $\mu\propto\sqrt{\det M}$ and

$$
(\log\mu)_2=\tfrac12\operatorname{Tr}(M_0^{-1}M_2-M_0^{-1}M_1M_0^{-1}M_1).
$$

The lattice log determinant verifies this expression. For $M_0=m_0I$, write $m_\epsilon=M_\epsilon/m_0$ and $O_\epsilon$ for the frozen Euclidean quadratic operator scaled by $m_0$. Normalizing on a common domain gives $D_\epsilon=m_\epsilon^{-1/2}O_\epsilon m_\epsilon^{-1/2}$ and

$$
D_2=O_2-\{m_1,O_1\}
+\{3m_1^2/4-m_2/2,O_0\}+\tfrac12m_1O_0m_1,
$$

where braces denote the anticommutator. The numerical smooth calculation uses the canonical frequencies of the full frozen kinetic, mixed and potential blocks. It integrates their heat trace per unit Euclidean time over $s\in[0.02,0.04]$, independently of the regional entropy. Amplitude derivatives agree with half-step estimates at relative tolerance $10^{-4}$.

| Spacing | Initial data | Second smooth derivative, cubic alone | Second smooth derivative through quartic |
|---:|---|---:|---:|
| 0.600 | Axial, zero velocity | 19846.38 | -22608.66 |
| 0.360 | Axial, zero velocity | -172592.67 | -287183.56 |
| 0.360 | Diagonal, zero velocity | -3888429.56 | -4394614.13 |
| 0.360 | Axial, zero linear extrinsic perturbation | -179772240.06 | -181607112.22 |

The last row uses $\dot f=\Delta f/(3H)$, so the first-order shift vanishes and $\delta K^i{}_j=0$. Its spatial metric agrees with the second row throughout the conformal path on the clock slice. The intrinsic benchmark $\partial_\epsilon^2\int\sqrt h\,{}^{(3)}R=4\int|\nabla f|^2$ is identical for both rows. Their smooth responses differ substantially. A single fit to this benchmark would conflate intrinsic curvature with lapse, evolution, and other operator dependence. At the finer spacing the smallest axial momentum has $qa=2\pi/5$. The fixed positive proper-time band gives a finite smooth response and leaves the ultraviolet divergence undetermined.

🟠 [Next] Match independent curvature and clock invariants on smooth time-dependent backgrounds at $qa\ll1$ using a controlled ultraviolet cutoff sequence and the complete constrained field content. Apply the independently matched counterterms to the common center average, with a verified ultraviolet initial state. Take the continuum limit at fixed generalized volume before extracting the small-ball coefficient. The divergence subtraction and continuum $r^4$ cancellation remain undetermined.

### Time-dependent ultraviolet control

🟢 [Done] Matched the curvature and independent potential insertions in a time-dependent Laplace-type control, using the same periodic box and spectral spatial derivative as the clock reduction. Reproduce the cutoff and spacing sweep with [time_dependent_uv_match.py](experiments/time_dependent_uv_match.py).

Use one real scalar of mass $m=2$, with independent multiplication source $X$, in the Euclidean metric $dt^2+e^{2z(t)}d\mathbf{x}^2$. This tests the minimal scalar part of an effective heavy-sector model. It omits the tensor connection, the dynamical clock and its constraints. For each spatial mode, conjugating by $e^{3z/2}$ gives the flat-measure operator

$$
D_k=-\partial_t^2+e^{-2z}k^2+m^2+X+\tfrac32 z''+\tfrac94(z')^2 .
$$

Set $z=\epsilon\cos\nu t$ and average over a period. The first insertion is $(-2k^2-\tfrac32\nu^2)\cos\nu t$. The averaged second insertion is $2k^2+\tfrac94\nu^2$. The two-insertion heat trace contains $\int_0^1 e^{-s u(1-u)\nu^2}du$, from the continuous time momentum Gaussian. Combining it with the single second insertion gives the coefficient of $\nu^2$ in the second variation of the trace per mode as the unperturbed trace times

$$
s\left[-\tfrac94+3(sk^2)-\tfrac13(sk^2)^2\right].
$$

The zero-frequency part is projected out by this derivative. The integrated curvature has second variation $6\nu^2$ per reference four-volume, since $\int\sqrt g R=6\int e^{3z}(z')^2$ after periodic integration by parts. This path measures the temporal curvature projection. Varying a constant $X$ at flat metric separately multiplies the heat trace by $-s$. The two independent source derivatives determine the benchmark action coefficients $c_R$ and $c_X$. The spatial regulator can break Euclidean rotation symmetry at finite spacing, so the temporal projection alone cannot identify every geometric operator.

At each fixed lower proper time $\sigma$, compute the action in the band $[\sigma,2\sigma]$. Refine the spatial grid before decreasing $\sigma$. On the $97^3$ lattice the results per scalar are:

| $\sigma$ | $\sigma c_R$ | $\sigma c_X$ |
|---:|---:|---:|
| 0.02000 | -0.000236218 | 0.001417306 |
| 0.00500 | -0.000256646 | 0.001539876 |
| 0.00125 | -0.000262035 | 0.001572209 |

The dimensionless coefficients approach $-1/(384\pi^2)$ and $1/(64\pi^2)$ in the small-$\sigma$ limit. They follow from the continuum heat trace insertion $R/6-X$ and $\int_\sigma^{2\sigma}s^{-2}ds=1/(2\sigma)$. At $\sigma=0.00125$ the $25^3$ result for $\sigma c_R$ is $-0.000223735$, which quantifies the error from moving the cutoff too close to the spatial resolution. [Continuum heat kernel reference](https://arxiv.org/abs/hep-th/0306138).

In the control calculation only, apply the independently determined $c_R$ to the continuum Gaussian cone area term in the same proper-time band. The latter gives $A\int_\sigma^{2\sigma}(ds/s^2)e^{-s m^2}/(48\pi)$, using the flat normal cone and two tangential dimensions. Adding $4\pi c_R A$ subtracts this term in the spatial continuum and large-box limits at fixed band. At fixed geometric volume the area change is $-(4\pi/30)r^4\delta{}^{(3)}R+O(r^6)$ for a geodesic ball in three spatial dimensions. The local remainder for a unit curvature variation at $\sigma=0.00125$ falls from $-0.16128$ to $+0.00016029$ and then below $10^{-12}$ in units of $r^4$ across the three grids. This comparison uses the continuum local cone expression at every spacing. It tests the sign and normalization of the local subtraction. The generalized volume at Einstein order with constant curvature coefficient is proportional to geometric volume.

🟠 [Next] Derive independent time-dependent curvature and clock vertices for the actual constrained light Hessian, including its second-order background dependence, and for the projected heavy tensor. Match the spatial and temporal curvature projections and the remaining clock invariants at fixed cutoff before taking the small-proper-time limit. The control coefficients cannot be applied to the coupled canonical ball entropy. The subtraction of its divergences and the finite $r^4$ coefficient at fixed full generalized volume remain open.

### Projected tensor ultraviolet matching and the reduced clock source rank

🟢 [Done] Matched the isolated connection term of the rank-five projected tensor on the spectral spatial regulator. Tested which curvature and clock perturbations can be varied independently after applying the implemented ADM constraints. Reproduce both calculations with [projected_uv_matching.py](experiments/projected_uv_matching.py).

For the heavy bundle, insert an independent infinitesimal connection $A_x=\epsilon J\cos(\nu y)$ at fixed base metric, with $y=t$ or $z$. This probes the spin-two representation of the projected connection before pulling it back to the clock and metric. The skew generator $J$ obtained from the tensor basis obeys $\mathrm{tr}(J^2)=-10$ for unit rotation. The perturbations of $-(\partial_x+A_x)^2$ are $-2ik_xJ\cos(\nu y)$ and $-2J^2\cos^2(\nu y)$ at first and second order. In the time probe, the two-insertion term contains the factor $\int_0^1 e^{-su(1-u)\nu^2}du$. In the spatial probe it is evaluated on the same spectral lattice, by shifting the $k_z$ mode by one box momentum and integrating the interpolated heat factors over $u$. In both cases the second insertion cancels from the difference with the zero-momentum heat response. With both index orders included, the integrated $\mathrm{tr}(\Omega_{\mu\nu}\Omega_{\mu\nu})$ has amplitude second derivative $2\nu^2\mathrm{tr}(J^2)$ per reference volume. The temporal coefficient is therefore

$$
c_{\Omega,t}(\sigma)
=-\frac{1}{12}\int_\sigma^{2\sigma}ds\,s^2\,
\frac{e^{-sm^2}}{\sqrt{4\pi s}\,L^3}\sum_k k_x^2 e^{-s|k|^2}.
$$

This is a Euclidean effective-action coefficient multiplying the trace over the bundle, with no extra rank factor. The temporal column uses the frequency slope and the spatial column uses a finite difference at $2\pi/L$. At $L=1.8$, $m=2$, and $N=97$ points per axis:

| Lower proper time $\sigma$ | Temporal connection coefficient | Spatial connection coefficient |
|---:|---:|---:|
| 0.02000 | -0.000162999 | -0.000157440 |
| 0.00500 | -0.000177693 | -0.000176143 |
| 0.00125 | -0.000181578 | -0.000181179 |

At the smallest cutoff the spatial and temporal results differ by about 0.22%. The temporal result agrees within 1% with the logarithmic shell coefficient $-\log(2)/(384\pi^2)$ from the continuum heat coefficient $\mathrm{tr}(\Omega^2)/12$. At the same cutoff the temporal value on $N=25$ is $-0.000161773$, showing the need to refine the lattice first. The probe fixes the connection coefficient independently of the regional entropy. Its first variation about the trivial connection has zero component trace on any component-blind cut, consistent with the existing canonical sewing check. Its local counterterm is quadratic in $\Omega$ about $\Omega=0$. Both derivatives therefore vanish separately for this insertion in the linear moving-ball test, including at order $r^4$. The result is specific to the connection and the reference with vanishing bundle curvature. [Heat-kernel coefficient conventions](https://arxiv.org/abs/hep-th/0306138).

For the clock, let $\alpha=\dot\zeta/H$ and $\psi=-\zeta/H+3a_{\mathrm{FLRW}}^2\Delta^{-1}\dot\zeta$ be the implemented lapse and shift. On the mean-zero modes at a fixed reading,

$$
\delta{}^{(3)}R=-4a_{\mathrm{FLRW}}^{-2}\Delta\zeta,\qquad
\delta K=-a_{\mathrm{FLRW}}^{-2}\Delta\psi,\qquad
\delta{}^{(3)}R+4H\delta K+12H^2\alpha=0.
$$

Here $K$ uses the convention $K=3H$ on the reference. In uniform-clock gauge the perturbation of $-g^{\mu\nu}\partial_\mu T\partial_\nu T$ is proportional to $\alpha$. The pointwise identity holds for arbitrary allowed linear initial data, including time-dependent profiles, because it follows from the constraint solution. The three displayed linear sources have rank two, and their six quadratic products have rank three on the tested grids $N=3,5,7$. Thus a fit to the quadratic products alone determines only three combinations. This rank statement concerns the products of first variations. A complete smooth action match would also have to include the nonlinear background completions of the invariants and their tadpoles.

🟠 [Next] Specify a pre-reduction smooth action match with independent lapse, metric and clock sources, or fix a basis modulo the constraints and derive the entropy and generalized volume in that same basis. Supply the corresponding time-dependent smooth operators and match the remaining background vertices, including the base metric part of the tensor and the full reduced clock measure. Apply those coefficients to the physical lattice cut and take the continuum limit at fixed generalized volume before taking the small-ball limit. The isolated connection result supplies no subtraction for the remaining clock and metric response, and the coupled $r^4$ cancellation remains open.

### Independent lapse and metric sources for the heavy Einstein term

🟢 [Done] Measured the off-shell lapse–metric cross response of the base-metric part of the projected tensor. Compared the resulting Einstein coefficient with the independently computed time-dependent metric response. Reproduce the comparison with [off_shell_tensor_curvature.py](experiments/off_shell_tensor_curvature.py).

Take the static Euclidean metric $ds^2=e^{2n}dt^2+e^{2z}d\mathbf{x}^2$ and the independent source profiles $n=\epsilon_n\cos(qx_3)$ and $z=\epsilon_z\cos(qx_3)$. Before solving any constraint the massive bundle has, in its base-metric block, the quadratic operator formed from the time weight $e^{3z-n}$ and the spatial gradient weight $e^{n+z}$, with configuration weight $e^{n+3z}$. Conjugate the quadratic matrix by multiplication by $e^{-(n+3z)/2}$ on both sides to use the flat spatial and temporal measure. Use the same periodic spectral derivative as in the preceding calculations. The connection has zero internal trace and starts at second order in the effective action with two background derivatives on each connection curvature term. The independent connection form factor is tracked in the preceding section.

For spatial momenta $k,k'$ related by a shift of one box mode, the first lapse and metric vertices, with the Fourier components of the cosine factored out, are

$$
V_n=-2\omega^2-\tfrac12|k'-k|^2,\qquad
V_z=k\cdot k'-\tfrac32(|k|^2+|k'|^2).
$$

The mixed insertion on the diagonal is $\frac54|k|^2+\frac34\langle |k'|^2\rangle-2\langle k\cdot k'\rangle$, where the average uses the two shifted modes. The heat trace uses both insertions and the continuous time Gaussian. Subtract the zero-momentum cross response with the same cosine mean square to remove the derivative-free volume term. On the periodic background, $\int\sqrt g R=\int e^n\sqrt h\,{}^{(3)}R$ up to a total derivative. Its mixed variation per reference four-volume is $2q^2$. Dividing the smooth response by this value estimates the Einstein coefficient at a finite spatial momentum. This estimate includes higher-derivative corrections at finite $\sigma q^2$.

| Lower proper time $\sigma$ | $\sigma c_R$, lapse–metric cross response | $\sigma c_R$, temporal metric response |
|---:|---:|---:|
| 0.02000 | -0.000257956 | -0.000236218 |
| 0.00500 | -0.000262994 | -0.000256646 |
| 0.00125 | -0.000263685 | -0.000262035 |

Values are per component on $N=97$ points per axis in the existing $L=1.8$ box. Multiply by five for the base-metric trace of the projected tensor. At the smallest cutoff the two estimates differ by 0.63%; $a\to0$ at fixed $\sigma$ precedes $\sigma\to0$. Together with the previous time-dependent calculation this matches the leading heavy Einstein term in two independent projections.

In this Einstein truncation the induced Euclidean term is $5c_R\int\sqrt g R$. The cone contributes $-20\pi c_R A$ to the entropy because the integrated curvature adds $4\pi(1-n_{\rm replica})A$. The opposite bulk counterterm thus gives $+20\pi c_R A$. The Einstein curvature derivative is a constant multiple of the metric antisymmetrizer, so the normalized generalized volume at this order is the ordinary volume. Thus the heavy Einstein subtraction cancels the local coefficient of $\delta A|_V=-(4\pi/30)r^4\delta{}^{(3)}R+O(r^6)$ in the continuum. This tests a specific local divergence using the continuum cone, with the coefficient matched from the smooth lattice. [Generalized volume and its reference-background assumptions](https://arxiv.org/abs/1612.04374).

An independent clock deformation $T=t+\chi$ at fixed flat metric tilts the projected spatial planes. For the specified Levi-Civita projected bundle the connection curvature takes the form $PRP+P(\nabla P\wedge\nabla P)P$ on the vector bundle, then acts in the spin-two representation. With $R=0$ and constant reference $P$, the first clock variation of that curvature is zero. The previously matched $\mathrm{tr}(\Omega^2)$ operator therefore has no quadratic pure-clock response along this path. This is a property of the isolated heavy connection on this reference. The kinetic operator and determinants of the dynamical light clock and gravity on a background with independent sources remain to be supplied.

🟠 [Next] Construct the gauge-fixed smooth clock and gravity Hessian before reduction, with the lapse and shift blocks and the corresponding gauge and measure factors on the same lattice. Match clock and higher-curvature couplings with independent source variations. Derive their boundary entropy and generalized volume with the same action and sewing, then subtract the remaining divergences from the canonical lattice ball calculation. The heavy Einstein result does not determine the finite coupled $r^4$ coefficient.

### Canonical gauge fixing before the homogeneous constraint reduction

🟢 [Done] Fixed the linear ADM gauge on the clock FLRW reference, derived the canonical determinant cancellation for nonzero modes, and checked the unreduced scalar lapse–shift Hessian against the physical kinetic block on three grids. Reproduce the check with [canonical_clock_gauge_measure.py](experiments/canonical_clock_gauge_measure.py).

Start from the Einstein action with a canonically normalized massless clock. Use the ADM phase-space Liouville measure with lapse and shift integrated as multipliers of the Hamiltonian and momentum constraints $\mathcal C_\mu$. At linear order on the homogeneous solution impose $\chi=\delta T=0$ and $G_i=\partial^j\gamma_{ij}=0$, where $\gamma_{ij}$ is the trace-free spatial metric fluctuation divided by the square of the background scale factor. The linear gauge map is block diagonal,

$$
\delta\chi=\dot{\bar T}\,\xi^0,\qquad
\delta G_i=\Delta \xi_i+\tfrac13\partial_i\partial_j\xi_j .
$$

The time diffeomorphism changes only the trace of the homogeneous spatial metric. Use the same odd periodic spatial spectral lattice as the reduced computation, and project out the spatial zero mode as in that computation. The ghost action is $\bar c_\mu M^\mu{}_\nu c^\nu$ with $M=\{G^\mu,\mathcal C_\nu\}$ in an equivalent orientation convention. In this basis it is instantaneous in time. The absolute determinant on each nonzero real Fourier mode is $|\dot{\bar T}|\, (4/3)|k|^6$, from the temporal eigenvalue and the two transverse and one longitudinal spatial eigenvalues. This determinant and the delta-function Jacobian for removing the gauge orbit coordinate cancel mode by mode.

The equivalent phase-space argument uses linear canonical coordinates with the gauge conditions as gauge coordinates. At vanishing gauge coordinates the linearized constraints are affine in the conjugate gauge momenta with coefficient $M$. Integrating the lapse and shift first gives $\delta(\mathcal C_\mu)$. Integrating the gauge momenta then gives $1/|\det M|$, cancelling the ghost determinant in these coordinates and leaving the physical Liouville measure. Gaussian integration over the physical momenta produces the configuration weight $\sqrt{\det M_{\rm kin}}$, where $M_{\rm kin}$ is the physical kinetic matrix. This argument uses the normalized canonical multiplier prescription. A flat configuration-space integral over lapse and shift after integrating the unreduced momenta has a different apparent measure. Its auxiliary Gaussian determinant alone is neither the canonical measure nor the inverse ghost determinant.

The numerical check starts from the unreduced projected ADM scalar action, includes the transverse shift, and verifies that the Schur complement of all four auxiliary blocks has $M_{\rm kin}=12a_{\rm lattice}^3 I$ at $a_{\rm FLRW}=1$ in the action units used in the quartic calculation. This holds to the stated tolerance for $26$, $124$, and $342$ nonzero real spatial modes. On the $5^3$ grid, for example, the log absolute ghost factor is $+1584.368748$, while the separate log absolute auxiliary Gaussian weight in cell units is $-794.570166$. The latter uses the absolute determinant and is only diagnostic for the indefinite Lorentzian auxiliary block. For the homogeneous reference the two transverse traceless graviton polarizations decouple from these constraints at quadratic order. Their canonical measure follows by integrating their physical momenta in the same way. [Uniform-clock scalar and tensor quadratic actions](https://arxiv.org/abs/astro-ph/0210603).

The independent curved backgrounds required for coupling matching are off shell. The derivative of the gauge identity $S_{,i}R^i{}_\alpha=0$ gives

$$
S_{,ij} R^j{}_\alpha=-S_{,j}\partial_iR^j{}_\alpha
$$

in the continuum, where $R^i{}_\alpha$ is a gauge generator. Thus the Hessian on a generic independently sourced background has source-dependent entries along the reference gauge directions. The homogeneous determinant identities alone cannot justify dropping these entries or fitting the curved counterterms from only the reduced physical kinetic matrix. On the spectral lattice the homogeneous linear calculation is exact for the specified mode projection. A nonlinear realization of the gauge identity requires additional checks, since products of fields need not satisfy the continuum Leibniz rule on the finite grid.

🟠 [Next] Specify an off-shell source and gauge prescription and verify its lattice Ward identity, including the source-dependent terms. Construct the time-dependent background Hessian together with the accompanying lapse, shift, and ghost contributions, including a prescription for the homogeneous mode. Determine the remaining smooth curvature and clock counterterms before any ball fit. The homogeneous gauge check supplies no new curvature subtraction or generalized-volume correction. The continuum coefficient of the fully subtracted fixed-generalized-volume ball remains undetermined.

### Off-shell Ward identity with independent lapse, shift, metric and clock profiles

🟢 [Done] Tested the classical off-shell Ward identity and the gauge-fixing insertion on a time-dependent Einstein–clock sector with a common spectral derivative in space and time. The test exposed a substantial defect at momenta close to the lattice cutoff. Reproduce it with [off_shell_clock_ward.py](experiments/off_shell_clock_ward.py).

Use a periodic two-coordinate sector of the four-dimensional theory, $ds^2=g_{ab}(t,x)dx^a dx^b+e^{2w(t,x)}(dy^2+dz^2)$, with $T=t+\chi(t,x)$ and periodic $dT$. Parameterize the Lorentzian base by independent lapse, spatial metric and shift, and impose no background equation. In this sector the Einstein density after integration by parts is $\sqrt{-g_2}e^{2w}(R_2+2|\nabla w|^2)$, and the clock density is $-\sqrt{-g_2}e^{2w}|\nabla T|^2/2$. Take the fluctuation Hessian on symmetric metric variations, retaining the metric entries occupied by the lapse and shift. The fields and their Lie derivatives use collocation products and the preceding periodic spectral spatial symbol. This is a symmetry-restricted Lorentzian Hessian test per transverse area and reference base volume, with spectral time discretization for the Ward test.

For a prescribed diffeomorphism vector let $R$ denote the corresponding field variation and $J=S_{,\phi}$ the off-shell tadpole. Automatic differentiation independently forms $H R$ and $(\partial R)^{\mathsf T}J$. Their sum is the differentiated classical Ward defect. A fixed external source in the tangent expansion may cancel the linear term, but then its gauge variation must still be tracked. To test the gauge-fixed Hessian in the two retained directions, use $Fh=(\delta T,\partial_x\delta g_{xx})$. The ghost operator is $M=FR$ and the quadratic gauge term is $\|Fh\|^2/2$ in the coordinate norm of this test. The code checks $(H+F^{\mathsf T}F)R-HR=F^{\mathsf T}M$ by differentiating the gauge-fixed action and independently applying the ghost operator. This test does not invert the ghost operator or assign a determinant to residual gauge directions.

For a fixed smooth low-frequency background and gauge vector the full relative norm $\|HR+(\partial R)^{\mathsf T}J\|/(\|HR\|+\|(\partial R)^{\mathsf T}J\|)$ is:

| Points per retained coordinate | Einstein term | Clock term |
|---:|---:|---:|
| 9 | 0.319 | 0.113 |
| 17 | $3.95\times10^{-3}$ | $2.08\times10^{-4}$ |
| 33 | $7.55\times10^{-9}$ | $6.74\times10^{-11}$ |
| 65 | $1.27\times10^{-12}$ | $2.75\times10^{-13}$ |

For fixed low output momenta the residual is already at roundoff on the $33$-point grid. Omitting the source term leaves a relative residual of about $0.5$ with the same normalization. On the $65$-point grid, increasing the spatial harmonic from 1 to 15 also moves a clock harmonic to 30, near the spectral edge. The full residual increases to $0.291$ and $0.829$ respectively. The continuum Ward identity for these smooth functions and the discrete gauge-fixing algebra are distinct from a Ward identity uniform across the loop momenta of the collocation regulator.

🟠 [Next] Extend the source and gauge prescription to all four dimensions with the complete metric and ghost sectors and a treatment of residual gauge modes. For smooth-action matching either control the regulator terms in the Ward identity or verify convergence of the gauge and ghost traces with the proper-time band held fixed during spatial refinement. Only then decrease the proper-time cutoff and determine the remaining local coefficients. An off-shell gauge-fixed determinant also requires a specified source or field parametrization convention before comparing local coefficients. This restricted check yields no new divergence subtraction or generalized-volume correction, and the fully subtracted $r^4$ coefficient remains open. [Background field and gauge-fixing dependence](https://arxiv.org/abs/1805.02149).

### Four-dimensional de Donder operators and flat heat-trace calibration

🟢 [Done] Specified the continuum background Hessian in all four dimensions and verified the complete component count, zero-mode prescription, Ward algebra, and leading volume divergence on a flat four-torus. Reproduce the lattice calibration with [four_dimensional_gauge_heat.py](experiments/four_dimensional_gauge_heat.py).

For the Euclidean Einstein–clock action $S=\int\sqrt g\,(-A R + X/2)$, with $X=T_\mu T^\mu$ and $T_\mu=\partial_\mu T$, use a linear background split $(h_{\mu\nu},\chi)=(\delta g_{\mu\nu},\delta T)$. A differential construction of the bare Hessian is to vary the two density gradients at fixed coordinate volume,

$$
\sqrt g \left[A G^{\mu\nu}+\tfrac14g^{\mu\nu}X-\tfrac12 T^\mu T^\nu\right],
\qquad -\sqrt g\,\nabla^2 T .
$$

In this variation use $\delta\sqrt g=\sqrt g\,h/2$, $\delta T^\mu=\nabla^\mu\chi-h^{\mu\nu}T_\nu$ and $\delta R_{\mu\nu}=\nabla_\rho\delta\Gamma^\rho_{\mu\nu}-\nabla_\nu\delta\Gamma^\rho_{\mu\rho}$, where $\delta\Gamma^\rho_{\mu\nu}=(\nabla_\mu h_\nu{}^\rho+\nabla_\nu h_\mu{}^\rho-\nabla^\rho h_{\mu\nu})/2$. Mixed derivatives and terms multiplying off-shell density gradients are retained by varying the whole density. The de Donder map is $F_\mu=\nabla^\nu h_{\mu\nu}-\nabla_\mu h/2$ and the ghost in the positive principal-symbol convention is $-\nabla^2\delta_\mu{}^\nu-R_\mu{}^\nu$. This gauge acts on the full metric, including its lapse and shift components. These differential expressions specify a continuum starting point. The implemented determinant test below uses only the flat specialization, where the contour and treatment of zero modes are explicit. [Covariant metric–scalar quantization](https://www.numdam.org/item/?id=AIHPA_1974__20_1_69_0).

On a flat Euclidean torus with constant reference $T$, the clock fluctuation is a real free massless scalar and is decoupled from the graviton. In normalized metric units, omitting the Fourier factors of $i$ in $F$ and the linear orbit $R_{\rm gauge}$, the bare and fixed metric symbols obey

$$
H_{\rm bare}=k^2P-2F^\dagger F,\qquad
H_{\rm fixed}=k^2P,\qquad
F R_{\rm gauge}=k^2 I_4,\qquad H_{\rm bare}R_{\rm gauge}=0 ,
$$

where $P$ is the trace-reversal involution. The check constructs all ten symmetric metric components and tests the identities on 625 Fourier momenta, including the zero mode. The constant vector ghosts represent the residual translations and are removed with their gauge-group volume. Constant metric modes are fixed torus moduli, and the constant scalar is fixed by shift symmetry. These last two omissions are separate infrared prescriptions. The metric trace has one negative direction in the fixed Euclidean Hessian. Rotate that direction to define the magnitude of the Gaussian determinant. The calculation tracks its absolute heat action, with no assignment of a background-dependent contour phase. A constant reference clock does not define a relational time slice.

Discretize all four directions with the odd periodic spectral derivative, including time for this calibration. The primed heat trace per four-volume entering $-\tfrac12\int ds/s$ is

$$
\frac{10+1-2(4)}{L^4}\sum_{k\ne0}e^{-s k^2}.
$$

The factor of two is the complex Grassmann ghost weight relative to a real boson. For $L=1.8$ and band $[\sigma,2\sigma]$, the $65^4$ and $129^4$ traces agree at the tested quadrature nodes to relative tolerance $2\times10^{-6}$ for each of the three bands. At $\sigma=0.00125$ the scaled actions $\sigma^2\Gamma_{\rm band}/L^4$ for $N=17,33,65,129$ are $-0.002437064$, $-0.003541289$, $-0.00356191808$, and $-0.00356191811$. In the small-$\sigma$ limit the independently calibrated bulk coefficient satisfies

$$
\lim_{\sigma\to0}\sigma^2 \frac{\Gamma_{\rm band}}{L^4}
=-\frac{9}{256\pi^2}.
$$

This follows from the continuum heat density $3/(4\pi s)^2$. Removing the constant modes shifts the unscaled action density by $3\log 2/(2L^4)$ and leaves the ultraviolet coefficient invariant. The volume divergence has no direct conical entropy in the regular replica limit because its extensive part is proportional to the replica number. It must still be absorbed in the cosmological coupling when imposing the background field equations. It supplies no direct $r^4$ entropy subtraction.

🟠 [Next] Implement the full coupled Hessian on independent curved, varying-clock sources and define the Euclidean contour and zero-mode treatment there. Extend the fixed-band Ward and trace convergence tests to those sources. The flat run cannot probe curvature or clock-gradient counterterms, and it does not define the moving clock ball. The remaining divergence subtraction, corrected generalized volume, and finite $r^4$ coefficient of the coupled model remain open.

### Independent clock-gradient insertion in the full flat metric Hessian

🟢 [Done] Matched the quadratic clock-gradient divergence of the Euclidean clock–gravity determinant on the flat spectral four-torus. The full metric–clock mixing and all ten metric components are retained. Reproduce the Ward and heat-trace checks with [clock_gradient_heat.py](experiments/clock_gradient_heat.py).

Use $S=\int\sqrt g\,(-A R+X/2)$ in the dimensionless action units $A=1$, with $X=g^{\mu\nu}\partial_\mu T\partial_\nu T$. Set the reference clock one-form to $v\,dt$ at fixed flat metric. This is a prescribed winding background with periodic fluctuations. It isolates the $X$ insertion at $R=0$ and is off shell for the metric. Its metric tadpole is $J^{ab}=v^2(\delta^{ab}/4-t^at^b/2)$, with $t$ the unit time covector. The de Donder gauge fixing depends only on the metric fluctuation. Its flat vector ghost determinant is independent of $v$ and cancels in the derivative with respect to $X$. Use the same constant-mode projection and perturbative conformal contour as in the flat calibration.

For an orthonormal basis of symmetric matrices $h_a$, define $\tau_a=\mathrm{tr}(h_a)$, $\ell_a=t^{\mathsf T}h_a t$, and $u_a=h_at$. The contribution of the clock action to the metric block at order $v^2$ is

$$
B_{ab}=\tfrac18\tau_a\tau_b-\tfrac14\delta_{ab}
-\tfrac14(\tau_a\ell_b+\tau_b\ell_a)+u_a\cdot u_b.
$$

The metric–clock block at momentum $k$ is $iv b_a(k)$ with $b_a(k)=k\cdot(\tau_a t/2-u_a)$. The scalar block is $k^2$. The code tests the off-shell Ward identity on three nonzero four-momenta and all four gauge directions. With orbit $(i(k_\mu\xi_\nu+k_\nu\xi_\mu),\,v\,t\cdot\xi)$, the bare Hessian acting on the orbit cancels the contraction of $J$ with the Lie derivative of the metric fluctuation. The scalar image vanishes separately. The pure gravitational and gauge-fixing parts obey the flat identities tested in the preceding section. This calculation uses a constant one-form, so the spectral derivatives in the Hessian and the tested Ward identity act mode by mode.

Upon normalizing the metric Gaussian to the flat principal symbol, the congruence matrix obeys $CC^{\mathsf T}=2P$, where $P$ is trace reversal. The single-insertion weight is $\mathrm{tr}(2PB)=0$. The two-insertion weight summed over the four momentum directions is $8$. Cubic symmetry makes their contributions equal after the momentum sum. Expand the heat trace to order $v^2$ around the common flat symbol. The surviving weight is $s^2 k^2 e^{-sk^2}$ after the lattice momentum sum, and the one-loop action uses $-\tfrac12\int ds/s$ as before. In particular, keeping the diagonal metric vertex alone would miss the divergence.

At fixed band $[\sigma,2\sigma]$ and box $L=1.8$, the $65^4$ and $129^4$ differentiated traces agree within relative tolerance $2\times10^{-6}$ at all tested quadrature nodes. At $\sigma=0.00125$, the scaled action coefficient $\sigma c_X$ on $N=17,33,65,129$ is $-0.001493325$, $-0.003109179$, $-0.003166287$, and $-0.003166287$. Integrating the continuum moment $\int d^4k\, k^2e^{-sk^2}/(2\pi)^4=2(4\pi s)^{-2}/s$ gives

$$
\lim_{\sigma\to0}\sigma c_X=-\frac{1}{32\pi^2}.
$$

This is a power-divergent coefficient in the chosen proper-time regulator, field split and off-shell gauge, per unit four-volume and in $A=1$ units. The clock-dependent part has no constant-mode contribution at this order. The matching was done from the smooth determinant without a ball fit. [Context for the covariant metric–scalar Hessian](https://www.numdam.org/item/?id=AIHPA_1974__20_1_69_0).

The counterterm $-c_X\int\sqrt g\,X$ renormalizes the clock kinetic coupling. For smooth clock sewing it has no explicit curvature derivative and no direct conical entropy term. In the Einstein truncation it does not change the curvature-derived generalized volume. It does change the clock stress tensor used in the constraint and can affect the entropy balance through the state and background solution. A zero direct surface term therefore leaves the finite coupled $r^4$ test open.

🟠 [Next] Implement the curvature-only and simultaneous curvature–clock backgrounds for the dynamical graviton, clock and ghost determinant, and verify fixed-band Ward and trace convergence there. Match the curvature and mixed counterterms, derive their geometric and state contributions from the same action, and take the continuum limit of the subtracted canonical ball at fixed generalized volume before extracting $r^4$.

### Four-dimensional curved Einstein–clock Ward test

🟢 [Done] Implemented matrix-free applications of the metric–clock Hessian and the de Donder ghost on time-dependent curved four-dimensional backgrounds, with and without an independent clock gradient. Reproduce the grid sequence with [curved_clock_ward_4d.py](experiments/curved_clock_ward_4d.py).

Use an odd periodic spectral grid in all four coordinates. Form the Euclidean action $-R+X/2$ with $X=g^{\mu\nu}T_\mu T_\nu$ using the periodic first-derivative Einstein density. The metric is unconstrained in the fluctuation Hessian, with the ten symmetric variations represented by a symmetrized array. The background is $g=e^{2w}\delta$ with $w=0.08\cos(2\pi(t+x)/L)+0.025\cos(2\pi(y-z)/L)$. The clock is $T=v[t+0.015\sin(2\pi(t-x+y)/L)]$ with winding in $t$. The values $v=0$ and $v=0.35$ give the curvature-only and combined paths at identical metric. The winding derivative is supplied analytically and the fluctuation $\delta T$ is periodic.

Differentiate the same action density for the Hessian and the off-shell tadpole. Apply the discrete vector variation $R_\xi=(\mathcal L_\xi g,\xi\cdot dT)$ and independently form the differentiated tadpole term $(\partial R_\xi)^{\mathsf T} S_{,\phi}$. Construct $F_\mu=\nabla^\nu h_{\nu\mu}-\nabla_\mu h/2$ at fixed background and the positive-symbol ghost application $M=-F R$. With adjoint taken using the background vector norm, automatic differentiation verifies $(H_{\rm fixed}-H)R=-F^\dagger M$ to relative tolerance $10^{-10}$. The full classical Ward residual $\|HR+(\partial R)^{\mathsf T}S_{,\phi}\|/(\|HR\|+\|(\partial R)^{\mathsf T}S_{,\phi}\|)$ for the tested smooth vector is:

| Points per axis | Curvature only | Curvature with clock gradient |
|---:|---:|---:|
| 5 | 0.142332 | 0.142238 |
| 7 | 0.0113223 | 0.0113141 |
| 9 | 0.000508360 | 0.000507991 |
| 11 | 0.0000153655 | 0.0000153543 |

These are Hessian and ghost applications before contour rotation or projection of residual gauge modes on the curved background. Their convergence is for the selected smooth gauge vector. The fixed-band heat-trace convergence has yet to be checked.

For a future independent fit of the two curvature–clock invariants $RX$ and $R_{\mu\nu}T^\mu T^\nu$, take $T=vt$ and use separate conformal waves $w=\epsilon\cos(qt)$ and $w=\epsilon\cos(qx)$. After periodic integration by parts, their integrated densities reduce to $-6v^2\int|\partial w|^2$ and $2v^2\int[(\partial_t w)^2-|\partial w|^2]$. The first responds equally to the two probes, while the second responds only to the spatial probe. These two columns are linearly independent at order $v^2\epsilon^2$. The clock Hessian invariant $(\nabla^2 T)^2$ also has to be included or eliminated in a specified basis. Its integrated leading response is $4v^2\int(\partial_t w)^2$, making these two probes insufficient for all three invariants. Independent clock waves at fixed flat metric provide a third direction, with zero curvature entries and nonzero $(\nabla^2 T)^2$. Likewise, separate pure metric profiles beyond conformal waves are required to distinguish curvature-squared terms that coincide or are related by total derivatives on the conformal family.

🟠 [Next] Specify the conformal contour, kinetic normalization and residual-mode prescription for this curved Hessian, then check the weighted metric–clock and ghost heat traces on the same bands through spatial and temporal refinement. Use the independent probes to isolate the curvature and mixed coefficients, and derive the boundary and generalized-volume terms from the resulting action prior to the canonical sphere test. The smooth Ward convergence does not determine those coefficients or the subtracted finite $r^4$ response. [Reference for the generalized-volume identity and its assumptions](https://arxiv.org/abs/1612.04374).

### Curved heat trace with conformal rotation and projected low modes

🟢 [Done] Defined and checked a perturbative curved-space Gaussian contour and a low-mode prescription. Evaluated the metric–clock and ghost heat traces at fixed positive proper time on a static conformal family with and without a clock gradient. Reproduce the calculations with [curved_clock_heat_blocks.py](experiments/curved_clock_heat_blocks.py).

Use $g=e^{2w(x)}\delta$, $w=0.015\cos(2\pi x/L)$, $T=vt$, $v=0$ or $0.1$, and $L=1.8$. The action, gauge term, and ghost application come from the four-dimensional lattice Hessian in the previous section. The background is constant along the other three coordinates. Resolve every retained transverse momentum by a real sine–cosine pair and diagonalize the small remaining $x$-dependent blocks. One auxiliary phase grid with three points suffices for evaluating the quadratic form on this pair: the background is phase independent and all terms in the quadratic form have at most two phase factors. Reflections and interchange of the two transverse spatial momenta reduce the number of distinct blocks without dropping their multiplicities.

Use the background norms for symmetric metric tensors, scalars, and contravariant ghosts. For the conformal background, metric norm half-density factors cancel in covariant metric components, the scalar fluctuation is $e^{-2w}$ times its normalized component, and the ghost vector is $e^{-3w}$ times its normalized component. Multiply the metric components by $\sqrt2$ for the Einstein kinetic normalization in action units $A=1$. Then rotate the normalized unit trace direction $\delta_{\mu\nu}/2$ by $i$. The quadratic Hessian transforms by complex congruence, not by Hermitian conjugation. In the tested blocks its rotated real part is strictly positive, including with metric–clock mixing, and the heat traces are real to numerical precision. The phase of the Gaussian is fixed by continuation from the flat prescription. This check is specific to the weak backgrounds tested. [Euclidean conformal rotation](https://www.sciencedirect.com/science/article/pii/055032137890161X).

At zero transverse momentum remove the normalized profiles of the three constant coordinate vectors along Killing directions, with the companion scalar shift when the translation changes the winding clock by a constant. The code also projects out the constant coordinate vector in the $x$ direction as a continuation of the flat infrared convention. That fourth profile is fixed by prescription on this curved family and is not identified as an exact Killing zero mode. In the bosonic block fix the mean values of the normalized fields, continuing the flat moduli and scalar infrared prescription. The finite torus traces depend on this choice. The flat calibration on several blocks reproduces $11$ boson and $4$ complex ghost channels before the one-loop weighting $K_{\rm boson}-2K_{\rm ghost}$.

For the zero and first transverse momentum blocks and samples $s=0.025,0.0375,0.05$, refinement from $N_x=13$ to $17$ agrees at relative tolerance $2\times10^{-5}$ for both traces. Separately sum the full retained transverse box with mode integers between $-3$ and $3$ in each direction. Across $s=0.07,0.085,0.10$, refinement from $N_x=9$ to $13$ changes the traces by about $2\times10^{-7}$ for the curvature-only background. Including the last transverse shell changes the traces by at most about $1.6\times10^{-3}$. At $s=0.085$ the curvature-only traces are $90.361080122$ for metric plus clock and $32.879605218$ for the ghost. The analogous clock-gradient sequence is tested with the same tolerances. The two resolution checks address different grid directions. The shell change is a measured sensitivity and is not an error bound on an extrapolation.

🟠 [Next] Tighten transverse tail control as the proper-time cutoff is reduced. Use all independent background profiles from the preceding section, including temporal curvature and a clock wave at flat metric, and extrapolate the response derivatives before fitting the local coefficients. Fixed-band trace agreement for this one spatial profile leaves the ultraviolet curvature and mixed coefficients undetermined. The full generalized volume and the subtracted fixed-volume $r^4$ result remain open.

### Temporal curvature and flat clock wave

🟢 [Done] Added the temporal conformal and flat clock-wave probes under the same spectral and conformal-contour prescriptions. Run [clock_wave_uv.py](experiments/clock_wave_uv.py).

In the curved Fourier blocks move the winding direction onto the coordinate along which the metric varies. Relabeling that coordinate as Euclidean time gives the temporal curvature profile. With zero winding, this is a permutation of the spatial curvature probe. At nonzero winding the two profiles differ. Compare 9 and 13 points along the inhomogeneous direction and compare transverse mode bounds 2 and 3 at fixed samples $s=0.07,0.085,0.10$. In the temporal probe the maximum relative changes are $2.002×10^{-7}$ under longitudinal refinement and $1.593×10^{-3}$ from the last transverse shell. These measure finite-time trace resolution.

For the independent clock probe use a flat metric and a periodic clock-gradient wave of external momentum $q$. At quadratic order in the wave amplitude the diagonal metric insertion has zero rotated trace, and the ghost is independent of the clock. The norm of the metric–clock vertex in the rotated normalization is the scalar momentum squared times the gradient amplitude squared. Subtract the homogeneous clock-gradient response with the same integrated $X$. The continuum two-insertion momentum integral, divided by the unperturbed heat density, has form factor

$$
\int_0^1du\, e^{-s u(1-u)q^2}\left(\frac{2}{s}+u^2q^2\right).
$$

The $q^2$ coefficient is $\int_0^1[u^2-2u(1-u)]du=0$. Consequently the logarithmic shell coefficient of the flat integrated $(\Box T)^2$ term is zero in this field split and gauge. This statement treats integrated clock Hessian squared and integrated $(\Box T)^2$ as the same flat operator; curvature lifts that equivalence.

The numerical check sums the exact spectral weights with both internal global zero modes excluded when applicable. After dividing by the integrated $(\Box T)^2$, the finite shell estimates on the $129$-point grid are $3.60119\times10^{-5}$, $4.87756\times10^{-6}$ and $9.11458\times10^{-7}$ at lower proper times $0.02000$, $0.00500$ and $0.00125$. The $65$- and $129$-point sums agree within the specified fixed-band tolerance. At the smallest cutoff the $17$-point estimate is $-2.02415\times10^{-4}$. The nonzero finite-shell response includes higher-momentum and finite-box contributions.

🟠 [Next] Resolve the amplitude derivatives of the temporal and spatial curved traces, including transverse refinement at each lowered band and subtraction of lower-dimensional terms. Use a nonconformal metric probe for pure curvature-squared operators. The flat clock wave fixes one coefficient but leaves $RX$ and $R_{\mu\nu}T^\mu T^\nu$ unmeasured. Their boundary and generalized-volume contributions and the subtracted finite $r^4$ coefficient remain open.

### Mixed heat-response resolution and nonconformal curvature probe

🟢 [Done] Evaluated finite-amplitude mixed heat differences for temporal and spatial curvature, tested their cutoff sensitivity, and implemented a nonconformal shear probe. Reproduce with [mixed_curvature_response.py](experiments/mixed_curvature_response.py).

For metric amplitude $b$ and clock winding $v$, form $K(b,v)-K(b,0)-f_b[K(0,v)-K(0,0)]$, where $f_b=\langle e^{2b\cos(qx)}\rangle$ is the ratio of integrated $X$ at fixed winding. The ghost cancels within each clock difference. Integrate the result over $[\sigma,2\sigma]$ and divide by $b^2v^2 L^4$. Denote the resulting responses by $D_t$ and $D_x$, for curvature parallel and orthogonal to the winding. The independent geometric responses of $RX$ and $R_{\mu\nu}T^\mu T^\nu$ give the projections $-D_t/(3q^2)$ and $(D_t-D_x)/q^2$, respectively. These are finite-shell estimates, with finite amplitudes and higher derivatives still present. The flat clock-wave logarithm determined in the previous section is zero in the chosen operator basis.

At $b=0.025$, $v=0.3$, the estimates are:

| Lower proper time | Longitudinal points | Transverse integer bound | $RX$ projection | Ricci–clock projection |
|---:|---:|---:|---:|---:|
| 0.0700 | 9 | 2 | 0.00117027 | -0.00036292 |
| 0.0700 | 9 | 3 | 0.00128573 | -0.00039320 |
| 0.0700 | 13 | 3 | 0.00128511 | -0.00039337 |
| 0.0350 | 13 | 2 | -0.00108493 | -0.00030360 |
| 0.0350 | 13 | 3 | 0.00081937 | -0.00063305 |
| 0.0175 | 9 | 3 | -0.00157493 | 0.00027104 |
| 0.0175 | 13 | 3 | -0.00346501 | -0.00016067 |

Halving $b$ at the coarse transverse bound moves the Ricci–clock projection at $\sigma=0.035$ from $-0.00027877$ to $+0.00061883$. Thus even the finite-amplitude extrapolation is unresolved at that resolution. At the lower bands the lattice changes are of the same order as the projected coefficients or reverse their sign. The trace convergence tested at larger positive proper times does not carry over to these differences. No row is used as a counterterm.

For a nonconformal probe take $g=\mathrm{diag}(1,1,e^{2w},e^{-2w})$ with $w=b\cos(qx)$, where $x$ is the second coordinate. The metric, scalar and ghost normalization uses the diagonal background frame and volume density. The same constant coordinate ghost profiles are removed using their frame-weighted representations. In the zero transverse sector the $13$- and $17$-point traces agree to relative tolerance $2\times10^{-5}$ at $s=0.035,0.07,0.14$. At $s=0.07$ the traces are $10.10901861$ for metric plus clock and $3.67529200$ for the ghost. On the torus, modulo the Euler term, the conformal and shear rows for integrated $(R^2,R_{\mu\nu}R^{\mu\nu})/(b^2q^4L^4)$ are $(18,6)$ and $(0,1)$ at quadratic order. The two probes therefore separate the invariants geometrically. The summed shear heat derivative needed to fit their coefficients is still open.

For the candidate Lorentzian local action $A R+\lambda RX+\beta R_{\mu\nu}T^\mu T^\nu$, use the curvature-derivative Wald entropy and the curvature-derivative volume functional with Einstein reference normalization $E_0=A/2$. For a clock-aligned slice and a perturbative comparison about the Einstein reference, writing $c=\lambda+\beta/2$, the mixed terms add $4\pi c\int_{\partial B} X\,dA$ to the entropy and $3c/(2A)\int_B X\,dV$ to the volume functional. This follows because the Ricci coupling $\beta T^\mu T^\nu$ contributes half its normal-plane trace to the Wald area coefficient, and contributes $3\beta X/4$ to $E^{abcd}u_a h_{bc}u_d$ in four dimensions. This is the curvature-derivative part, with no replica-dependent boundary completion assigned. [Generalized-volume prescription and reference assumptions](https://arxiv.org/html/1612.04374).

Holding this volume functional fixed for a variation of $X$ on a reference flat ball gives the local entropy response $4\pi c\,4\pi r^2(\langle\delta X\rangle_{\partial B}-\langle\delta X\rangle_B)$ at first order in the mixed couplings. For a smooth $\delta X$ this is $(16\pi^2/15)c\,r^4\Delta\delta X(0)+O(r^6)$. Thus the boundary and volume terms alone cancel a constant response but can leave a derivative response of precisely the requested order. This conditional local expression has no state or constraint response included.

🟠 [Next] Evaluate amplitude insertions directly or extrapolate both amplitudes after resolving the transverse and longitudinal tails of the mixed difference at each band. Fit the pure curvature coefficients with the summed conformal and shear derivatives. Until those coefficients and the matching canonical state and constraint responses are fixed, the subtracted coupled $r^4$ cancellation remains undetermined.

### Direct lattice heat-trace derivatives

🟢 [Done] Implemented direct second curvature derivatives and direct fourth mixed curvature–clock derivatives of the regulated heat traces. Reproduce with [direct_curvature_insertion.py](experiments/direct_curvature_insertion.py) using NumPy, PyTorch and SciPy.

The differentiated operators include the background normalization, conformal rotation, and ghost projection. The zero-sector ghost basis uses an explicit differentiable Householder map onto the orthogonal complement of the removed background profile. Its projector is the same as in the finite-amplitude calculation. For the curvature derivative, differentiate the operator to obtain $D_1$ and $D_2$. For each reference eigenvalue pair, the two-insertion term uses the divided difference of the exponent:

$$
K_{bb}
=-s\,\mathrm{Tr}(e^{-sD_0}D_2)
+s^2\sum_{ij}\frac{e^{-s\lambda_j}-e^{-s\lambda_i}}{s(\lambda_i-\lambda_j)}
(D_1)_{ij}(D_1)_{ji}.
$$

The coincidence limit is $e^{-s\lambda_i}$. In particular the product is not a squared modulus after the complex contour rotation. The implementation checks both curvature probes against centered differences on the same grid and keeps the differentiation result independent of the finite-difference step.

For $K_{bbvv}$ the boson operator is exactly quadratic in winding $v$ at fixed metric. Extract the three winding coefficients of each directly differentiated curvature insertion. Represent multiplication by the resulting operator polynomial on the nine Taylor coefficients of bidegrees $(i,j)$ with $0\le i,j\le2$. The exponential of this block triangular matrix gives the Taylor coefficient of $b^2v^2$ in its last block acting on the constant term. Multiplication by $2!2!$ gives the mixed derivative. The ghost has zero winding derivative. This construction includes all insertion orders and avoids subtraction of finite-amplitude heat traces. [Matrix exponential action algorithm](https://doi.org/10.1137/100788860).

At zero transverse momentum and $s=0.07$, the direct pure curvature derivatives at $N_x=17$ are $(20.41451582,-25.47612885)$ for the conformal probe and $(-7.99977176,-5.19641869)$ for the shear, listing the boson and ghost traces before ghost weighting. The $13$- and $17$-point results meet the tested tolerance at all three sampled proper times for both probes. This is a longitudinal check in one sector.

The raw mixed derivatives are:

| Longitudinal points | Spatial curvature at $s=0.035$ | Temporal curvature at $s=0.035$ | Spatial curvature at $s=0.07$ | Temporal curvature at $s=0.07$ |
|---:|---:|---:|---:|---:|
| 9 | -0.110804 | 0.689496 | -0.473668 | 1.262641 |
| 13 | -0.183925 | 0.647863 | -0.475744 | 1.261189 |

These values are derivatives of a sector trace before the integrated $X$ subtraction, not counterterm coefficients. The smaller proper time shows significant longitudinal dependence even with exact amplitude derivatives. At $N_x=9$, the six first axial transverse momenta contribute $-0.157446$ (spatial curvature) and $+2.850612$ (temporal curvature) at $s=0.035$. At $s=0.07$ they contribute $-1.149659$ and $+1.692727$. These contributions are comparable to or larger than the zero transverse sector. This checks the sensitivity to including transverse momenta, while a sum with a controlled tail is still needed to fit the local invariants.

🟠 [Next] Factor the momentum-space insertions by their finite Fourier transfers to accelerate and control the full transverse sums of the direct responses. Require both longitudinal and transverse tolerances on each subtracted band before lowering its cutoff. The curvature and mixed divergence coefficients and the constrained, state-inclusive $r^4$ cancellation remain undetermined.

### Transverse sums of direct heat-trace insertions

🟢 [Done] Factored and summed the transverse Fourier dependence of the direct mixed and pure-curvature trace derivatives. Reproduce with [transverse_insertion_sum.py](experiments/transverse_insertion_sum.py) and [pure_transverse_insertion_sum.py](experiments/pure_transverse_insertion_sum.py).

For the flat reference inside the Taylor calculation the transverse part of the heat operator is $p_\perp^2 I$. Factor out $e^{-s p_\perp^2}$ before computing the block exponential. A curvature vertex is at most quadratic in transverse momentum. A first winding vertex is at most linear in momentum and a second winding vertex is independent of momentum. Thus the coefficient of $b^2v^2$ after factoring the Gaussian has degree at most six. With temporal curvature, rotation symmetry among the transverse coordinates makes it a polynomial of degree at most three in $p_\perp^2$. With spatial curvature it is a polynomial of total degree at most three in the squared transverse time momentum and squared transverse spatial momentum. For the pure second curvature derivative the degree is at most four in momentum. The shear probe uses all three squared transverse components. Independent off-axis evaluations check the polynomial identities. The projected zero-transverse sector replaces the unprojected zero-sector polynomial value. Longitudinal Fourier insertions in the unprojected mixed calculation shift mode indices by at most the curvature order. The implementation tests that entries outside this support are roundoff before removing them for the sparse exponential.

For the mixed derivative subtract $4s^2\sum_k k^2e^{-sk^2}$ on the same momentum grid. This is the winding derivative of the flat $X$ response times the curvature derivative of the integrated $X$ volume factor. For the conformal pure derivative subtract the leading flat heat density times the second derivative of the volume factor, using the adopted finite-box projection. The shear has constant volume. The pure traces still contain the Einstein term. These operations do not fit any local coefficient to the sphere.

At $N_x=9$, the subtracted spatial mixed response at $s=0.035$ is $1.723596$, $7.261759$, and $7.273777$ for transverse bounds 3, 5, and 12. At $s=0.07$ those values are $4.382605$, $4.413309$, and $4.413309$. The temporal projection at bound 12 gives $8.192987$ and $5.322469$ at the two respective times. The summation removes large transverse-cutoff shifts seen in the earlier finite-shell estimates. It is a check at fixed longitudinal resolution and sampling times.

At $s=0.07,0.105,0.14$ the volume-subtracted pure responses on the two grids agree to better than $0.06\%$ between $N_x=9$ and 13 with transverse bound 8. At the shorter diagnostic time $s=0.035$ the shear result changes from $433.242729$ to $359.642382$ and the conformal result from $-1018.655926$ to $-935.767237$. At $N_x=13$, increasing the transverse bound from 5 to 8 changes the shorter-time shear result by about $0.022$ and the conformal result by about $0.027$. Longitudinal resolution is therefore the limiting error for these shorter-time pure probes. These are proper-time samples and are not a fit to logarithmic coefficients.

🟠 [Next] Resolve the longitudinal short-time error and verify quadrature convergence on each full band before lowering the cutoff. Separate the Einstein term from the two curvature-squared responses with independent momentum or band scaling. Use the resulting ultraviolet coefficients, a matched physical state, and the same fixed generalized volume to test the coupled $r^4$ residual. No partial heat response has been used as a sphere counterterm. [Heat-kernel expansion and local counterterms](https://arxiv.org/abs/hep-th/0306138).

### Proper-time quadrature and momentum separation of the Einstein term

🟢 [Done] Added proper-time band integration and a distinct external-momentum check for the pure metric fit. Reproduce with [curvature_band_matching.py](experiments/curvature_band_matching.py) and [mixed_band_resolution.py](experiments/mixed_band_resolution.py).

Write $b^2L^4$ times the band response at external momentum $q$ as the quadratic-in-amplitude part of the one-loop action after the volume subtraction. For the conformal and volume-preserving shear probes, the leading local predictions for the band response per $b^2L^4$ are

$$
C(q)=3q^2 c_R+q^4(18c_{R^2}+6c_{\rm Ric^2}),\qquad
S(q)=-q^2c_R+q^4c_{\rm Ric^2}.
$$

The Einstein coefficients follow from the respective integrated spatial curvature variations. The periodic Einstein action for the conformal wave gives $6\int e^{2w}|\partial w|^2$, while the two opposite shear warps give $-2\int|\partial w|^2$. At fixed band fit the lowest two momenta for $c_R$ and the conformal quartic combination, then independently extract $c_{\rm Ric^2}$ from each shear momentum. Agreement is necessary before interpreting the quartic part as a local band coefficient. Higher-derivative form factors and finite-box effects can contribute to this comparison. [Curvature expansion and momentum-dependent form factors](https://arxiv.org/abs/1203.2034).

The pure calculation compares longitudinal grids, transverse bounds 5 and 8, and 8- and 16-node Gauss–Legendre quadratures at fixed band. For the fundamental conformal wave at $[0.035,0.070]$, the volume-subtracted action responses per $b^2L^4$ at transverse bound 8 are $10.78569359$, $10.78555307$, and $10.78555306$ at longitudinal sizes 13, 17, and 21. At size 21 the transverse bound 5 gives $10.78559328$. The two quadratures agree to the displayed precision. This passes the selected 0.1% numerical criterion for that probe, before separating the Einstein term. For the mixed check, integrating the earlier samples with Simpson quadrature gives the following subtracted trace integrals $\int ds\,K_{\mathrm{sub}}/s$, before conversion to action and invariant normalization:

| Band | Spatial, 9 points | Spatial, 13 points | Temporal, 9 points | Temporal, 13 points |
|---|---:|---:|---:|---:|
| $[0.035,0.070]$ | 3.531235 | 2.796268 | 4.216393 | 3.492674 |
| $[0.070,0.140]$ | 3.476941 | 3.473303 | 3.879759 | 3.876409 |

The short band changes by 17–21% under this longitudinal refinement. Even the longer band has a 2–3% Simpson–trapezoid discrepancy at 13 points with these three quadrature samples. The separate mixed band script uses additional samples for the longer band and higher longitudinal resolution. For the spatial mixed probe at size 13 the five-node Simpson integral on the longer band is $3.47771728$, and the difference with trapezoid quadrature on the same nodes is $-0.01634$. For the short band that difference is $-0.04182$ and extending the transverse bound from 8 to 12 changes the integral by about $1.1\times10^{-10}$. The limiting errors are longitudinal resolution and quadrature. These finite-band numbers do not determine ultraviolet coefficients.

🟠 [Next] Require the lattice and quadrature checks on the short mixed band and test the local momentum expansion independently of quadrature. Use only the independently matched action coefficients in the subsequent physical-region entropy and constraint calculation. The subtracted, state-inclusive $r^4$ ball coefficient remains open.

### Short-band refinement and a two-wave Einstein projection

🟢 [Done] Verified two further pure-metric band responses under quadrature and lattice refinement, obtained an independent shear prediction from the two-wave fit, and implemented nested mixed-band quadrature. Reproduce with [curvature_band_matching.py](experiments/curvature_band_matching.py) and [short_mixed_quadrature.py](experiments/short_mixed_quadrature.py).

For $\sigma=0.035$ the band responses per $b^2 L^4$ at transverse bound 8 are:

| Probe | $N_x=13$ | $N_x=17$ | $N_x=21$ |
|---|---:|---:|---:|
| Fundamental conformal | 10.78569359 | 10.78555307 | 10.78555306 |
| Fundamental shear | -4.31360285 | -4.31352211 | -4.31352211 |
| Second conformal harmonic | 28.74525502 | 28.74121439 | 28.74121415 |
| Second shear harmonic | -18.02980337 | -18.02549223 | -18.02549206 |

For all four rows the band agrees under 8- to 16-node Gauss–Legendre refinement and under transverse bound 5 to 8 at the chosen 0.1% diagnostic tolerance. Solving the two conformal equations from the preceding section gives the finite-band projection $c_R=0.32788769$ and $18c_{R^2}+6c_{\rm Ric^2}=-0.00808317$. Applying the fundamental shear equation gives $c_{\rm Ric^2}=-0.00214398$ and predicts the second-harmonic shear response $S(2q)=-21.07380881$. The independently computed second-harmonic shear gives $-18.02549206$, a discrepancy of $3.04831675$, around 14.5% of the prediction. The extracted Ricci-squared projection changes from $-0.00214398$ to $-0.00086073$. The local $q^2+q^4$ truncation therefore fails its independent momentum test at the current band and box even though the heat integrals converge. The matching script now accepts an independent longitudinal box length, keeping the transverse regulator and proper-time band fixed. The flat metric–clock and ghost spectra at double longitudinal length reproduce the analytically rescaled Fourier eigenvalues. This validates the new momentum control at the flat reference; the longer-box curved fit is still open. In particular $sq^2$ reaches 3.41 for the second harmonic at the top of the band, allowing appreciable higher-derivative form-factor contributions.

The spatial mixed short-band integral estimated on three Simpson nodes is $2.796268301$ at $N_x=13$ and $2.794929099$ at $N_x=17$. This apparent integrated stability is insufficient: the pointwise change reaches $0.008008$ and the $N_x=17$ trapezoid–Simpson discrepancy is $0.04115$. At 21 points the three-node integral is $2.794929048$, and the maximum change from 17 points across the three sampled subtracted traces is $3.011\times10^{-7}$. The new mixed script compares nested Simpson quadratures at 3, 5 and 9 nodes without moving either end of the band. For the spatial probe at 17 points the integrals are $2.794929099$, $2.790639481$, and $2.790300621$. The last quadrature comparison changes the integral by $0.0122\%$, and the transverse bound change from 8 to 12 at nine nodes is $2.82\times10^{-11}$. This resolves the spatial probe to the numerical diagnostic tolerance on the tested refinements. The temporal orientation still requires the same check. In the direct insertion code the winding-dependent Hessian is now constructed separately from the metric-independent-winding operator. In an orthonormal frame it is the quadratic Taylor coefficient of $\sqrt g\,g^{ab}T_aT_b/2$, keeping the $h^2 T^2$ and $h\,T\,d\chi$ terms. The separate computation reproduces the difference of the full operator jets to $6\times10^{-14}$ in the tested nonzero transverse block for both winding orientations. This reduces repeated gravitational differentiation without changing the winding or curvature insertion orders.

🟠 [Next] Complete the dense quadrature and longitudinal checks for the temporal mixed orientation and reduce external momentum at fixed band and independently controlled finite-box errors. Use the shear response to validate the local momentum projection before accepting the fitted coefficients. Keep smaller cutoffs out of the coefficient fit until these independent checks pass. The fitted finite-band projections have not been used for a generalized-volume sphere subtraction. The state- and constraint-inclusive $r^4$ response remains open.

### Longer longitudinal box and clock-aligned constraint check

🟢 [Done] Resolved the short-band temporal mixed quadrature on the 17-point grid. At fixed band $[0.035,0.070]$ and transverse bound 12 the nested 3-, 5-, and 9-node Simpson integrals are $3.491366826$, $3.486887287$, and $3.486540709$. The last change is $0.00994\%$. Changing the transverse bound from 8 to 12 at nine nodes changes the result by $2.85\times10^{-11}$. [Nested mixed quadrature](experiments/short_mixed_quadrature.py).

For the pure metric fit, double $L_x$ from $1.8$ to $3.6$ with transverse length and proper-time band fixed. The two probe momenta become $q/2$ and $q$, where $q=2\pi/1.8$. The shared momentum $q$ provides a control for the changed box and infrared mode prescription. The maximum value of $s q_{\rm probe}^2$ across the band and the two waves falls from about $3.41$ to $0.85$. Use both the independent shear prediction and the direct combination $(C+3S)/q^4$ to test the extraction. This combination removes the Einstein term algebraically at each momentum and would equal $18c_{R^2}+9c_{\rm Ric^2}$ in the local truncation. For the previous box its two measured values are $-0.01451512$ and $-0.01066537$, showing the discrepancy even before fitting $c_R$. On the long box the fundamental conformal band response is $2.83247869$, $2.82674677$, and $2.82666877$ at 21, 25, and 29 longitudinal points, respectively. At 29 points the transverse bound 5 gives $2.82672474$, compared with $2.82666877$ at bound 8. The 8- and 16-node integrations agree to the displayed precision. The long-box fundamental conformal result passes the fixed-band numerical tolerance. This alone cannot test the local curvature decomposition. [Longitudinal-box matching](experiments/curvature_band_matching.py).

The leading constraints also give a check on how the mixed local term enters the ball response. In uniform clock gauge the Lorentzian invariant is $X=-\dot{\bar T}^{\,2}/N^2$. Its linear variation is $\delta X=-2\bar X\,\alpha$, where the leading lapse constraint gives $\alpha=\dot\zeta/H$. Substitution into the preceding fixed-$W$ formula yields the mixed local $r^4$ term

$$
(\delta S_{\rm mixed})_{r^4}
=-\frac{32\pi^2}{15}
\left(\lambda+\frac{\beta}{2}\right)\frac{\bar X}{H}\,
r^4\Delta_h\dot\zeta(0)
$$

to first order in the mixed couplings. Correcting $\alpha$ in this particular term would affect it at higher order in the couplings. The term vanishes for the previous zero-velocity profile, but the leading constraint alone does not force it to vanish for other initial data. For a Fourier mode, the surface and volume averages can be checked from $\sin(qr)/(qr)$ and $3[\sin(qr)-qr\cos(qr)]/(qr)^3$. Their difference divided by $r^2$ approaches $-q^2/15$. The check concerns the explicit mixed surface and volume corrections. It leaves the correction to the constraint in the Einstein and matter sectors and the change of the quantum state to be computed.

🟠 [Next] Complete the longitudinal refinement of the temporal mixed response and the two-wave shear check at the longer box. Keep the cutoff fixed until the short-band and momentum checks pass. Then use a resolved cutoff sequence to determine the counterterms and compute the full entropy and state response at fixed generalized volume.

### Resumable longitudinal-band matching

🟢 [Done] Reduced the transverse shear reconstruction from ten to seven operator samples using exchange symmetry of the two shear axes. At second order in the shear amplitude the polynomial is symmetric in $y^2,z^2$ and can be reconstructed using their sum and product. An independent off-axis sample still checks the reconstructed polynomial. On the previous nine-point grid the optimized response agrees with the recorded reference at both tested proper times to relative tolerance $10^{-8}$.

🟢 [Done] Added an optional JSON checkpoint to the longitudinal-band driver. Each completed grid, harmonic, and probe is saved before starting the next calculation. The stored key includes box length and lower proper time. A resume test confirmed that a completed row is reused and a different harmonic is recomputed.

    python3 -B experiments/curvature_band_matching.py --length-x 3.6 --sizes 21 25 29 --checkpoint /tmp/gravity-long-box.json

At fixed band $[0.035,0.070]$ on the 21-point long box, the conformal and shear responses were $(2.83247869,-1.05409106)$ for the fundamental and $(10.86620566,-4.34241678)$ for the second harmonic. The two conformal values and fundamental shear predict $-5.38097252$ for the second shear in the local truncation, about 19.3% away when measured relative to that prediction. The four-response pilot uses a single longitudinal grid. It does not distinguish longitudinal discretization, finite-box terms and momentum dependence. Keep the proper-time band fixed while refining this check.

🟠 [Next] Use the checkpointed long-box driver to test both shear harmonics and repeat the temporal mixed longitudinal convergence check. The independent momentum and cutoff checks still precede counterterm matching and the fixed-generalized-volume subtraction.

### Temporal mixed convergence and checkpointed long-box refinement

🟢 [Done] Completed the short-band temporal mixed integral checks. At $[0.035,0.070]$ the 21-point 3-, 5-, and 9-node Simpson integrals are $3.491366778$, $3.486887262$, and $3.486540695$. The 17-point nine-node result was $3.486540709$, a change of $1.40	imes10^{-8}$. At 21 points, changing the transverse bound from 8 to 12 shifts the nine-node integral by $2.85	imes10^{-11}$. The last quadrature change is approximately $0.010\%$. These comparisons establish convergence of this band integral to the selected numerical diagnostic tolerance. [Nested mixed quadrature](experiments/short_mixed_quadrature.py).

The mixed driver now persists the full sampled response through the same checkpoint mechanism as the pure driver, so the longitudinal check can compare individual quadrature samples as well as the integral. The long-box driver accepts any increasing sequence of at least two supported grids and evaluates the shear probes first. At $L_x=3.6$ the fundamental shear band response is $-1.051188791$ at 25 points and $-1.051153422$ at 29 points. Their relative difference is $3.36\times10^{-5}$. At 29 points the transverse bounds 5 and 8 agree to about $3.08\times10^{-5}$ relative, and the change between the 8- and 16-node proper-time integrals is $2.92\times10^{-11}$ in absolute units. The second-harmonic shear moves from $-4.322094709$ to $-4.321766559$ between the same grids, a relative change of $7.59\times10^{-5}$. Both shear probes pass all three numerical checks at the fixed band.

The completed 29-point checkpoint gives conformal responses $2.826668773$ and $10.837045453$ at the two momenta. All four probes pass the longitudinal, transverse, and quadrature checks at the fixed band. The Einstein-free projections $(C+3S)/q^4$ are $-0.03521772$ and $-0.01433488$. Fitting the conformal pair and the fundamental shear predicts $-5.355236445$ for the second shear, versus the direct $-4.321766559$. The 19.3% mismatch persists after numerical refinement, so these projections cannot be used as ultraviolet coefficients.

As an infrared diagnostic, restoring the global zero sector in the heat trace and using the corresponding unprojected volume subtraction changes the Einstein-free projections to $-0.01532208$ and $-0.01415452$. The zero-sector convention therefore accounts for most of the discrepancy in this particular difference of projections. A momentum dependence of about 7.6% relative to the fundamental remains. This comparison does not change the prescription for the physical clock state or certify either projection as an ultraviolet coefficient. The checkpointed driver can repeat it with `--compare-zero-projection`.

After the fixed-band numerical checks, lower the proper-time band to $[0.028,0.056]$ for a fundamental shear pilot. At transverse bound 8 and 16 quadrature nodes the 29- and 33-point responses are $-1.308558118$ and $-1.308544829$. At 33 points the transverse bound 5 gives $-1.307783109$ and the eight-node result at bound 8 agrees within $3.0$ times $10^{-11}$. This pilot passes the same 0.1% numerical criteria. It does not separately determine the Einstein and Ricci-squared coefficients.

🟠 [Next] Complete the shorter-band probe family and distinguish finite-volume and finite-momentum contributions before fitting a divergence. The long-box driver exposes the lower proper-time cutoff as a checkpoint key. The bulk coefficients and the state-inclusive fixed-generalized-volume entropy residual have yet to be determined.

### Common volume reference for the curvature fit

🟢 [Done] Corrected the volume reference in [curvature_band_matching.py](experiments/curvature_band_matching.py). Earlier conformal checkpoint rows subtracted 24 times the primed flat heat trace. The two curvature probes should use a common flat volume subtraction when comparing the projected and unprojected quadratic traces. The missing flat unit is independent of momentum and proper time. Restoring it subtracts 24 from the conformal heat derivative and adds $6\log 2/(L_x L_\perp^3)$ to each dyadic conformal band, since the action response per amplitude squared integrates the second derivative with weight $-1/4$. The shear probe has no quadratic volume change. The conversion is applied during matching, so the raw checkpoint data remain reusable.

For $L_x=3.6$, $L_\perp=1.8$, and the resolved band $[0.035,0.070]$, the common-reference shift is $+0.198087329$. The Einstein-free momentum projections change from $(-0.03521772,-0.01433488)$ to $(-0.01387021,-0.01300066)$. In the unprojected trace with the same volume subtraction they are $(-0.01532208,-0.01415452)$. The common reference removes the constant subtraction artifact; neither comparison meets the existing momentum consistency tolerance. The individual Ricci-squared projections with the common reference are $-0.00143858$ and $-0.00114873$. A synthetic local action check independently recovers its Einstein, scalar-squared and Ricci-squared inputs through the new extraction routine.

At $[0.028,0.056]$ the temporal mixed nine-node band integrals are $3.33146513156331$ and $3.33146513153210$ at 21 and 25 points. On the 25-point grid the five-node integral is $3.33178746622918$ and the transverse bound change from 8 to 12 is $1.79\times10^{-8}$. Longitudinal, transverse, and quadrature checks pass. This is one orientation of the mixed probe. The dyadic mixed driver now accepts the lower cutoff as a parameter and keeps it in the checkpoint key.

Both harmonics of both pure probes pass the numerical checks at $[0.028,0.056]$ on the 29- and 33-point grids. With the common reference, the Einstein-free projections are $(-0.01403405,-0.01354088)$, a difference of 3.51% relative to the fundamental, down from 6.27% at $sigma=0.035$. The scaled finite-band Einstein projection $sigma c_R$ changes from $0.01192419$ to $0.01190774$. The two Ricci-squared projections remain distinct at $-0.00140942$ and $-0.00124503$. These are converged band responses and a scaling diagnostic. They do not establish independent ultraviolet coefficients.

🟠 [Next] Complete the spatial mixed probe on the shorter band and extend the resolved cutoff and momentum sequence with the common reference. Use agreement of the local curvature projections to determine which coefficients can be used for a sphere subtraction. The finite $r^4$ balance including the constraint and state responses remains open.

### Spatial mixed convergence and longer-box scaling checks

🟢 [Done] Added joint orientation matching and independent longitudinal length to [short_mixed_quadrature.py](experiments/short_mixed_quadrature.py). The integrated fourth derivative is converted to an action density with factor $-1/(8 L_\perp^3 L_x)$, including the two factorials and the determinant factor. The temporal and spatial curvature responses then give the separate $RX$ and $R_{\mu\nu}T^\mu T^\nu$ projections. A synthetic local action check recovers both inputs, and a nondefault box test checks factorized against unfactorized mixed traces. The flat-gradient subtraction uses the distinct longitudinal and transverse momenta. The driver reports projections only after both orientation checks pass.

At $[0.028,0.056]$ the spatial mixed nine-node integrals at 21 and 25 points are $2.655051033989727$ and $2.655051033957530$. The five-node result at 25 points is $2.655370888723786$, and the transverse bound 8 to 12 changes the integral by about $1.77$ times $10^{-8}$. The joint checkpoint replay passes the longitudinal, quadrature, and transverse criteria for both orientations. The two finite-band mixed projections are $c_{RX}=0.001085223735$ and $c_{\mathrm{RicTT}}=-0.000661025048$. The corresponding nine-node estimates in the previous band are $0.001135739551$ and $-0.000680399965$. The propagated shifts from the tested numerical refinements are $1.05$ times $10^{-7}$ and $6.28$ times $10^{-7}$ on the shorter band. The differences from the previous band, approximately 4.45% and 2.85%, exceed those shorter-band shifts and show remaining cutoff dependence at fixed external momentum. No coefficient from either band is used in a ball subtraction.

🟢 [Done] Added configurable transverse bounds and propagated the observed refinement shifts into the Einstein-free quartic projection. For the completed band $[0.028,0.056]$ at $L_x=3.6$, the observed shifts from the three numerical refinement directions sum to $4.04\times10^{-4}$ for the fundamental and $2.61\times10^{-5}$ for the second harmonic after propagation through $(C+3S)/q^4$. The two projections differ by $4.93\times10^{-4}$. This is close to the propagated shifts. They are numerical diagnostics and do not bound the true remainder. Tightening the transverse check is particularly important once division by the small momentum to the fourth power amplifies the response error.

The first shear response at $L_x=4.2$ and $[0.024,0.048]$ is $-1.116853828$ at 33 points and $-1.116625954$ at 37 points. The 37-point transverse bound 5 gives $-1.111951449$. Longitudinal refinement and quadrature pass, while transverse bounds 5 and 8 fail the 0.1% response-level comparison. On the 33-point grid the tighter transverse comparison moves from $-1.1168538280$ at bound 8 to $-1.1168538502$ at bound 12, a change of $2.22$ times $10^{-8}$. The larger bound resolves this response at fixed longitudinal size. The complete tightly controlled two-wave fit remains pending.

🟠 [Next] Complete the refined pure-curvature family at $[0.024,0.048]$ and $L_x=4.2$ and repeat with tighter transverse bounds if needed. Then test the momentum and cutoff extrapolations before using any coefficient in the fixed-generalized-volume entropy. The state and constraint contributions to the renormalized $r^4$ term remain open.

### Tight transverse cutoff and curvature extrapolation

🟢 [Done] Verified both long-box shear harmonics at transverse bounds 8 and 12 on 33- and 37-point longitudinal grids. At $L_x=4.2$ and $[0.024,0.048]$ the 37-point, bound-12 values are $-1.1166259767$ and $-4.5458330012$. Raising the transverse bound changes each by approximately $2.22\times10^{-8}$. The longitudinal and quadrature checks pass for both shear harmonics.

🟢 [Done] Implemented common-reference cutoff diagnostics in [curvature_cutoff_extrapolation.py](experiments/curvature_cutoff_extrapolation.py). For each numerically resolved band, use the two harmonic projections to form a linear $q^2$ intercept of the scalar- and Ricci-squared terms and scale the Einstein projection by $\sigma$. Compare a three-band linear intercept in $\sigma$ with the two-shortest-band intercept. Propagate the observed refinement shifts through the linear weights. A synthetic test recovers the inputs after both extrapolations and the volume correction.

Both conformal harmonics also pass the longitudinal, transverse and quadrature checks. At 37 points and bound 12 their stored band responses are $3.1078970213$ and $12.3394231103$, and the respective changes from bound 8 are about $3.79$ and $3.40$ times $10^{-8}$. With the common volume reference, the Einstein-free projections are $-0.01441336$ and $-0.01407917$. Their difference $3.34$ times $10^{-4}$ is comparable to the sum of the observed refinement shifts, $3.17$ times $10^{-4}$. The requirement of a momentum-independent local projection is not resolved at this precision.

| Cutoff extrapolation | Scaled Einstein | Scalar squared | Ricci squared |
|---|---:|---:|---:|
| Three bands | 0.01183473 | -0.00014299 | -0.00139905 |
| Two shortest bands | 0.01182302 | -0.00003901 | -0.00175339 |
| Propagated observed shifts for three bands | 0.00001565 | 0.00021162 | 0.00058958 |

The Einstein intercept is consistent across the two fits on this diagnostic. The higher-curvature intercepts vary substantially. Two momenta leave the next momentum power untested, and changing $L_x$ on the shortest band confounds the cutoff comparison. These are finite-data extrapolations and no coefficient is used to subtract the physical entropy.

🟠 [Next] Compare bands at fixed box and add a momentum to test the higher-power remainder. Continue independent clock matching and the matched state and constraint calculation before inferring a renormalized held-volume $r^4$ coefficient.

### Fixed-box cutoff comparison and third-wave holdout

🟢 [Done] Implemented [curvature_momentum_validation.py](experiments/curvature_momentum_validation.py). At fixed $L_x=4.2$, the same two momenta can be compared between $\sigma=0.028$ and $0.024$ without changing the volume reference. A separate test removes the Einstein term through $(C+3S)/q^4$, fits a line in $q^2$ at the first two waves, and evaluates its prediction on the third wave. The line retains a $q^6$ term in the original response. The code propagates observed numerical refinement shifts through this prediction. A synthetic local action with an additional $q^6$ term gives a zero holdout residual.

The operator jet now obtains the value and both derivatives from one nested JVP. The earlier direct trace derivative at five points is reproduced to relative tolerance $10^{-8}$. The temporary checkpoints from the earlier run are unavailable. The previously recorded 37-point reference and observed grid shifts are included explicitly in the diagnostic. The new fixed-box and third-wave rows are saved in [experiments/checkpoints](experiments/checkpoints/) as they complete.

At the third harmonic, 37-point, bound-12 conformal and shear responses are $25.762006601$ and $-10.476547731$. They pass the longitudinal, transverse, and quadrature checks. The common-reference Einstein-free projections for all three waves are $(-0.01441336,-0.01407917,-0.01355144)$. The third-wave holdout residual is $-2.92$ times $10^{-5}$, compared with $6.60$ times $10^{-4}$ from the propagated observed refinement shifts. The residual is unresolved at this resolution and consistent with the tested $q^6$ term. Fitting the two response families independently through $q^6$ gives Einstein projections $0.49572092$ and $0.49574055$, with observed shifts $0.00018262$ and $0.00026028$ respectively. Their agreement is a finite-band diagnostic.

The two shear harmonics on the same box also pass numerical refinement at $[0.028,0.056]$, with 37-point band responses $-0.95869174$ and $-3.91058036$. The shear-only two-wave projection gives scaled Einstein values $0.01191528$ at $\sigma=0.028$ and $0.01190362$ at $\sigma=0.024$. Its corresponding Ricci-squared projections are $-0.00126137$ and $-0.00131986$. This comparison holds external momentum and box size fixed. It remains a two-wave approximation with no separate conformal constraint.

🟢 [Done] Completed the fixed-box comparison at $L_x=4.2$. All four $[0.028,0.056]$ probes pass the longitudinal, transverse and quadrature gates. The common-reference conformal and shear data give $sigma c_R=0.0119033520$ at $sigma=0.028$ and $0.0118956412$ at $sigma=0.024$. The two-band linear intercept and propagated observed shifts are:

| Projection | Intercept | Observed shift propagated through fit |
|---|---:|---:|
| Scaled Einstein | 0.01184938 | 0.00002470 |
| Scalar squared | -0.00007951 | 0.00038625 |
| Ricci squared | -0.00154240 | 0.00106509 |

The Einstein scaling is consistent with the earlier varying-box diagnostic. The higher-curvature extrapolation remains sensitive to the short cutoff lever arm and propagated numerical error. The three-wave test covers one band only and constrains a combination of higher-curvature operators. No band estimate is used to subtract physical entropy.

🟠 [Next] Increase the cutoff lever arm at fixed geometry, refine the cancellation-sensitive low-wave projections, and repeat the higher-power momentum check across bands. Complete independent mixed matching before applying coefficients to the held-volume constraint and state comparison.

### Fixed-box multi-band and low-wave refinement

🟢 [Done] Implemented [curvature_band_batch.py](experiments/curvature_band_batch.py) to evaluate several proper-time bands from the same operator samples. The batch calculation uses the same 8- and 16-node quadratures and writes the existing individual checkpoint records. A seven-point numerical run reproduces the separate integrations to relative tolerance $10^{-10}$.

🟢 [Done] Extended [curvature_momentum_validation.py](experiments/curvature_momentum_validation.py) to run the third-wave holdout at each available fixed-box band and substitute a finer fundamental only after checking it against the 37-point result. The three-wave projections allow distinct $q^6$ terms for the conformal and shear families. Reconstruct their $q^2$ and $q^4$ coefficients and propagate the observed refinement shifts through the linear fit. A synthetic check with independent $q^6$ terms verifies the lower-order projections. The state and constraint terms are not included in this smooth-action diagnostic.

At $L_x=4.2$ and $sigma=0.024$, refining only the fundamental from 37 to 41 points changes the conformal and shear actions by $-1.7690$ times $10^{-5}$ and $+7.2047$ times $10^{-6}$. In the third-wave comparison the propagated observed variation drops from $6.60$ times $10^{-4}$ to $2.69$ times $10^{-4}$. The held-out residual stays at $-2.79$ times $10^{-5}$, still below the variation. The refined three-wave diagnostic gives $(sigma c_R,c_{R^2},c_{mathrm{Ric}^2})=(0.0118974323,-0.00007678386,-0.0014566861)$ with corresponding observed shifts $(0.000002168,0.000024136,0.000055733)$. These are finite-band values.

🟢 [Done] Completed both mixed orientations at $[0.024,0.048]$ on the separate $L_x=1.8$ mixed-probe box. At 25 points, the nine-node spatial and temporal integrals are $2.580284846529$ and $3.219399454039$. Both pass against 21 points, transverse bounds 8 and 12, and five-node quadrature. The finite-band mixed projections are $c_{RX}=0.001048718375$ and $c_{mathrm{RicTT}}=-0.000624574156$. The propagated observed shifts are $1.04$ times $10^{-7}$ and $6.26$ times $10^{-7}$. Relative to $sigma=0.028$ the magnitudes change by roughly 3.36% and 5.51%. With the two previous bands included, a linear cutoff extrapolation gives approximately $(0.00086275,-0.00051571)$, while the two shortest bands give $(0.00082969,-0.00040587)$. The different intercepts motivate more cutoff and momentum checks before matching a divergence.

The held-out third wave distinguishes the momentum truncation from the discretization at fixed $L_x=4.2$. At $sigma=0.035$ its residual is $-0.00121317$, against an observed propagated shift of $7.50$ times $10^{-7}$. At $sigma=0.028$ the residual is $-0.000135237$, against $3.07$ times $10^{-5}$. Both exceed the tested shifts, while the $0.024$ residual does not. This rejects use of the $q^6$ truncation as an accurate description across the full interval of bands.

For comparison, separate three-wave fits followed by a linear cutoff extrapolation give:

| Cutoff fit | Scaled Einstein | Scalar squared | Ricci squared |
|---|---:|---:|---:|
| 0.035, 0.028, 0.024 | 0.01182197 | 0.00002639 | -0.00191153 |
| 0.028, 0.024 | 0.01184242 | -0.00001773 | -0.00174217 |

These values are diagnostic. In particular the scalar-squared projection changes sign, the mixed two-band and three-band fits disagree, and the momentum holdout detects truncation error. No extrapolated value is used as a counterterm in the ball.

🟢 [Done] All six pure responses at the shortest band, $sigma=0.021$, pass the 37-to-41-point, transverse, and quadrature checks. The third-wave residual is $-1.42$ times $10^{-5}$ against a propagated shift of $2.01$ times $10^{-4}$. The three-wave projections are $(0.0118918218,-0.00007192219,-0.0014831267)$ with observed shifts $(0.000001417,0.000010575,0.000023594)$.

With this band included, the four-band cutoff intercept is $(0.0118304322,0.00000849983,-0.0018435925)$, and the two-shortest-band intercept is $(0.0118525484,-0.00003789055,-0.0016682108)$. Their comparison still leaves the higher-curvature coefficients sensitive to the cutoff range. The broad fit also includes bands rejected by the third-wave test of the momentum truncation.

🟠 [Next] Use a smaller third momentum or test additional momentum terms before treating the cutoff extrapolation as ultraviolet matching. Extend the independent mixed sequence to reduce its cutoff and momentum sensitivity. No extrapolated counterterm has been applied to the state- and constraint-inclusive fixed-generalized-volume entropy, so $r^4$ cancellation remains undetermined.

### Fourth-wave curvature test and shorter mixed band

🟢 [Done] Added the fourth harmonic to the batch driver and implemented [curvature_four_wave.py](experiments/curvature_four_wave.py). It fits each response family through $q^8$, compares the lower-order projections with the previous $q^6$ fit, and propagates the observed refinements through the fits. Independently, it fits the first three Einstein-free quartic projections as a quadratic in $q^2$ and predicts the fourth. A synthetic pair of responses verifies both the coefficient recovery and the fourth-wave holdout. The box and the common volume reference are fixed for all comparisons.

The fourth conformal harmonic passes longitudinal refinement from 37 to 41 points in all four bands. At the shortest cutoff $\sigma=0.021$ its bound-12 action response changes from $48.063335599$ to $48.056043569$. The shear and mixed refinements complete the numerical checks.

🟢 [Done] At the mixed band $[0.021,0.042]$ on the same $L_x=1.8$ probe box, both orientations pass the 21-to-25-point, transverse 8-to-12, and quadrature checks. The 25-point nine-node integrals are $2.527453745687$ (spatial) and $3.125669117002$ (temporal). They give $(c_{RX},c_{mathrm{RicTT}})=(0.001018185747,-0.000584605416)$ with propagated observed shifts $(1.08$ times $10^{-7},6.49$ times $10^{-7})$. The four-band linear intercept is $(0.00084716,-0.00046022)$ and the two-shortest-band intercept is $(0.00080446,-0.00030482)$. For the combination $c_{RX}+c_{mathrm{RicTT}}/2$ entering the earlier local sphere diagnostic, the finite-band value falls from $0.00073643$ to $0.00072588$ between the last two bands. These results do not supply a stable mixed ultraviolet counterterm.

🟢 [Done] Both fourth-wave responses pass longitudinal, transverse, and quadrature checks in all four bands. The independent fourth-wave holdout gives:

| Lower proper time | Fourth-wave residual | Propagated observed refinements |
|---:|---:|---:|
| 0.035 | 0.00249111 | 0.00000243 |
| 0.028 | 0.00025259 | 0.00009511 |
| 0.024 | 0.00002985 | 0.00080830 |
| 0.021 | 0.00000185 | 0.00051280 |

The residual exceeds observed refinements for the two longer bands. At the two shorter bands the test is compatible with $q^8$ at the current precision. After $q^8$ fits, the cutoff intercepts are:

| Cutoff fit | Scaled Einstein | Scalar squared | Ricci squared |
|---|---:|---:|---:|
| Four bands | 0.01183060 | 0.00001426 | -0.00187211 |
| Two shortest bands | 0.01185291 | -0.00003909 | -0.00166807 |

Adding $q^8$ barely changes the two-shortest-band results from the previous $q^6$ fits. The scalar-squared coefficient still changes sign across fit ranges and its propagated shifts exceed its magnitude. The Ricci-squared shift is also substantial in the two-shortest extrapolation. Convergence of the band integrals therefore does not establish the ultraviolet counterterms.

🟠 [Next] Extend the short-cutoff interval using independent lower-momentum probes and improve the low-wave curvature precision. Continue mixed momentum and cutoff matching. No extrapolated value in this section has been applied to the held-volume entropy, so the constraint- and state-inclusive $r^4$ cancellation remains undetermined.

### Independent lower-momentum probes on longer boxes

🟢 [Done] Made the longitudinal box length a parameter of the batched curvature driver and added [curvature_cross_box.py](experiments/curvature_cross_box.py). The new pure probe uses $L_x=5.6$ with unchanged transverse lengths. Its fundamental momentum is $3/4$ of the $L_x=4.2$ fundamental. The cutoff comparison uses $[0.024,0.048]$ and $[0.021,0.042]$ at each fixed box length. The longer box uses 49 and 53 longitudinal points and transverse bounds 8 and 12. Fundamental conformal results on the 53-point grid are $1.727715005$ and $1.994222202$ at the two respective cutoffs and pass all three numerical checks. The comparison also tests the Einstein-free combination at the two new momenta against a $q^6$ prediction from the shorter box. This change of momentum and box probes the combined sensitivity. An overlapping physical momentum would make an additional independent finite-volume check.

The mixed probes use $L_x=2.4$ with unchanged transverse lengths and keep the same shortest band $[0.021,0.042]$ for a direct comparison with the previous $L_x=1.8$ data. Their fundamental momentum is also reduced by a factor of $3/4$. The temporal nine-node integrals at 29 and 33 points are $2.014610329765$ and $2.014610321681$. They pass longitudinal, transverse and quadrature refinement. The corresponding spatial orientation is evaluated independently.

🟢 [Done] Both mixed orientations on the longer box pass the three numerical checks. At 33 points the spatial integral is $1.795785983417$, compared with $1.795785991451$ at 29 points. At the same band the projections change from $(0.001018185747,-0.000584605416)$ at $L_x=1.8$ to $(0.000875011584,-0.000285127842)$ at $L_x=2.4$. For the longer box the observed shifts are $1.10$ times $10^{-7}$ and $6.63$ times $10^{-7}$. The changes in magnitude, about 14.1% and 51.2%, are far larger than those numerical shifts. The comparison changes both the external momentum and the finite box. [Mixed cross-box diagnostic](experiments/mixed_cross_box.py).

Restoring the global zero sector only as an infrared diagnostic gives mixed projections $(0.001092986652,-0.000836663029)$ at $L_x=1.8$ and $(0.000933589793,-0.000474171051)$ at $L_x=2.4$. The change remains large in both projections. Zero-sector exclusion alone therefore does not explain the cross-box dependence at this band.

On the 53-point grid the fundamental shear responses at the two cutoffs are $-0.6260867423$ and $-0.7149672512$. With the common volume subtraction, the Einstein-free fundamental projections are $-0.0146414355$ and $-0.0147261980$. The shorter-box three-wave prediction at this momentum gives $-0.0144553051$ and $-0.0145997397$, respectively. The differences are about $1.86$ times $10^{-4}$ and $1.26$ times $10^{-4}$, compared with propagated refinement shifts $6.74$ times $10^{-5}$ and $2.40$ times $10^{-4}$. The longer band resolves a discrepancy, while the shorter band does not. The comparison alone does not separate the box dependence from higher momentum terms.

🟢 [Done] Both harmonics and both pure probe families pass all numerical checks at both cutoffs in the longer box. Using the common volume reference, independent two-wave momentum fits followed by two-band cutoff extrapolation give:

| Longitudinal box | Scaled Einstein | Scalar squared | Ricci squared |
|---:|---:|---:|---:|
| 4.2 | 0.01185337 | -0.00003687 | -0.00165919 |
| 5.6 | 0.01185961 | -0.00007188 | -0.00155251 |
| Observed shifts propagated for 5.6 | 0.00000983 | 0.00030197 | 0.00083533 |

The scaled Einstein result is stable across this comparison. The observed higher-curvature shifts exceed the cross-box differences, so the lower momenta and narrower numerical errors do not resolve those ultraviolet coefficients. In the Einstein-free comparison the longer-box second harmonic differs from the shorter-box three-wave prediction by about $1.39$ times $10^{-4}$ at $sigma=0.024$ and $1.11$ times $10^{-4}$ at $sigma=0.021$. The observed variations are $3.89$ times $10^{-5}$ and $9.36$ times $10^{-5}$. This comparison still combines a changed box and momentum.

🟠 [Next] Use a common physical momentum across boxes, for example harmonic 3 at $L_x=4.2$ and harmonic 4 at $L_x=5.6$. Increase the fixed-box cutoff lever arm and independently resolve the clock momentum dependence. No coefficient from this comparison is applied to the held-volume sphere, so cancellation of $r^4$ including the state and constraint variations remains unresolved.

### Matched physical momentum across longitudinal boxes

🟢 [Done] Added a physical-momentum comparison in [matched_wave_comparison.py](experiments/matched_wave_comparison.py). For the pure action, harmonic 3 on $L_x=4.2$ and harmonic 4 on $L_x=5.6$ have identical $q=2\pi\,3/4.2$. Both transverse lengths and proper-time bands stay fixed. The test compares the common-reference responses and their Einstein-free combination $(C+3S)/q^4$. At this matched momentum a difference between the two regulated responses measures longitudinal box dependence, including the finite-volume zero-sector prescription.

🟢 [Done] Extended the mixed insertion to arbitrary resolved harmonics. At curvature order $j$ it retains the discrete Fourier transfers $0,\pm h,\ldots,\pm jh$ modulo the lattice size. At second order in curvature a closed contribution to the trace visits only the starting momentum and its neighbors displaced by $\pm h$. A factorized second-harmonic block agrees with the full block, and the normalization uses the physical momentum and four-volume. The mixed comparison matches harmonic 1 at $L_x=1.8$ to harmonic 2 at $L_x=3.6$ at fixed proper-time band $[0.021,0.042]$. Both orientations are required.

For the matched conformal wave, both boxes pass all numerical checks at both bands. The longer-minus-shorter common-reference responses are $-0.03783116$ at $sigma=0.024$ and $-0.03083834$ at $sigma=0.021$. The corresponding combined observed refinement shifts are $0.00811461$ and $0.00522716$. Hence the conformal response has a resolvable longitudinal-box dependence at fixed momentum in the regulated calculation. This comparison has yet to combine the conformal and shear responses.

🟢 [Done] Extended the fixed $L_x=1.8$ mixed sequence to $[0.018,0.036]$. Both orientations pass the 25-to-29-point, transverse 8-to-12, and quadrature checks. Their nine-node integrals are $2.477970861532$ and $3.024137303398$. The projections are approximately $(0.000985112,-0.000533741)$, with observed shifts $(1.57$ times $10^{-7},9.40$ times $10^{-7})$. Linear fits to all five bands and the shortest two give $(0.00083241,-0.00040480)$ and $(0.00078667,-0.00022855)$ respectively. The longer cutoff sequence does not remove the fit-range sensitivity.

🟢 [Done] All matched-momentum pure probes pass numerical refinement. At $q=4.487989505$ the longer-minus-shorter Einstein-free differences are $-1.11215$ times $10^{-4}$ and $-8.95990$ times $10^{-5}$ at $sigma=0.024$ and $0.021$, respectively. Their combined observed shifts are $5.93854$ times $10^{-5}$ and $3.63384$ times $10^{-5}$. Consequently the box dependence survives in the curvature-sensitive combination with the Einstein term eliminated. This fixed-momentum result includes the zero-sector convention.

🟢 [Done] Both matched-momentum mixed orientations on $L_x=3.6$ pass the 41-to-45-point, transverse 8-to-12 and quadrature checks. At $q=3.490658504$ and $sigma=0.021$, the longer-minus-shorter shifts in the two projections are $(3.74003$ times $10^{-5},-1.26029$ times $10^{-4})$. The corresponding propagated refinement shifts are $(2.16306$ times $10^{-7},1.29737$ times $10^{-6})$. This is longitudinal-box dependence at exactly the same external momentum in the regulated mixed calculation. It is independent of the earlier comparison in which both the box and the wave number changed.

🟢 [Done] Extended the pure comparison to the same three lower cutoffs $0.028,0.024,0.021$ at each fixed box length. The new $L_x=5.6$ band passes on 41 and 45 points, transverse bounds 8 and 12, and the two quadratures. With the common volume reference and the two-wave momentum fit:

| Longitudinal box | Cutoff fit | Scaled Einstein | Scalar squared | Ricci squared |
|---:|---|---:|---:|---:|
| 4.2 | Three bands | 0.01185119 | -0.00006021 | -0.00159527 |
| 4.2 | Two shortest | 0.01185337 | -0.00003687 | -0.00165919 |
| 5.6 | Three bands | 0.01185880 | -0.00016711 | -0.00127801 |
| 5.6 | Two shortest | 0.01185961 | -0.00007188 | -0.00155251 |

At $L_x=5.6$ the propagated observed shifts for the three-band fit are $(0.00001318,0.00034297,0.00094886)$. The Einstein projection is consistent across the fit ranges, while the higher-curvature projections are unresolved at that precision. The longer mixed box is matched at one cutoff only. The five-band mixed extrapolation for the short box remains fit-range dependent.

🟠 [Next] Repeat the matched mixed comparison across cutoff bands on both boxes and independently control the residual box dependence of the pure coefficients. Determine the counterterm set before using it in the state- and constraint-inclusive fixed-generalized-volume entropy. The numerical matching reported here does not establish $r^4$ cancellation.

### Matched-band zero-sector diagnostics

🟢 [Done] Repeated the matched pure comparison after restoring the global zero sector in the differentiated traces. Both conventions use the same full flat volume reference. The original Einstein-free differences at $\sigma=0.024,0.021$ are $-1.11215$ and $-0.89599$, respectively, in units of $10^{-4}$. With the sector restored the differences are $+6.46$ times $10^{-7}$ and $-3.75$ times $10^{-7}$. These are below the coarse-to-fine shifts of $5.94$ and $3.63$ times $10^{-5}$ in the restored responses. Thus the zero-sector exclusion explains the resolved pure box dependence to the present precision. This is a diagnostic on heat traces and does not change the physical clock prescription. Reproduce using [matched_wave_comparison.py](experiments/matched_wave_comparison.py) with the pure comparison and zero-sector diagnostics.

At fixed box length and fixed external harmonic, removing a finite-dimensional global sector changes the leading heat trace by a rank term. Its curvature and clock amplitude derivatives vanish at $s=0$ while the rank stays fixed. In the finite lattice calculation the remaining change is $O(s)$ at short proper time. At the derivative orders used here the changed zero-sector contributions transfer only finitely many multiples of the external momentum. The diagnostic removes a finite-band infrared effect without assigning a new prescription to the physical ball.

The same infrared diagnostic on the two lower harmonics gives the following two-band cutoff intercepts with a common volume reference:

| Longitudinal box | Restored scaled Einstein | Restored scalar squared | Restored Ricci squared |
|---:|---:|---:|---:|
| 4.2 | 0.01187579 | -0.00006698 | -0.00153792 |
| 5.6 | 0.01187551 | -0.00009024 | -0.00146966 |

The Einstein intercepts agree more closely than in the projected calculation. The higher-curvature differences are small relative to the previous numerical variation propagated through the same two-band fit. With two bands and two momenta neither the higher momentum remainder nor the short-time tail is controlled. [Restored-sector cutoff diagnostic](experiments/matched_wave_comparison.py).

🟢 [Done] Completed the equal-momentum mixed comparison in both boxes at both cutoffs. The new $L_x=3.6$ band passes the 41-to-45-point, transverse, and quadrature checks. The two-projection results are:

| Lower proper time | $L_x=1.8$: $RX$, Ricci–clock | $L_x=3.6$: $RX$, Ricci–clock |
|---:|---:|---:|
| 0.024 | $(0.00104872,-0.000624574)$ | $(0.00109699,-0.000789183)$ |
| 0.021 | $(0.00101819,-0.000584605)$ | $(0.00105559,-0.000710634)$ |

The raw same-momentum box differences exceed the propagated numerical shifts in both bands. The magnitude of the box difference falls at the shorter band. The projected two-band cutoff intercepts are approximately $(0.00080446,-0.00030482)$ and $(0.00076577,-0.00016079)$. Their difference is substantial for the Ricci–clock projection.

🟢 [Done] Restored the zero sector in both mixed bands at matched momentum. The raw zero-sector changes of the integrated traces agree between the two boxes to roundoff for each orientation. After volume normalization and restoration, the largest remaining same-momentum difference in the two mixed projections is $1.67$ times $10^{-9}$ at $sigma=0.024$ and $1.90$ times $10^{-10}$ at $sigma=0.021$. Both are far below the numerical shifts observed in the primed responses. The restored two-band intercepts agree across boxes, approximately $(0.00072705,-0.00001676)$. This agreement tests finite volume at one momentum. It does not test the cutoff fit over a wider range or resolve the momentum dependence of either mixed coefficient. The projected-to-restored correction is diagnostic and does not insert a new clock state.

🟠 [Next] Extend the restored common-reference comparison across cutoff and momentum ranges, especially at lower external momentum. The ultraviolet coefficients and the matched constraint and state variations remain to be fixed. None of these diagnostic coefficients has been applied to the held-volume sphere; $r^4$ cancellation remains undetermined.

### Restored short-cutoff and lower-momentum comparison

🟢 [Done] Implemented [restored_short_cutoff.py](experiments/restored_short_cutoff.py). It compares pure responses on the fixed $L_x=5.6$ box over the lower cutoffs $0.024,0.021,0.018$ using longitudinal points 53 and 57 for the shortest band. The corresponding restored mixed comparison uses $L_x=2.4$ at $0.021$ and $0.018$ and retains $L_x=1.8$ as a higher-momentum control. The two momenta differ by a factor of $3/4$. Both the projected band check and the independently checkpointed zero-sector correction are recorded. The reported numerical shifts are those of the raw grid test, propagated through the restored fit; they do not bound extrapolation error.

At the higher-momentum reference $L_x=1.8$, the zero-sector-restored mixed coefficient pair at $sigma=0.018$ is approximately $(0.00104078,-0.00071893)$. Using $0.024,0.021,0.018$ gives a linear intercept $(0.000727333,-0.000014428)$, compared with $(0.000727563,-0.000012503)$ from the two shortest bands. The combination $c_{RX}+c_{mathrm{RicTT}}/2$ has intercepts $0.000720119$ and $0.000721312$, respectively. The low-momentum comparison is still needed before interpreting this apparent cutoff stability.

For the fundamental conformal wave at $L_x=5.6$, the shortest-band responses are $2.34983411717$ at 53 points and $2.34969419803$ at 57 points before the common volume correction. On the finer grid the 8-to-12 transverse change is about $1.71$ times $10^{-5}$. The longitudinal, transverse and quadrature comparisons pass for this response.

The zero-sector correction itself is numerically independent of the large longitudinal grids in the tested channels. The pure correction at $L_x=5.6$, $sigma=0.018$ reproduces the 57-point result on 17 points for both harmonics and both probes, to about $1.1$ times $10^{-15}$ absolute. The mixed correction at $L_x=2.4$, $sigma=0.021$ reproduces the 33-point result on 9 points in both orientations to $1.3$ times $10^{-15}$. This supports using the raw-grid refinement shifts as the dominant numerical contribution in those restored comparisons, without changing the grid needed for the full heat trace.

🟢 [Done] Both low-momentum mixed orientations at $L_x=2.4$ and $[0.018,0.036]$ pass longitudinal, transverse and quadrature refinement. With the zero sector restored, linear extrapolations to zero momentum at the two cutoffs give $(0.000728651,-0.000008110)$ at $0.021$ and $(0.000729341,-0.000005898)$ at $0.018$. A subsequent two-cutoff linear intercept is $(0.000733479,+0.000007376)$ with corresponding propagated observed shifts $(0.000006937,0.000041572)$. The Ricci–clock estimate is compatible with zero at this precision. The momentum extrapolation uses two distinct boxes, assumes residual unprojected box effects are negligible, and has no third-momentum holdout.

The fundamental pure Einstein-free projection, with the sector restored, is $-0.01510661$, $-0.01508339$, and $-0.01508823$ in the three bands. The differences are smaller than the propagated grid shifts. Its two independent invariants still require the second harmonic.

Both conformal waves pass longitudinal, transverse and quadrature refinement at the shortest band. With the common volume reference, the restored conformal two-wave estimates of $\sigma c_R$ are $0.01187273359$, $0.01187308071$, and $0.01187325470$ at $\sigma=0.024,0.021,0.018$. Their propagated raw-grid shifts are $1.40$ times $10^{-7}$, $1.11$ times $10^{-6}$, and $1.19$ times $10^{-6}$.

🟢 [Done] Both harmonics of both pure probes pass the numerical checks on the 53- and 57-point grids at $[0.018,0.036]$. Restoring the zero sector and applying the common volume reference gives:

| Lower proper time | Scaled Einstein | Scalar squared | Ricci squared |
|---:|---:|---:|---:|
| 0.024 | 0.01187273359 | -0.00003425976 | -0.00161961173 |
| 0.021 | 0.01187308071 | -0.00004125777 | -0.00160086812 |
| 0.018 | 0.01187325470 | -0.00004383839 | -0.00159505987 |
| Three-band linear intercept | 0.01187484694 | -0.00007331053 | -0.00151924841 |
| Two-shortest-band intercept | 0.01187429866 | -0.00005932208 | -0.00156021036 |

The propagated shifts for the three-band extrapolation are $(0.000005365,0.000191201,0.000530828)$. Removing the global sector effect makes the Einstein scale exceptionally stable and the two cutoff intercepts compatible. The scalar-squared shift still exceeds its estimated magnitude, and the Ricci-squared uncertainty remains substantial. The two-wave fit does not independently test higher powers of momentum.

🟠 [Next] Add an independent low momentum for the restored mixed fit and reduce the pure low-wave numerical errors before accepting the ultraviolet counterterm set. No diagnostic coefficient here is used to subtract the sphere. Cancellation of the fixed-generalized-volume $r^4$ term including constraints and state is still undetermined.

### Paired refinement and third mixed momentum

🟢 [Done] Added signed longitudinal, transverse, and quadrature refinement differences in [curvature_band_matching.py](experiments/curvature_band_matching.py). Propagating each simultaneous change through the pure projection keeps the observed cancellations between conformal and shear responses and between harmonics on the same grid. Summing magnitudes only after this propagation preserves the distinction between observed paired changes and the older independent-response variation. The three-band restored pure intercepts remain $(0.01187485,-0.00007331,-0.00151925)$. Their paired observed shifts are $(0.000003601,0.000022329,0.000068691)$, versus $(0.000005365,0.000191201,0.000530828)$ with independent-response propagation. These comparisons do not bound the cutoff or momentum remainder.

🟢 [Done] Implemented [mixed_momentum_holdout.py](experiments/mixed_momentum_holdout.py). It compares the original two low momenta with an independent fundamental at $L_x=3.0$ in $[0.018,0.036]$. The third momentum is $2\pi/3.0$. The code propagates the measured numerical shifts through both a linear prediction from the first two momenta and a quadratic fit to all three. The third zero-sector correction agrees between 9 and 13 points in both orientations.

The same accounting is available for the mixed orientations, whose quadrature shifts are nearly equal before subtraction. In the previous joint two-momentum, two-cutoff intercept the Ricci–clock estimate $+7.38$ times $10^{-6}$ has a paired observed shift of $4.98$ times $10^{-8}$, rather than the independent-response sum $4.16$ times $10^{-5}$. The value therefore exceeds this particular numerical diagnostic. Its sensitivity to the momentum and cutoff fits must be tested separately, and the paired shifts are not a total error bar.

🟢 [Done] Both third-wave orientations pass the longitudinal, transverse, and quadrature checks. From 37 to 41 points the nine-node integrals change from $1.393242594227$ to $1.393242504461$ in the spatial orientation and from $1.485398128938$ to $1.485398036787$ in the temporal orientation.

At fixed proper-time band the restored third-wave residual relative to the two-momentum linear prediction is $(4.763	imes10^{-7},1.379	imes10^{-6})$ in $(RX,mathrm{Ricci!-!clock})$ order. The paired observed shifts are $(6.145	imes10^{-7},5.258	imes10^{-9})$. The independent-response shifts are $(6.145	imes10^{-7},3.682	imes10^{-6})$. Fitting a quadratic in $q^2$ to all three momenta changes the Ricci–clock intercept from $-5.898	imes10^{-6}$ to $+8.552	imes10^{-8}$. The quadratic uses all three data points, and the third point changes both momentum and box length. These values establish sensitivity to the extrapolation and leave the ultraviolet coefficient undetermined.

🟢 [Done] Added `--matched-box` and `--two-bands` to [mixed_momentum_holdout.py](experiments/mixed_momentum_holdout.py). The volume control compares the fundamental in $L_x=3$ with harmonic two in $L_x=6$ at the same $q=2\pi/3$ and proper-time band. The second mode repeats the three-wave test at $[0.021,0.042]$ and compares two-band cutoff intercepts obtained with the two momentum fits. Both diagnostics propagate observed refinement shifts.

The zero-sector correction for the matched wave agrees across the 9- and 13-point calculations and scales inversely with longitudinal volume. In the short band it is $(-3.549\times10^{-5},1.111\times10^{-4})$ at $L_x=3$ and $(-1.774\times10^{-5},5.556\times10^{-5})$ at $L_x=6$. The full-trace comparison restores the corresponding correction in each box before forming their difference.

🟢 [Done] Replaced the dense longitudinal Fourier conjugation in the mixed insertion with orthonormal FFTs along the bra and ket site axes. The mixed heat derivatives agree with the dense reference within $6.9\times10^{-15}$ in representative spatial and temporal blocks, including harmonic two.

🟢 [Done] Both orientations pass longitudinal (37 to 41 points), transverse (8 to 12), and quadrature refinement for $[0.021,0.042]$. The third-wave residuals in $(RX,\mathrm{Ricci\!-!clock})$ order are $(5.962\times10^{-7},1.899\times10^{-6})$, with paired observed variations $(3.253\times10^{-7},7.085\times10^{-10})$. Thus the Ricci–clock discrepancy recurs in both bands. The two-band Ricci–clock cutoff intercept changes from $+7.376\times10^{-6}$ with the linear two-momentum fit to $-1.866\times10^{-7}$ with the quadratic three-momentum fit. The latter has an observed paired refinement variation of $1.284\times10^{-7}$. The two time bands determine a line exactly, and the momentum fit still combines different box lengths, so these intercepts are diagnostics.

🟢 [Done] Both orientations in the doubled box pass the 65-to-73-point longitudinal, transverse, and quadrature checks. The restored differences $L_x=6$ minus $L_x=3$ change from $(1.104\times10^{-8},-1.275\times10^{-9})$ at 65 points to $(9.893\times10^{-11},-8.271\times10^{-12})$ at 73 points. The summed paired observed variations are $(5.143\times10^{-7},4.895\times10^{-9})$. For the Ricci–clock channel the box difference and its observed paired variation are both below the short-band third-wave residual of $1.379\times10^{-6}$. This controls the box-length change at the tested momentum and band.

### Independent cutoff and momentum holdouts

🟢 [Done] Extended [mixed_momentum_holdout.py](experiments/mixed_momentum_holdout.py) with `--three-bands` and `--fourth-wave`. The added proper-time band is $[0.024,0.048]$ at the same three physical momenta. The additional fundamental at $L_x=3.6$ gives $q=2\pi/3.6$. Zero-sector corrections for the new rows agree between 9 and 13 points in each orientation.

Predict the third band from a linear fit in the two shorter lower cutoffs at fixed momenta. Predict the fourth wave from a quadratic in $q^2$ at each fixed band. Compare the holdout residuals with measured numerical refinements. Compare the inferred intercepts with and without each added data point. The fourth wave changes longitudinal volume along with momentum. The earlier matched-wave box control applies at $q=2\pi/3$ and the shortest band.

🟢 [Done] The third band passes longitudinal, transverse, and quadrature refinement for the three fixed momenta. In decreasing momentum order the finite-momentum Ricci–clock holdout residuals are $(6.080\times10^{-7},1.708\times10^{-7},5.777\times10^{-8})$. Each exceeds its paired observed variation of about $2.9\times10^{-9}$. At zero momentum the Ricci–clock residual becomes $-3.693\times10^{-9}$ with paired variation $2.660\times10^{-8}$ after the three-wave projection. The short-pair linear, all-band linear, and all-band quadratic Ricci–clock cutoff intercepts are $-1.866\times10^{-7}$, $-1.749\times10^{-7}$, and $-2.642\times10^{-7}$ respectively. The quadratic intercept's paired variation is $6.871\times10^{-7}$. These are numerical diagnostics. The finite-momentum cutoff curvature and the propagated variation of the quadratic intercept limit inference about the divergence.

🟢 [Done] The fourth wave passes longitudinal (45 to 49 points), transverse, and quadrature checks in all three bands. The $RX$ residual is inside the observed refinement variation in every band.

| Lower cutoff | Fourth-wave Ricci–clock residual | Paired variation | Independent variation |
| ---: | ---: | ---: | ---: |
| 0.018 | -1.072e-8 | 6.986e-9 | 5.848e-6 |
| 0.021 | -1.660e-8 | 9.447e-10 | 2.633e-6 |
| 0.024 | -2.415e-8 | 2.449e-9 | 2.379e-6 |

The same-sign Ricci–clock residuals exceed the paired numerical variations and are smaller than the independent-response sums. At zero momentum the all-band linear cutoff estimate changes from $-1.749\times10^{-7}$ with three waves to $+5.966\times10^{-8}$ with four. The four-wave quadratic cutoff estimate is $-3.453\times10^{-7}$ with paired numerical variation $1.609\times10^{-6}$. The fourth momentum still needs a matched-volume control, and three bands fix a quadratic in the cutoff without an independent validation point.

🟢 [Done] Added a fourth-wave matched-box diagnostic at $q=2\pi/3.6$ and $[0.024,0.048]$. It compares the fundamental in $L_x=3.6$ with harmonic two in $L_x=7.2$. Independent zero-sector calculations at 9 and 13 points agree in both boxes. The doubled-volume correction is $(-2.637\times10^{-5},8.230\times10^{-5})$, half the original-box correction to within $2.2\times10^{-18}$.

🟢 [Done] Added signed propagation of simultaneous longitudinal, transverse, and quadrature refinements through the momentum and proper-time fits. For the four-wave quadratic cutoff estimate the Ricci–clock shifts in that order are $(-5.468\times10^{-10},-4.510\times10^{-8},8.065\times10^{-9})$. The orientation-paired sum allowing separate changes at every fit point remains $1.609\times10^{-6}$. These two summaries describe the observed refinement patterns and leave momentum and cutoff model uncertainty open.

🟢 [Done] Factorized the transverse Gaussian moments into one-dimensional sums and added configurable cap pairs to [short_mixed_quadrature.py](experiments/short_mixed_quadrature.py). The factorization agrees with explicit transverse enumeration through cap 16. At 9 longitudinal sites in the original fourth-wave box, the largest pointwise cap-10-to-12 changes over the shortest band are about $2.2\times10^{-6}$ in both orientations. The cap-12-to-16 changes are about $1.6\times10^{-10}$. The small-grid comparison tests tail sensitivity and still requires confirmation on the production grids.

🟢 [Done] Both doubled-box orientations pass longitudinal (65 to 73 points), transverse, and quadrature refinement. The restored differences $L_x=7.2$ minus $L_x=3.6$ in $(RX,\mathrm{Ricci\!-!clock})$ order are $(5.322\times10^{-10},-5.290\times10^{-11})$. The orientation-paired variations summed across boxes are $(2.439\times10^{-7},6.729\times10^{-9})$. Both the Ricci–clock box difference and its paired variation are below the magnitude of the fourth-wave residual $2.415\times10^{-8}$ at the tested band. The independent-response variation is $1.457\times10^{-6}$. This comparison controls box length only at this momentum and band to the resolution of the paired checks.

### Production transverse tails and the shorter cutoff holdout

🟢 [Done] Added [mixed_uv_refinement.py](experiments/mixed_uv_refinement.py) for cap-12-to-16 comparisons on the original production grids and for the independent band $[0.015,0.030]$ at all four original physical momenta. The driver reuses the same operator insertions across multiple time grids and retains separate quadrature and checkpoint data for each band. Grouped traces agree with separate evaluations in the small-grid reference.

The new band is held out of the three-band quadratic fit. The analysis reports the pointwise-in-momentum residual, its zero-momentum projection, and the changes in cutoff intercepts under linear, quadratic, and cubic fits. The sign and size of an intercept must be interpreted alongside the measured refinement variations and the changes across fit choices.

🟢 [Done] Applied the existing finite Fourier-transfer trace to the projected zero-transverse-momentum block. The change of basis uses the same mean-zero subspace as the original operator, and each closed curvature-order-two path visits only its starting mode and the two adjacent probe transfers. Grouped traces agree with the original full exponential within $1.8\times10^{-15}$ in tests covering both orientations and harmonics one and two.

🟢 [Done] Verified the cap-12-to-16 comparison at all four momenta and in both orientations on production grids. The largest pointwise trace change is $5.755\times10^{-8}$ in the new shortest band and $1.875\times10^{-10}$ across the three earlier bands. In the shortest band the cap change alters the restored $RX$ and Ricci–clock projections by at most $1.721\times10^{-12}$ and $8.023\times10^{-15}$, respectively. The new band passes longitudinal and quadrature refinement at all four momenta.

At fixed momenta, the fourth-band Ricci–clock residuals against the quadratic cutoff fit to the earlier bands range from $4.294\times10^{-9}$ to $1.487\times10^{-8}$. Their orientation-paired observed variations are at most $1.320\times10^{-9}$. After the four-wave momentum projection the residual is $1.523\times10^{-8}$ with observed variation $2.621\times10^{-8}$. The four-band, four-wave Ricci–clock cutoff intercepts for linear, quadratic, and cubic fits are $+3.174\times10^{-8}$, $-1.556\times10^{-7}$, and $+5.077\times10^{-7}$. The corresponding observed variations are $3.357\times10^{-8}$, $1.983\times10^{-7}$, and $1.058\times10^{-6}$. These are fit diagnostics rather than total uncertainties. For the four-band quadratic intercept the simultaneous Ricci–clock changes are $-1.596\times10^{-8}$ from longitudinal refinement, $-1.014\times10^{-13}$ from the cap increase, and $+4.207\times10^{-9}$ from quadrature refinement.

### Separate quadrature from longitudinal refinement

🟢 [Done] Added nested Romberg integration to [mixed_uv_refinement.py](experiments/mixed_uv_refinement.py). It reuses the nine production time nodes and recomputes the zero-sector correction with the same quadrature. For the four-wave four-band quadratic Ricci–clock cutoff fit, the separately propagated observed shifts decrease from $1.983\times10^{-7}$ to $1.017\times10^{-7}$, while the intercept changes from $-1.556\times10^{-7}$ to $-1.553\times10^{-7}$. The simultaneous longitudinal and quadrature changes in the Romberg fit are $-1.521\times10^{-8}$ and $1.030\times10^{-9}$. The earlier-band longitudinal differences still use the stored Simpson comparisons. These diagnostics measure observed changes under the stated refinements.

The Romberg all-band Ricci–clock intercepts remain sensitive to fit degree. The four-wave linear, quadratic, and cubic intercepts are $+3.165\times10^{-8}$, $-1.553\times10^{-7}$, and $+5.071\times10^{-7}$. Reduced quadrature variation leaves this fit dependence visible.

🟢 [Done] At the lowest momentum and shortest band, verified the overlap of the 9- and 17-node traces at 49 longitudinal points and ran both orientations at 53 points. With Romberg quadrature and the matching zero-sector correction, the Ricci–clock projection changes by $5.267\times10^{-13}$ from adding time nodes and by $2.879\times10^{-12}$ from refining the longitudinal grid. Substituting the refined row shifts the four-wave, four-band quadratic cutoff intercept by $3.330\times10^{-10}$. The measured change is small compared with the spread across fit degrees.

🟢 [Done] Rank individual rows by their observed contributions to the quadratic intercept variation. The largest remaining longitudinal contribution is at $L_x=3$, $\sigma=0.015$ and is $3.335\times10^{-8}$. The $L_x=3$, $\sigma=0.024$ row gives a quadrature contribution of $1.604\times10^{-8}$. The initial ranking still includes the older $L_x=3.6$ grid pair, for which the independent refinement is reported above.

### Audit of ultraviolet matching and the sphere test

🟢 [Done] At $L_x=3$, refined the longitudinal grid from 41 to 45 points in $[0.015,0.030]$ and the time quadrature from 9 to 17 nodes in $[0.024,0.048]$. Both orientations pass the refinement checks, and the denser time grid reproduces the shared nodes. With matched zero-sector corrections, the changes in $(RX,\mathrm{Ricci\!-\!clock})$ are $(-2.621\times10^{-11},+2.281\times10^{-12})$ and $(-3.123\times10^{-10},-1.942\times10^{-12})$, respectively.

🟢 [Done] Refit all four waves and four bands with these rows and the previously verified $L_x=3.6$ refinement. The Ricci–clock cutoff intercepts are $+3.163\times10^{-8}$, $-1.551\times10^{-7}$, and $+5.066\times10^{-7}$ at degrees one, two, and three. The paired variation propagated independently across rows for the quadratic fit decreases to $3.461\times10^{-8}$. The held-out shortest-band residual after the four-wave momentum projection is $1.520\times10^{-8}$, compared with a propagated observed variation of $6.622\times10^{-9}$. The refinements preserve the model dependence. Reproduce with `mixed_uv_refinement.py --analyse --quadrature romberg --refined-fit` and the production checkpoint directory.

The accumulated probes provide useful checks of the discretized trace, of the volume reference, and of individual numerical refinements. The extraction of a local Wilson coefficient needs additional evidence. For the four-wave, four-band quadratic estimate, the sums of absolute momentum and cutoff intercept weights are $21.21$ and $41.00$. Their product $869.64$ is the amplification for arbitrary uniform per-row errors. Signed paired changes can be much smaller, and they test only the simultaneous refinements actually performed. Moreover, a function proportional to $\prod_j(\sigma-\sigma_j)$ vanishes at the measured lower cutoffs $\sigma_j$ and changes the extrapolated constant. An independently justified short-time remainder or an analytic coefficient is therefore needed.

🟠 [Next] Derive the local short-time expansion of the complete gauge-fixed metric, clock, and ghost operator with its measure and contour. Verify the relevant principal symbol and show which power terms survive subtraction. For a projected kernel with a local constant term $k_0$ and bounded $O(s)$ remainder, the dyadic integral $B(\sigma)=\int_\sigma^{2\sigma}k(s)\,ds/s$ approaches $k_0\log 2$. This links the band diagnostic to the logarithmic divergence only after lower powers, operator mixing, and reference terms are controlled. The exact relation $\partial_{\log\sigma}B=k(2\sigma)-k(\sigma)$ gives a check on the running from endpoint traces without a time quadrature. Check the projected kernel directly at shared proper times and check the analytic coefficient against held-out regulated data. The standard Laplace-type result provides a benchmark. [Vassilevich, heat-kernel expansion and one-loop divergences](https://arxiv.org/abs/hep-th/0306138)

🟢 [Done] Evaluated the restored mixed kernel before integration in [mixed_kernel_endpoints.py](experiments/mixed_kernel_endpoints.py). Overlapping bands agree at identical proper times, including points recomputed on different production grids. At $s=0.015$ the measured Ricci–clock ratio $k(s,q)/(sq^2)$ ranges from $-0.0033184$ to $-0.0032992$ over the four momenta. This motivates testing a short-time, finite-momentum correction proportional to $sq^2$. It does not determine the local constant.

The exact endpoint derivative of the shortest band, extrapolated in momentum, is $1.464\times10^{-7}$ with three waves and $2.763\times10^{-9}$ with four. In the longest band it is $1.996\times10^{-7}$ and $-3.285\times10^{-7}$, respectively. Thus strong momentum-model sensitivity is present even before time quadrature. The shortest-band endpoint changes propagated from substituting the refined rows are at most $1.101\times10^{-9}$ in the four-wave projection.

On a periodic smooth background, integration by parts relates $\int R_{\mu\nu}\nabla^\mu T\nabla^\nu T$ to $\int[(\Box T)^2-(\nabla_\mu\nabla_\nu T)^2]$. Fix the bulk basis and track the associated total derivative separately on the replica geometry.

🟢 [Done] Checked the independent bulk basis $(RX,R_{\mu\nu}T^\mu T^\nu,(\Box T)^2)$ for the constant-winding conformal probes in [mixed_invariant_rank.py](experiments/mixed_invariant_rank.py). Normalized by the integrated squared conformal gradient and the squared winding, the parallel and transverse rows are $(-6,0,4)$ and $(-6,-2,0)$. Their null direction is $(2,-6,3)$. The flat clock wave adds the independent row $(0,0,1)$ after its own normalization, giving determinant $12$. If its coefficient is $c_{\Box}$, the two curved-only projections give $c_{RX}-2c_{\Box}/3$ and $c_{\rm Ric}+2c_{\Box}$. The existing flat-wave continuum form factor has zero $q^2$ coefficient in the specified gauge and starts at $-sq^4/60$ after the homogeneous subtraction. This controls the flat bulk combination for that operator. The full mixed short-time coefficient and the replica total derivative remain open.

🟢 [Done] Implemented the transverse physical-period comparison using the same momentum polynomial with rescaled Gaussian moments. Fractional-momentum insertions agree with the rescaled polynomial in both orientations. At fixed $L_x=3$, $q=2\pi/3$, and 41 longitudinal points, changing all three transverse periods from $1.8$ to $2.4$ changes the Ricci–clock endpoint by $-4.272\times10^{-17}$ at $s=0.015$ and by $+3.351\times10^{-7}$ at $s=0.048$. The $RX$ change at $s=0.048$ is $+3.916\times10^{-6}$. The cap tests at both periods agree to floating-point precision at these endpoints. The original-period traces reproduce the production checkpoints. This measures a finite transverse-volume effect in the longer-time data at the tested wave. An all-wave infinite-volume extrapolation is still needed.

### Transverse continuum at fixed longitudinal momentum

🟢 [Done] Added the analytic Gaussian moments and [mixed_transverse_continuum.py](experiments/mixed_transverse_continuum.py). For dimensionless transverse momentum $p=k_\perp/w$ with $w=2\pi/1.8$, the one-dimensional moments are $\Gamma(j+1/2)/(sw^2)^{j+1/2}$. Products and binomial expansions generate the two- and three-dimensional moments of the same polynomial used in the periodic trace. A periodic sum with common transverse period $P$ is multiplied by $(1.8/P)^3$ before comparing to the integral. The periodic comparison restores the global sector, whose isolated contribution per transverse volume vanishes in the continuum. Independent one-dimensional quadrature and normalized periodic Gaussian moments verify the formula.

🟢 [Done] Verified all four waves and four bands in both orientations at transverse periods $1.8$, $2.4$, $3.6$, and $4.8$. The maximum projected Ricci–clock pointwise discrepancies from the transverse continuum, over all waves and time nodes, are $3.387\times10^{-7}$, $2.037\times10^{-12}$, $2.353\times10^{-16}$, and $2.819\times10^{-16}$, respectively. The cap pairs agree at each period. The continuum longitudinal grid comparisons and 9-to-17-node quadrature checks pass. Reproduce the fit with `mixed_transverse_continuum.py --analyse` and the production checkpoint directory.

| Cutoff fit degree | Four-wave transverse-continuum $RX$ intercept | Four-wave finite-period Ricci–clock intercept | Four-wave transverse-continuum Ricci–clock intercept | Observed Ricci–clock refinement variation |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 7.315758e-4 | +3.167e-8 | -5.915e-9 | 9.865e-11 |
| 2 | 7.315580e-4 | -1.553e-7 | +5.681e-9 | 5.591e-10 |
| 3 | 7.315785e-4 | +5.073e-7 | -2.876e-9 | 2.534e-9 |

The transverse continuum removes the large negative long-band endpoint running seen at period $1.8$. For the four-wave projection on $[0.024,0.048]$ it changes from $-3.285\times10^{-7}$ to $+1.847\times10^{-8}$. After transverse decompactification, the shortest-band Ricci–clock holdout residual is $-1.965\times10^{-10}$ with observed variation $4.536\times10^{-11}$. The remaining cutoff-fit spread and the disagreement of the three- and four-wave extrapolations preclude a matched Ricci–clock coefficient. The $RX$ value near $7.316\times10^{-4}$ is a stable scale in this diagnostic.

### Matched longitudinal boxes in the transverse continuum

🟢 [Done] Added a matched-box mode to [mixed_transverse_continuum.py](experiments/mixed_transverse_continuum.py). It holds the physical momentum fixed when changing from the fundamental in $L_x=1.8$ or $3.6$ to harmonic two in $L_x=3.6$ or $7.2$. It uses the same transverse continuum, 17-node proper-time grids, and four bands in both boxes. The analysis replaces the two matched rows of the four-wave fit without changing its momenta, and reports the separate contribution of each replacement to the cutoff intercept.

🟢 [Done] Added a radial integration path for matched-box traces. The response quadratic in the winding direction has scalar and rank-two dependence under transverse rotations. For a transverse winding the angular average is obtained at $p_t^2=|p|^2/3$. Four radial samples determine the cubic in $|p|^2$, and an independent angular check uses the axial and perpendicular probes. On a test grid in the doubled box the radial and full Gaussian integration paths agree within $8.0\times10^{-13}$ in both orientations.

🟢 [Done] At the highest physical momentum $q=2\pi/1.8$, both orientations in the doubled box pass the 49-to-57 lattice and 9-to-17-node quadrature checks in all four bands. The Ricci–clock integrated difference $L_x=3.6$ minus $L_x=1.8$ grows from $8.780\times10^{-15}$ at $\sigma=0.015$ to $2.307\times10^{-10}$ at $\sigma=0.024$. At the longer band the separate-box refinement variation is $1.667\times10^{-14}$. The change at this fixed physical momentum is a longitudinal finite-volume effect. Substituting the highest-wave row changes the quadratic cutoff intercept by $-4.232\times10^{-10}$.

🟢 [Done] At the lowest physical momentum $q=2\pi/3.6$, both orientations pass the band checks in the doubled box. The longer bands use the 73-to-81 lattice comparison, and the two shorter bands use 81-to-89. At $\sigma=0.015$ the Ricci–clock band difference $L_x=7.2$ minus $L_x=3.6$ is $-2.845\times10^{-10}$ with a separate-box refinement variation of $1.031\times10^{-8}$. In all four bands the difference is below the observed refinement variation. The tested resolution therefore leaves the magnitude of the low-momentum longitudinal finite-volume effect unresolved.

🟢 [Done] Refit the four waves and four bands with both matched-wave substitutions. The Ricci–clock linear, quadratic, and cubic cutoff intercepts are $-1.073\times10^{-8}$, $-2.163\times10^{-8}$, and $-1.301\times10^{-7}$. The corresponding propagated observed variations are $1.835\times10^{-7}$, $1.102\times10^{-6}$, and $5.652\times10^{-6}$. For the quadratic fit, the highest- and lowest-wave substitutions change the intercept by $-4.232\times10^{-10}$ and $-2.689\times10^{-8}$ respectively. The stronger influence of the lowest wave comes with larger longitudinal grid sensitivity. Reproduce using `mixed_transverse_continuum.py --analyse --matched` with the production checkpoint directory.

### Independent local expansion of the mixed operator

🟢 [Done] Implemented [mixed_local_expansion.py](experiments/mixed_local_expansion.py). The calculation starts from the gauge-fixed metric–clock Fourier vertices with the trace contour already applied. The mixed insertion takes two winding derivatives. In this gauge the ghost acts on the metric gauge condition and its winding derivative vanishes. The field normalization depends on the metric, so its Jacobian also has no winding derivative in this calculation.

A vertex at winding degree $w$ is homogeneous of degree $2-w$ in the input momentum and the probe wave number. The driver reconstructs these local polynomials from operator matrix elements and checks them at a separate momentum and wave number. At curvature degree two a closed path from a given input momentum visits only that momentum and the neighboring transfers $\pm q$. The flat $e^{-p^2}$ factor is removed after scaling the loop momenta by $\sqrt{s}$. Expanding the remaining matrix exponential in the two amplitudes and the scaled probe wave number gives finite polynomials that are integrated by Hermite and generalized Laguerre moments over the fully decompactified loop momenta. The homogeneous mixed coefficient reproduces the flat $X$ subtraction.

For $z=sq^2$ the projected $RX$ kernel starts at $1.0554289963\times10^{-3}$, consistent with $1/(96\pi^2)$ in the Euclidean action normalization. The Ricci–clock kernel has zero constant at the evaluated precision and starts at $-0.0033246013383z+0.0001356980138z^2+0.0000194751779z^3$. The constant dyadic-band values are approximately $(7.31567633\times10^{-4},0)$. These numbers are obtained without fitting the production bands. The cubic prediction reduces the maximum Ricci–clock band residual on the highest wave from $9.538\times10^{-4}$ for a constant to $9.335\times10^{-8}$. At the lowest wave its maximum residual is $3.754\times10^{-10}$.

🟢 [Done] Extended the independently derived series to $z^5$ using the probe expansion through $q^{12}$. In the Ricci–clock projection the extra coefficients are $-3.54094144\times10^{-6}z^4$ and $+3.10820852\times10^{-7}z^5$. The constant is stable under the change of expansion order and the independent Gaussian rules, with a Ricci–clock value of $-1.04\times10^{-17}$ in the kernel at the higher order. Against the production data, the maximum Ricci–clock band residual decreases to $3.537\times10^{-10}$ at the highest wave and $3.571\times10^{-14}$ at the lowest. Over all sixteen band and momentum combinations, subtracting the derived nonconstant terms gives an $RX$ band constant in $[7.31567634,7.31569432]\times10^{-4}$ and a Ricci–clock band constant in $[-3.537\times10^{-10},-5.409\times10^{-15}]$. This residual range combines the finite longitudinal volume, truncation of the local series, and numerical effects.

🟢 [Done] Refined the lowest-wave doubled box at $L_x=7.2$ with 97 longitudinal points in the shortest band. The 89-to-97 comparison passes in both orientations. The separate-box Ricci–clock refinement variation decreases from $1.031\times10^{-8}$ to $2.831\times10^{-10}$. The new box difference is $-5.138\times10^{-12}$, and the 97-point residual against the independently derived $z^5$ series is $-5.174\times10^{-12}$. The box difference remains below the observed refinement variation. Substituting both matched waves gives conventional linear, quadratic, and cubic cutoff intercepts $-5.906\times10^{-9}$, $+5.687\times10^{-9}$, and $-7.258\times10^{-9}$. This extrapolation still depends on the fit degree. The directly derived local mixed coefficient and the freely fitted intercept measure different levels of control of finite-momentum terms.

### Independent pure-curvature matching and a local sphere benchmark

🟢 [Done] Extended the independent expansion to the conformal and shear probes in [pure_local_expansion.py](experiments/pure_local_expansion.py). At second amplitude order the local trace contains the diagonal second derivative and a pair of first derivatives linked by the flat heat divided difference. For input longitudinal momentum $k$, the shifted contribution has the weight $\int_0^1 du\,e^{-u(2k\delta q+q^2)}$ for $\delta=\pm1$ after extracting the flat Gaussian. The two metric–clock and ghost traces are evaluated separately and combined as $K_{bb}^{\rm boson}-2K_{bb}^{\rm ghost}$, with the two real Fourier phases divided out. The independent Gaussian rules reproduce the conformal volume term $24/(16\pi^2)$ at scaled time one and zero for the volume-preserving shear. Subtract the volume term and isolate the $q^2$ Einstein term before comparing $q^4$ responses.

In the action integrand with measure $ds/s$, the local Einstein coefficient is $15/(64\pi^2s)$, and the scalar-squared and Ricci-squared logarithmic coefficients are consistent numerically with $-1/(1280\pi^2)$ and $-43/(1920\pi^2)$, respectively. These are in the action normalization of the production traces and the bulk basis modulo the Euler density. The Einstein coefficients inferred from the two orientations agree. The two periodic probes leave the Euler coefficient unidentified.

🟢 [Done] Validated both probes at two physical wave numbers and all four proper-time bands with analytic transverse continuum moments. The longitudinal pairs are 53-to-57 points and, for the shortest band, 57-to-65. All pass the pointwise trace and 9-to-17-node quadrature checks. The independently derived Einstein kernel is subtracted before quadrature to keep its integration error out of the $q^4$ comparison. The band residual of the independent expansion through $q^{10}$ is smaller than the observed longitudinal-plus-quadrature variation in each row. For harmonic two at $\sigma=0.024$, the two-probe scalar-squared estimate after removing the independent higher terms is $-7.91552\times10^{-5}$, compared with the directly derived $-7.91572\times10^{-5}$.

🟢 [Done] Added a flat CFT control with the same matched local band action in [matched_pure_ball.py](experiments/matched_pure_ball.py). Write $A,B,D$ for its $R,R^2,\mathrm{Ricci}^2$ coefficients. For a flat reference sphere its curvature-derivative entropy and first-order generalized-volume variation are

$$
S_{\rm Wald}=4\pi\int_{\partial B}(A+2BR+D[-R_{uu}+R_{nn}])\,dA,
\qquad
\delta W=\delta V+A^{-1}\int_B[3B\,\delta R+(D/2)(\delta R-2\delta R_{uu})],dV_0.
$$

The standard local smooth-cone Ricci term adds $-2\pi D\int k^2dA$ to the entropy for this static slice. Shift $W$ by the corresponding surface term with linear variation $r\delta S_{\rm cone-Wald}/(8\pi A)$. The code verifies the resulting fixed-$W$ entropy equals the Wald-pair result and agrees with the Weyl representative with topologically completed Euler term. This is a local conical completion. It does not specify the microscopic clock and ghost sewing. [Fursaev, Patrushev, and Solodukhin, squashed cones](https://arxiv.org/abs/1306.4000) · [Bueno et al., paired entropy and volume ambiguities](https://arxiv.org/abs/1612.04374)

Use the static cosine Fourier component from the difference of the two improved-scalar standing-wave preparations with opposite relative phases. Its density amplitude, per inverse normalization volume, is $2q/3$. Conservation and tracelessness give zero longitudinal pressure and transverse pressures equal to half the density. The constraint solution has $\Phi=2\Psi$ and $\Psi_0=\rho_0/(-4Aq^2+4Dq^4)$. The linearized trace and momentum constraints vanish for this profile. Integrate the independently fixed flat-vacuum CFT modular kernel on the ball. For normalized $q=0.8$ the separate $r^4$ coefficients from the Einstein term, the fixed-$W$ Ricci term, and the state are $-2.80378858$, $-0.00356556$, and $+2.80735414$. Their analytic sum is zero, and the four-radius quadrature has maximum absolute residual divided by $r^4$ below $5\times10^{-12}$. This test uses the matched local action as a continuum effective action. It does not evaluate a finite-band microscopic replica trace at these radii. [Casini, Huerta, and Myers, flat CFT ball modular kernel](https://arxiv.org/abs/1102.0440)

For the active clock, the matched smooth $\lambda RX$ term adds $4\pi\lambda\int_{\partial B}X\,dA$ to the curvature derivative and $3\lambda/(2A)\int_B X\,dV$ to the local volume functional at the Einstein reference normalization. The same action contributes $\lambda[XG_{\mu\nu}+(g_{\mu\nu}\Box-\nabla_\mu\nabla_\nu)X+R\nabla_\mu T\nabla_\nu T]$ to the metric variation and $-2\lambda\nabla_\mu(R\nabla^\mu T)$ to the clock variation for $X=(\nabla T)^2$. These smooth variations specify inputs to the physical constraint solve. The local flat CFT test does not involve those active-clock sources or their canonical state response.

🟠 [Next] For the physical clock-aligned sphere, derive the replica total derivatives, boundary and finite renormalization data, and the reduced clock state response in the same regulator. The local flat CFT cancellation leaves the physical preferred-clock $r^4$ test open.

🟠 [Next] Before a physical sphere subtraction, match the counterterms and finite renormalization conditions independently. Derive the generalized volume, boundary terms, constraint response, and state response from the same action and regulator. Preserve the hierarchy $a\ll\sqrt{s}\ll r$ in the renormalized small-ball comparison and demand an independently measured nonzero $r^4$ signal in at least one on-shell test. The causal-diamond identity on a maximally symmetric reference is a benchmark. Applying it to a reference with a preferred clock requires checking the background symmetry and clock contributions. [Bueno et al., higher-order entanglement equilibrium](https://arxiv.org/abs/1612.04374)

### Punctured cone and the canonical tip condition

🟢 [Done] Matched the punctured-cone boundary to the finite-energy canonical gluing and exhibited an alternative tip prescription with a surviving entropy shift. Reproduce the most slowly converging radial sector with [punctured_cone.py](experiments/punctured_cone.py).

Use the five Cartesian components of the flat shell and rescale spatial coordinates as in the preceding section. The effective cone metric is $dr^2+r^2d\varphi^2$ with period $2\pi n$ for $\varphi$. Remove the disk $r<a$ in these rescaled coordinates. For a Fourier mode $e^{im\varphi/n}$ let $\nu=|m|/n$. For fixed tangential momentum and positive resolvent parameter, write $p>0$ for the resulting radial mass parameter. Homogeneous radial solutions are $I_\nu(pr)$ and $K_\nu(pr)$.

Canonical gluing has no added tip interaction. Its domain is the finite-gradient-energy (Friedrichs) domain: retain the regular $r^\nu$ branch for $\nu>0$ and exclude the logarithmic branch for $\nu=0$. The singular branches have infinite gradient energy even in angular sectors where they are square integrable. On the punctured exterior the exact regular-interior Dirichlet-to-Neumann condition for this resolvent is

$$
a f_m'(a)=pa\,\frac{I_\nu'(pa)}{I_\nu(pa)}f_m(a),
$$

where the derivative points toward increasing $r$. Eliminating the interior in the Gaussian path integral also produces its fixed-boundary determinant. The boundary map alone matches the exterior Green function, and the determinant must be included for a finite-radius partition function. With both factors, this construction is the canonical cone calculation cut at an arbitrary radius. Its tip heat-trace term per rescaled area is the usual $(n^{-1}-n)/(48\pi s)$ times the mass factor per component. It reproduces the canonical entropy density $5I/(48\pi v^2)$ per physical area. [Solodukhin, conical heat kernel](https://arxiv.org/abs/1104.3712)

For comparison, write an exterior radial solution as $I_\nu(pr)+c_aK_\nu(pr)$. At fixed $p$ and $n$, both Dirichlet and Neumann holes suppress $c_a$ as $a\to0$. For $\nu>0$ the suppression is $O((pa)^{2\nu})$. In the zero mode it is only $O(1/|\log(pa)|)$ for Dirichlet and $O((pa)^2)$ for Neumann. This is convergence of individual resolvent modes, rather than an estimate uniform in ultraviolet momenta or replica index. The determinant matching above sets the canonical entropy without an interchange of the hole-radius and proper-time limits.

A tuned Robin condition can retain a different tip. In the zero mode impose $a f'(a)=f(a)/\log(a/\ell)$ at small $a$ for a fixed length $\ell>0$. The limiting domain permits $f(r)\propto\log(r/\ell)$ and has a nonzero resolvent admixture

$$
c_a\longrightarrow \frac{1}{\log(p/\kappa)},\qquad
\kappa=2e^{-\gamma_{\rm E}}/\ell.
$$

The pole is the transverse bound state with eigenvalue $-\kappa^2$. If this extension is used for the massive shell, $M>\kappa$ keeps the full operator positive when the other angular sectors are regular. It changes the spectrum even after the hole has disappeared. A fixed noncanonical extension for every $n$, including one, would already change the unreplicated flat theory, so its determinant is not the canonical entropy. [Kay and Studer, logarithmic core boundary conditions](https://arxiv.org/abs/gr-qc/9510058) · [Kirsten, Loya, and Park, conic self-adjoint extensions](https://arxiv.org/abs/math-ph/0511002)

To test entropy dependence while keeping the unreplicated operator fixed, consider a separate regulated replica prescription. Add a nonnegative tip potential for $n\ge1$ with integral $(n-1)\lambda$ in the transverse plane, spread on a shrinking annulus, where $\lambda\ge0$. Take the replica derivative at one at fixed proper-time cutoff before shrinking the annulus. It contributes $\frac{\lambda}{2}$ times the flat regulated coincident Green function integrated over the surface for each component. Thus the added entropy density per physical area is $5\lambda I/(32\pi^2v^2)$. The one-sheet operator is unchanged, but the replica trace is changed by design. This regulated first-derivative example does not assert the existence of a fixed nonzero point potential in the unregulated continuum. It isolates why agreement of flat operators alone does not fix the tip entropy. The canonical cyclic gluing fixes this freedom by setting the added defect to zero.

### Synchronized microscopic clock and replica gluing

🟢 [Done] Defined a clock on the regulated spatial lattice and derived the canonical replica trace from its physical Hilbert space. Exact synchronization and conditioning give ordinary cyclic gluing without an extra clock-induced tip interaction. Reproduce the constraint and replica-wiring checks with [synchronized_clock_replica.py](experiments/synchronized_clock_replica.py).

Put an ideal canonical clock pair $(T_x,P_x)$ at each site of a finite lattice, with $T_x$ acting by multiplication and $P_x=-i\partial_{T_x}$ on $L^2(\mathbb R)$. Let $H_b$ be the positive finite-lattice oscillator Hamiltonian of the five shell components, independent of these clock coordinates. Choose a reference site $0$ and impose

$$
D_x=T_x-T_0=0\quad(x\ne0),\qquad
C=\sum_x P_x+H_b=0.
$$

All constraint brackets vanish. In particular, the clock momentum sum translates every reading by the same amount, leaving every $D_x$ unchanged. The independent $D_x$ constraints generate shifts of the relative momenta. The gauge $P_x=0$ for $x\ne0$ has an identity bracket matrix with the $D_x$. Equivalently, the canonical one-form on the synchronized slice is $\sum_x P_x\,dT_x=(\sum_x P_x)\,dT$. Reduction leaves one ideal clock $(T,P_T)$ and the constraint $P_T+H_b=0$. The unitary solution is $\psi(t)=e^{-itH_b}\psi(0)$, with the physical norm evaluated on any common clock reading. The remaining gauge condition $T=t$ has unit bracket with $C$. This is a synchronized realization of relational time; exact synchronization and the preferred spatial lattice are inputs. [Page and Wootters, relational clock time](https://doi.org/10.1103/PhysRevD.27.2885)

Define the region algebra after reduction, at the chosen common reading. It acts on the shell oscillators at the sites in $B$. For the reduced state $\rho$ on the full shell lattice the identity

$$
\operatorname{Tr}_B\!\left[(\operatorname{Tr}_{\bar B}\rho)^n\right]
=\operatorname{Tr}\!\left[\rho^{\otimes n}\mathsf{Cycle}_B\right]
$$

holds at integer $n$, where the cyclic permutation acts on the shell sites in $B$ and as the identity elsewhere. The left side is already the normalized conditional trace. Synchronization and the common time fix the clock on each copy; there are no relative clock states to sew at the branch surface and no relative clock Jacobian there. The ground-state Euclidean transfer representation of the reduced shell gives ordinary cyclic gluing. In the flat continuum limit of the specified free shell this selects the finite-energy tip prescription of the preceding section. No extra interaction of the form $(n-1)\lambda b^2$ supported at the tip occurs in this derived conditional trace. The standard cone entropy remains. The numerical check enumerates the two traces through five replicas for an entangled finite-dimensional example. The constraint and trace identities apply to the oscillator model independently of this example.

This microscopic clock is a synchronized reference system. It leaves no propagating local clock fluctuations and does not define a smooth Euclidean unit clock on the replica cap. All relabeling occurs on the regulated time slice, so the winding obstruction for a geometric clock is not used in constructing this trace. The result fixes the canonical entropy for this regional algebra and does not fix the relation between that entropy and a geometric determinant in a dynamical clock theory. A different choice that includes physical clocks in the regional algebra would require a new trace calculation.

### Physical relative clocks at finite synchronization strength

🟢 [Done] Retained physical clock offsets, coupled them to a shell oscillator, and compared two regional algebras under the same reference-clock conditioning. Run [relative_clock_entropy.py](experiments/relative_clock_entropy.py).

Use one ideal reference clock with constraint $P_T+H=0$. At each regulated site, define its local reading as $T+\chi_x$, where $\chi_x$ is a physical oscillator offset with its own conjugate momentum. Condition only on $T=t$, as in the common-reference construction. No measurement of the offsets is made. For one shell component $b$ the comparison Hamiltonian is

$$
H=\tfrac12(p_b^{\mathsf T}p_b+p_\chi^{\mathsf T}p_\chi)
+\tfrac12 b^{\mathsf T}K_b b
+\tfrac12\chi^{\mathsf T}(\Omega^2 I+K_\chi)\chi
+g b^{\mathsf T}\chi.
$$

Take $K_b>0$, $K_\chi\ge0$ and $\Omega>0$. The full stiffness $K$ is positive if $K_b-g^2(\Omega^2 I+K_\chi)^{-1}>0$. This is a regulated one-component model with a chosen shell polarization. It does not assume a rotationally invariant linear coupling between a scalar clock and the full trace-free tensor.

On the ground state of this positive quadratic model, the centered position and momentum covariances are $X=K^{-1/2}/2$ and $P=K^{1/2}/2$. For each regional algebra, restrict $X,P$ to its variables and use the square roots of the eigenvalues of $XP$ as symplectic eigenvalues. The two-site experiment uses symmetric and antisymmetric shell stiffnesses $3,7$ and clock stiffnesses $\Omega^2,\Omega^2+2$. Both tested algebras use one of the two sites:

- For the shell-only algebra, trace all clocks and the shell outside the region. In replicas, sew only the regional shell variables cyclically. The clock fields close on the same sheet everywhere.
- For the joint algebra, sew both clock and shell variables inside the region cyclically. The corresponding entropy is $S_{b\chi}=S_b+S_\chi-I(b:\chi)$ in that region, so treating clock and shell entropy as additive would count their correlations incorrectly.

At zero coupling, $S_b$ agrees with the synchronized shell benchmark, and the joint entropy is additive. At $g=1$ and $\Omega=2$, the shell-only entropy exceeds the benchmark by about $0.019637$ nats at the tested cut, and the clock-shell mutual information is about $0.032382$ nats. At $\Omega=32$ the corresponding values are about $0.0000364$ and $0.0000575$ nats. Reversing the sign of $g$ is a local clock parity transformation and leaves the regional entropies invariant, as checked numerically.

Integrating out the clock on a fixed replica geometry gives a clock determinant and the shell operator $\mathcal D_b-g^2\mathcal D_\chi^{-1}$ with the clock Green function taken in the prescribed sewing domain. In the shell-only trace, the clock determinant is a product of one-sheet determinants and cancels against trace normalization. The shell term persists because the regional shell is sewn differently. In the joint trace the clock determinant itself uses the sewn geometry and need not cancel. These operations follow from the density matrix with no independently added tip potential. A localized continuum contribution could still emerge from the induced kernel; the finite-lattice calculation does not establish one.

At fixed lattice and fixed $g$, letting $\Omega\to\infty$ decouples the clock covariance from the shell and recovers the synchronized shell entropy. This follows directly from the positive stiffness blocks, and the two-site calculation verifies convergence. The result does not justify taking the continuum limit first, since the lattice frequencies can grow with the cutoff.

### Rotationally invariant coupling and noncommuting synchronization limits

🟢 [Done] Built a rotationally invariant Gaussian clock-tensor interaction. Found cutoff-dependent whole-shell entropy before introducing any spatial cut, and established that the continuum and infinite-clock-gap limits of its entropy per site do not commute. Run [clock_tensor_limits.py](experiments/clock_tensor_limits.py).

For a scalar clock offset $\chi$ and spatial symmetric traceless tensor $b_{ij}$, take the local potential mixing

$$
g\int d^3x\,b^{ij}\left(\partial_i\partial_j-\tfrac13\delta_{ij}\nabla^2\right)\chi .
$$

Use unit kinetic terms and diagonal stiffnesses $m_b^2+v_b^2 k^2$ and $\Omega^2+v_\chi^2 k^2$. Only the normalized tensor component along $\sqrt{3/2}(\hat k_i\hat k_j-\delta_{ij}/3)$ couples to the clock at nonzero momentum. Its mixed stiffness has off-diagonal magnitude $|\gamma| k^2$, where $|\gamma|=\sqrt{2/3}|g|$. The condition $\gamma^2<v_b^2v_\chi^2$, with positive masses and speeds, guarantees a positive stiffness. The other four components do not contribute to the whole-species trace. The mixed component belongs to the massive shell field.

At fixed momentum the clock decouples as $\Omega\to\infty$. At fixed $\Omega$ the mixing is of the same order as the diagonal gradient terms at arbitrarily high momentum. For $v_b=v_\chi=1$ and $0<|\gamma|<1$, the two frequencies approach $|k|c_\pm$ with $c_\pm=\sqrt{1\pm|\gamma|}$. The shell-only symplectic eigenvalue of the mixed mode tends to

$$
\nu_\infty=\tfrac14\sqrt{(c_++c_-)(c_+^{-1}+c_-^{-1})}>\tfrac12 .
$$

Thus the oscillator entropy $f(\nu_\infty)$ is strictly positive. This trace retains the shell on the whole periodic lattice and traces every clock, with no spatial boundary. The joint ground state is pure, so this entropy measures correlations with the clocks. For lattice spacing $a$, the entropy per site tends to $f(\nu_\infty)$ if the continuum limit is taken at fixed $\Omega$. Bounded convergence applies to the stable lattice symbol, since almost every dimensionless lattice momentum corresponds to diverging physical momentum. The entropy per physical volume then grows as $a^{-3}$. Taking $\Omega\to\infty$ first at fixed lattice instead gives zero entropy per site.

The experiment uses the nearest-neighbor symbol for $k^2$ in the reduced mixed block. It checks the whole-species entropy and the limiting eigenvalue, while a spatial cut requires the full local tensor variables. For $|\gamma|=0.45$ the limiting entropy is $0.077075$ nats per mixed mode. The numerical lattice at $a=0.025$ gives $0.076977$ nats per site at fixed gap. Taking the gap far above the lattice band suppresses the site value. A fixed ratio of gap to cutoff does not by itself demonstrate that entropy per physical volume vanishes.

The whole-species trace supplies a bulk reference before extracting an entropy associated with the spatial cut. The calculation leaves the area coefficient and its comparison with a renormalized gravity coupling open.

### Spatial slabs after whole-species subtraction

🟢 [Done] Implemented shell-only and joint slab traces with all local tensor components. The finite-lattice results show a nonzero difference between the two regional algebras after the bulk subtraction, consistent with a regulator-dependent area divergence. Run [clock_tensor_slab.py](experiments/clock_tensor_slab.py) with Python and NumPy.

Use a periodic cubic lattice with five components in a local real orthonormal traceless tensor basis $E^A_{ij}$ and one clock offset per site. Use the nearest-neighbor Laplacian $\widehat k^2=4\sum_i\sin^2(k_i a/2)/a^2$ in the diagonal stiffness and set $d_i=\sin(k_i a)/a$. The mixing with component $A$ is $g E^A_{ij}d_i d_j$, the symbol of a local centered-difference Hessian followed by trace removal. Since $|d|^2\le\widehat k^2$, the same sufficient stability bound applies. This local discretization differs near the lattice band edge from the simplified longitudinal symbol used for the previous whole-species experiment. The bulk subtraction here is recomputed with the actual slab regulator.

Fourier transform only the two directions along the cut. Invert the remaining one-dimensional Fourier transform in each block to obtain the slab covariance in the local tensor components, then take the symplectic spectrum. The region $B$ is half the periodic box, so there are two planar interfaces. Translation symmetry gives equal entropies for the two halves. The exact bulk-subtracted shell quantity is

$$
S_b(B)-\tfrac12 S_b(\mathrm{all})
=\tfrac12 I(b_B:b_{\bar B}).
$$

For the joint algebra the analogous quantity is simply $S_{b\chi}(B)$ since the full joint state is pure. It equals half the joint mutual information across the cut and is at least as large as the shell-only quantity by data processing. This gives a regulator-level interpretation of the subtraction and a consistency check independent of a fitted volume coefficient.

In a fixed physical box of size $3.2\times1.6\times1.6$ and fixed clock gap $\Omega=2$, with $\sqrt{2/3}|g|=0.45$, the experiment gives:

| Spacing $a$ | Shell excess per interface site | Joint entropy per interface site |
|---:|---:|---:|
| 0.40 | 0.123045 | 0.146787 |
| 0.20 | 0.119249 | 0.150005 |
| 0.10 | 0.119559 | 0.153384 |

The physical area per interface site is $a^2$. From $a=0.20$ to $a=0.10$, the corresponding entropy densities per physical area grow by factors of approximately $4.01$ and $4.09$. These refinements are consistent with a leading area divergence. At fixed spacing, additional boxes show measurable finite-size effects, so the table does not establish a precise asymptotic coefficient. In the tested finite lattices with $\Omega=100/a$, the shell excess is within $6\times10^{-7}$ nats per interface site of the uncoupled shell. This comparison concerns the shell area observable, not the physical volume density of traced-clock entropy.

The difference between the two traces shows that the spatial-cut response depends on which physical variables are retained. The calculated difference includes ordinary correlations across the cut. It does not identify an extra fundamental tip interaction or a finite universal surface term.

### Equal-area subtraction across stencils and slab widths

🟢 [Done] Compared two spatial derivative stencils at fixed physical box size and three slab widths. An equal-area subtraction leaves a nonzero width-dependent signal consistent across the two regulators at the tested resolutions. Run [slab_finite_entropy.py](experiments/slab_finite_entropy.py) with Python and NumPy.

Keep the diagonal nearest-neighbor Laplacian and vary the derivative used in the mixed Hessian. The centered stencil has $d_i=\sin(k_i a)/a$. The improved stencil multiplies it by $(4-\cos(k_i a))/3$, preserving the same continuum coupling and changing its ultraviolet behavior. Both calculations use all five local shell components. Their stiffness matrices are positive at every sampled momentum. In fact the improved derivative satisfies $|d|^2\le(250/243)\widehat k^2$, so the mixing strength used here remains below the stability bound throughout the lattice band.

In a periodic box of fixed physical size $2.4\times1.2\times1.2$, compare slabs of widths $L_x/4,L_x/2,3L_x/4$. Each slab has the same two parallel boundaries, of total area $A=2L_yL_z$. For either regional algebra define

$$
F(a)=\frac{1}{A}\left[S(L_x/2)-\tfrac12\{S(L_x/4)+S(3L_x/4)\}\right].
$$

A volume term cancels because the mean of the quarter and three-quarter widths equals the half width. Every local term independent of slab width, including the regulator-dependent planar area term, cancels because all interfaces have the same area and orientation. Equivalently $F$ is the difference of the two spatial mutual informations divided by $2A$. This definition leaves the width-dependent correlation contribution, while also canceling any width-independent finite surface term.

With fixed clock gap $\Omega=2$ and mixing $\sqrt{2/3}|g|=0.45$:

| Spacing $a$ | Shell-only centered | Shell-only improved | Joint centered | Joint improved |
|---:|---:|---:|---:|---:|
| 0.300 | 0.06080700 | 0.06350775 | 0.06555267 | 0.06835596 |
| 0.150 | 0.06069788 | 0.06199385 | 0.06331661 | 0.06359865 |
| 0.075 | 0.05971476 | 0.05991272 | 0.06292929 | 0.06301482 |

The entries are nats per unit physical area. The differences between stencils at the finest resolution are about $0.000198$ for the shell-only algebra and $0.000086$ for the joint algebra, while their raw half-slab entropy densities differ by about $23.69$ and $2.20$, respectively. The three refinements provide numerical evidence for a nonzero finite width-dependent term. They do not prove continuum convergence or determine an absolute finite entropy of an isolated boundary.

The uncoupled reference at the finest resolution gives $0.05906079$ for the shell-only algebra and $0.06220620$ for the joint algebra. The interaction-dependent changes are positive in both stencil calculations, but their stencil differences are appreciable relative to those changes. Additional refinement is needed before assigning a continuum value to the interaction-only difference.

### Width dependence and periodic-box effects

🟢 [Done] Varied slab width, normal box length, and transverse box size independently. Recomputed the uncoupled baseline at each configuration. Run [slab_width_decay.py](experiments/slab_width_decay.py) with Python and NumPy.

Use the improved Hessian stencil and the same shell and joint traces. For an axial length $L_x$ and slab width $w$, define the equal-area comparison

$$
F(w,L_x)=\frac{S(L_x/2)-[S(w)+S(L_x-w)]/2}{2L_yL_z}.
$$

The half slab is a reference within each box. This comparison cancels the volume term and every width-independent local contribution. Varying $L_x$ changes the reference width, so it helps diagnose periodic-box effects but does not by itself yield an isolated-interface decay law.

At spacing $a=0.15$, clock gap $\Omega=2$, $\sqrt{2/3}|g|=0.45$, and $L_x=4.8$, $L_y=L_z=1.2$:

| Physical width $w$ | Shell-only $F$ | Joint $F$ | Coupled minus uncoupled shell | Coupled minus uncoupled joint |
|---:|---:|---:|---:|---:|
| 0.6 | 0.08042905 | 0.08206923 | 0.00304353 | 0.00131363 |
| 1.2 | 0.01523118 | 0.01546753 | 0.00010237 | 0.00013118 |
| 1.8 | 0.00246901 | 0.00248994 | 0.00003086 | 0.00003791 |

All entries are nats per unit physical area. The shell and joint differences decrease strictly with width in all four box and lattice configurations tested. Increasing $L_x$ from $4.8$ to $6.0$ at fixed transverse size changes the shell value by about $0.2\%$ at $w=0.6$, and by about $51\%$ at $w=1.8$. Increasing the transverse size from $1.2$ to $1.8$ instead gives shell values $0.042125$, $0.006998$, and $0.001109$ at the three widths. Thus the transverse momentum sampling and the distance to the complementary interface matter for quantitative decay rates.

At fixed physical box size, halving the spacing from $0.30$ to $0.15$ changes the total equal-area differences by roughly $2\%$ to $6\%$. The interaction-only differences are positive in the tested configurations but are more sensitive to this refinement. For instance, at $w=1.2$ and $L_x=4.8$, the shell interaction difference changes from $0.000461$ to $0.000102$. The measurements support a decreasing width-dependent contribution and do not yet determine a continuum interaction-only amplitude or a decay exponent.

### Mutual information of disjoint slabs

🟢 [Done] Computed disjoint-slab mutual information at fixed widths and varying separation. Checked two lattice spacings, two Hessian stencils, and independent changes of the normal and transverse box sizes. Run [disjoint_slab_information.py](experiments/disjoint_slab_information.py) with Python and NumPy.

Use two slabs $B_1,B_2$ of physical width $w=0.6$ with gaps $d$ and $L_x-2w-d$ along the periodic normal direction. All measurements take $d$ to be the shorter gap. For either algebra calculate $I(B_1:B_2)=S(B_1)+S(B_2)-S(B_1\cup B_2)$ directly from the local oscillator covariance of each region. The union uses a noncontiguous set of normal lattice sites. Both local surface and extensive terms cancel, without a half-box entropy reference. Divide by the transverse cross-sectional area $L_yL_z$. This normalization counts one cross section and does not divide out the contribution of the longer periodic gap.

For $a=0.15$, $L_x=9.6$, $L_y=L_z=1.2$, and the improved stencil:

| Shorter gap $d$ | Shell-only mutual information | Joint mutual information | Coupled minus uncoupled shell | Coupled minus uncoupled joint |
|---:|---:|---:|---:|---:|
| 0.6 | 0.12509867 | 0.13665624 | -0.00303628 | +0.00237081 |
| 1.2 | 0.02335848 | 0.02474608 | -0.00084252 | +0.00019703 |
| 1.8 | 0.00531886 | 0.00561929 | -0.00017221 | +0.00010414 |
| 2.4 | 0.00132036 | 0.00139527 | -0.00003401 | +0.00003912 |

All entries are nats per unit cross-sectional area. The total mutual information is positive and decreases with gap in all five configurations. The joint mutual information is at least the shell-only value, as required by data processing. Relative to matched uncoupled baselines, the interaction lowers shell-only mutual information and raises joint mutual information in the sampled configurations. This trend refers to separated slabs; the earlier equal-area differences compared distinct partitions and need not have the same interaction sign.

For the improved stencil at $a=0.15$, increasing the normal box length from $7.2$ to $9.6$ changes the shell result by about $0.36\%$ at $d=0.6$ and $26\%$ at $d=2.4$. At fixed normal length $7.2$, increasing both transverse lengths from $1.2$ to $1.8$ changes the shell density from $0.125546$ to $0.063531$ at $d=0.6$. These comparisons show that the decay rate is not yet controlled by a converged large-box calculation. In particular, the last adjacent-gap logarithmic slope for the shell changes from $1.951$ to $2.322$ when increasing the normal length. These slopes summarize the sampled data and do not identify an asymptotic exponent.

### Transverse momentum integration for separated slabs

🟢 [Done] Replaced the discrete transverse torus by direct integration over the transverse lattice Brillouin zone. Controlled the quadrature separately from the remaining periodic normal direction. Run [transverse_slab_integral.py](experiments/transverse_slab_integral.py) with Python and NumPy.

The slabs are infinite in the two transverse directions at this stage. At fixed spacing $a$, integrate each transverse covariance block against $d\theta_y\,d\theta_z/(2\pi a)^2$. The normal lattice remains periodic. An initial uniform midpoint rule severely under-resolved the low-momentum contribution at large gaps. The retained rule applies Gauss-Legendre quadrature on $x\in[-1,1]$ with $\theta=\pi x^3$ in each direction. The transformed weights for $d\theta/(2\pi)$ are the Gauss-Legendre weights times $3x^2/2$. The cubic map concentrates nodes near zero without changing the integration measure. The two weights in each block are multiplied before summing; the factor $a^{-2}$ converts to physical area density.

At $a=0.15$, width $0.6$, clock gap $2$, and the same improved stencil and coupling as before, the 32-point rule per transverse direction gives the following values on the longer normal lattice $L_x=14.4$:

| Gap $d$ | Shell-only information per area | Joint information per area |
|---:|---:|---:|
| 0.6 | 0.035332227 | 0.044693159 |
| 1.2 | 0.002853921 | 0.003404899 |
| 1.8 | 0.000401599 | 0.000464080 |
| 2.4 | 0.000070635 | 0.000080057 |
| 3.0 | 0.000014016 | 0.000015693 |
| 3.6 | 0.000003004 | 0.000003336 |

At $L_x=9.6$, changing from 24 to 32 points per transverse direction changes the shell result by at most about $1.59\%$ over all sampled gaps. The corresponding maximum change from 16 to 32 points is about $19.1\%$. These are numerical refinement estimates, not rigorous error bounds. At fixed quadrature, increasing $L_x$ from $9.6$ to $14.4$ alters the shell result by about $1.13\%$ at gap $2.4$ and $23.4\%$ at gap $3.6$. The effective shell logarithmic slopes over adjacent gaps in the longer box are $4.19,3.27,2.90,2.70,2.57$ in inverse length units. They still drift and do not establish an asymptotic exponent.

The uncoupled reference uses identical quadrature, normal box, stencil, and spacing. For example, at gap $1.2$ the coupled-minus-uncoupled result is about $-3.97\times10^{-5}$ for the shell-only algebra and $+4.34\times10^{-4}$ for the joint algebra. At gap $0.6$ the shell difference is positive, about $1.47\times10^{-4}$, in this integration, whereas the earlier small transverse tori gave a negative difference. The earlier sign observation is therefore limited to those boxes. Since these differences may be much smaller than the total mutual information, convergence of the total alone is insufficient to establish the interaction-only sign and amplitude throughout the range.

### Disjoint slabs on the infinite lattice

🟢 [Done] Replaced the normal periodic covariance by a direct Fourier integral, removing the periodic image from the disjoint-slab observable. Run [infinite_slab_information.py](experiments/infinite_slab_information.py) with Python and NumPy. The separate cutoff check uses the --refine-cutoff option.

For each transverse momentum, compute the normal covariances as Fourier coefficients of $K^{-1/2}/2$ and $K^{1/2}/2$ on the normal Brillouin zone. Use signed lattice separations in the Fourier phase, without modular reduction. The local tensor variables and the two regional algebras are the same as before. The focused Gauss-Legendre rule is used in all three directions. The normal integration is done on each transverse row to limit memory use. The entropy is still computed for finite widths and gaps in physical units, on an infinite ambient lattice.

At $a=0.15$, width $0.6$, clock gap $2$, and the improved stencil, the 176-point normal rule and 40-point transverse rule give:

| Gap $d$ | Shell-only information per area | Joint information per area |
|---:|---:|---:|
| 0.6 | 0.035332028 | 0.044692966 |
| 1.2 | 0.002853793 | 0.003404765 |
| 1.8 | 0.000401530 | 0.000464024 |
| 2.4 | 0.000070636 | 0.000080059 |
| 3.0 | 0.000014030 | 0.000015704 |
| 3.6 | 0.000003009 | 0.000003340 |

Changing the normal rule from 112 to 176 points changes any entry by less than $0.001\%$ at 32 transverse points. At 176 normal points, changing the transverse rule from 32 to 40 points changes any entry by at most $0.273\%$. These are refinement differences, not certified error bounds. The shell information is positive and below the joint value at every gap. The last effective shell logarithmic slope is $2.566$ in inverse length units; the preceding slopes are $4.194$, $3.269$, $2.896$, and $2.694$. The drift persists without periodic images, so a single exponential fit across these gaps would be misleading.

The matched uncoupled reference gives shell differences of approximately $+1.47\times10^{-4}$ at $d=0.6$ and $-3.97\times10^{-5}$ at $d=1.2$ in this model at $a=0.15$. At $d=3.6$ the shell interaction-only difference is of the same order as the transverse refinement difference in total information. Its sign is unresolved at that separation. The joint interaction increase is larger in these samples.

The separate cutoff check uses $a=0.10$ and keeps the width and gaps fixed. It gives shell information densities $0.03441430$, $0.00281090$, and $2.97755\times10^{-6}$ at gaps $0.6$, $1.2$, and $3.6$. The 32-to-40 transverse refinement changes any coupled result by at most $0.939\%$ at the finer spacing. Across the six gaps the shell total changes by at most $2.60\%$ between spacings. At gap $0.6$, the shell coupled-minus-uncoupled difference changes from $+1.47\times10^{-4}$ to $-9.53\times10^{-5}$. This sign is sensitive to the cutoff and requires refinement of the baseline as well as the coupled observable. No continuum sign is assigned.

### Complex-momentum correlation scale and distant-slab test

🟢 [Done] Derived the continuum branch-point scale, located its counterpart for the actual lattice stencil, and compared the resulting information-decay prediction with larger separations. Run [slab_decay_scale.py](experiments/slab_decay_scale.py) with Python and NumPy.

For equal bare propagation speeds, write $s=k_x^2+|k_\perp|^2$ and specialize to shell mass $1$, clock gap $2$, and normalized mixing $\gamma=0.45$. The longitudinal stiffness determinant is

$$
\det K_\parallel=(1+s)(4+s)-\gamma^2s^2.
$$

The lighter root is $s=-\kappa_0^2$, with $\kappa_0^2=8/(5+\sqrt{9+16\gamma^2})$ and $\kappa_0=0.97022405$. At fixed transverse momentum the branch is at $k_x=i\sqrt{\kappa_0^2+|k_\perp|^2}$. The four unmixed shell components start at mass $1$, and the other mixed root is farther away. The light mixed eigenvector has a nonzero shell component, so the branch is present in both the shell-only and joint observables.

For the lattice at $k_\perp=0$, let $u=\sin^2(k_xa/2)$. The improved stencil has $\widehat k_x^2=4u/a^2$ and $d_x^2=(4u/a^2)(1-u)(1+2u/3)^2$. Replace the continuum diagonal momenta by $\widehat k_x^2$ and the off-diagonal squared by $\gamma^2(d_x^2)^2$. Mapping the determinant roots back to complex $k_x$ gives the closest mixed branch at $\kappa_{\rm lat}=0.96946420$ for $a=0.15$. The unmixed scale is $2\,\mathrm{arsinh}(a/2)/a=0.99906487$. A transverse grid scan of the determinant roots found no smaller imaginary momentum. The continuum minimum is analytic; the lattice transverse scan is a numerical check rather than an exhaustive proof.

A simple zero eigenvalue of the stiffness gives an inverse-square-root singularity in $K^{-1/2}$. Its fixed-transverse-momentum Fourier transform gives the large-distance form $r^{-1/2}e^{-\kappa r}$ in the position covariance. The conjugate momentum covariance has a weaker square-root branch. The longitudinal position covariance at $k_\perp=0$, multiplied by $\sqrt r e^{\kappa_{\rm lat}r}$, varies from $0.02648$ at $r=3$ to $0.02766$ at $r=12$, consistent with the branch prediction.

For full-rank reduced Gaussian states at fixed transverse momentum in the regulated theory, mutual information is even in the off-diagonal covariance and starts at quadratic order for weak correlation, provided the quadratic response is nonzero. At a nondegenerate transverse minimum, the two-dimensional transverse integral adds a factor $d^{-1}$ to the $d^{-1}$ from squaring the normal covariance. These steps predict an eventual form $I/A\sim C d^{-2}e^{-2\kappa d}$ when the light branch dominates and the quadratic expansion is uniform in the relevant momenta. The continuum exponential rate is $1.94044810$, and the stencil prediction is $1.93892840$. The prediction is for separated slabs of fixed width.

For the infinite ambient lattice at $a=0.15$ and slab width $0.6$, increasing the quadrature from $(176,40,40)$ to $(240,56,56)$ changes the computed mutual informations by at most $0.108\%$:

| Gap $d$ | Shell-only information per area | Joint information per area |
|---:|---:|---:|
| 2.4 | $7.06375\times10^{-5}$ | $8.00610\times10^{-5}$ |
| 3.6 | $3.00920\times10^{-6}$ | $3.34069\times10^{-6}$ |
| 4.8 | $1.59988\times10^{-7}$ | $1.76009\times10^{-7}$ |
| 6.0 | $9.61293\times10^{-9}$ | $1.05358\times10^{-8}$ |

Over the final interval $d=5.4$ to $6.0$, the raw rates are $2.324$ and $2.326$ for shell-only and joint information, respectively. After removing the predicted $d^{-2}$ factor they are $1.972$ and $1.975$, compared with the lattice prediction $1.939$. The corrected shell rates span $1.950$ to $1.972$ over the tested intervals. This is approximate agreement with the predicted scale and power correction, not a measurement of the exact asymptotic exponent. In particular, the competing unmixed rate $1.998$ is close, and the measured corrected rates lie between the two predictions. The branch in the projected covariance can be distinguished more directly than its ultimate dominance in the information of all five components.

### Direct Gaussian information response and separated decay rates

🟢 [Done] Evaluated the quadratic information directly, separated the independent tensor sectors, and tested distances up to $36$ at two lattice spacings. Run [gaussian_information_response.py](experiments/gaussian_information_response.py) with Python and NumPy.

At fixed transverse momentum use position and momentum covariance blocks $X(t)=X_0+tX_1$ and $P(t)=P_0+tP_1$. Here $X_0,P_0$ are block diagonal in the two slabs and $X_1,P_1$ contain their actual cross-covariances. With $F(z)$ the oscillator entropy at symplectic eigenvalue $\sqrt z$, the joint entropy is $\operatorname{Tr}F(XP)$. Set $M_0=X_0P_0$, $M_1=X_0P_1+X_1P_0$, and $M_2=X_1P_1$. In the eigenbasis of $M_0$ with eigenvalues $z_i$, the coefficient of $t^2$ in the mutual information is

$$
I_2=-\sum_i F'(z_i)(M_2)_{ii}
-\frac12\sum_{ij} F'^{[1]}(z_i,z_j)(M_1)_{ij}(M_1)_{ji}.
$$

The divided difference $F'^{[1]}$ is evaluated by $F''$ for coincident eigenvalues. This formula includes both the change quadratic in $X_1,P_1$ and the entropy Hessian. The diagonalization of $M_0$ uses its similarity transform to a Hermitian matrix. At zero transverse momentum and gap $6$, the direct coefficient agrees with the full Gaussian entropy subtraction within the script's $0.2\%$ tolerance for each sector and spacing. It remains usable at larger gaps where the full entropy difference falls below double-precision resolution. The reported large-gap values are quadratic responses.

Normal covariance integrals are evaluated on a horizontal complex contour inside the light branch point to avoid cancellation of oscillatory integrals at large distances. Changing the contour from imaginary normal momentum $0.8$ to $0.7$ agrees within the numerical tolerance in the zero-transverse comparison. Some integrated marginal modes at $a=0.10$ are numerically saturated at symplectic eigenvalue $1/2$. The integrated calculation adds a small positive momentum-covariance correction only to those near-pure modes to floor the squared margin. The reported sensitivity jointly varies the floor from $10^{-12}$ to $10^{-10}$ and the quadrature from $(1024,48,48)$ to $(896,40,40)$. The maximum relative difference in total response is $2.74\%$ at $a=0.15$ and $4.03\%$ at $a=0.10$ over the sampled gaps. This is a sensitivity comparison rather than a rigorous error estimate.

At zero transverse momentum the longitudinal tensor and clock form an exact two-field block, and four tensor components are independent free spectators. This splitting is exact for the spatial regions because the tensor basis change is independent of normal momentum. The rates after removing the fixed-transverse $d^{-1}$ factor, for the final interval $34.8$ to $36$, are:

| Spacing | Mixed shell measured | Mixed predicted | One spectator measured | Spectator predicted |
|---:|---:|---:|---:|---:|
| 0.15 | 1.93826 | 1.93893 | 1.99752 | 1.99813 |
| 0.10 | 1.93911 | 1.93977 | 1.99856 | 1.99917 |

The mixed shell contribution at this momentum exceeds the combined four spectators between gaps $27.6$ and $28.8$ at both spacings. At $d=36$ the ratios are $1.63$ and $1.61$, respectively. The mixed joint rates are $1.93832$ and $1.93916$ at the same final interval.

For generic transverse momentum the Hessian tensor direction depends on normal momentum, so the zero-transverse four-spectator split cannot be applied directly inside the integral. Two spectator directions do remain exactly independent: choose the transverse vector orthogonal to the transverse derivative symbol and symmetrize its tensor product with the slab normal and with the transverse derivative direction. Both are trace free and orthogonal to the mixing tensor for all normal momenta. The remaining three shell directions form the active block with the clock, which need not be purely the light branch. Subtracting the two independent scalar information responses from the total gives this block's contribution. It accounts for about $82.6\%$ and $82.2\%$ of the shell-only information at $d=36$ at the two spacings.

After removing the transverse-integrated $d^{-2}$ factor, the final interval $30$ to $36$ gives:

| Spacing | Total shell | Active shell block | Two independent spectators | Total joint |
|---:|---:|---:|---:|---:|
| 0.15 | 1.9620 | 1.9532 | 1.9986 | 1.9591 |
| 0.10 | 1.9608 | 1.9519 | 1.9965 | 1.9575 |

The integrated shell information at $d=36$ is approximately $5.78\times10^{-36}$ and $5.58\times10^{-36}$ nats per unit area. The active rates are closer to the predicted light rates than the full integrated rates, while the exactly separated fixed-momentum rates approach their respective predictions to within $0.001$. The finite-distance and regulator uncertainties are still too large to claim an integrated continuum exponent at this precision.

### Follow-up for the disjoint-slab calculation

🔴 [Later] Evaluate the branch amplitudes as functions of transverse momentum and compare a two-scale asymptotic expansion with the integrated active-block response. Refine the pure-mode treatment and vary the normal grid, transverse grid, and covariance floor independently. Use the asymptotic amplitudes to test the continuum extrapolation without interpreting disjoint-slab information as a local gravitational entropy coefficient.

## 3. Joint gravitational response in a single model

### Entropy-response filter

For the coupled clock–gravity candidate, use the regional algebra and normalized trace tested in the [cut-and-glue calculation](#implementation-order-and-decision-criteria). The vacuum Einstein composition test calibrates the boundary prescription. The microscopic candidate must also satisfy the entropy and geometric response criteria below.

This filter tests whether a candidate's microscopic entropy can be matched to its independently reconstructed geometry at the accuracy needed to start the joint gravitational response tests. The default target is the Einstein area term. A higher-derivative candidate may use a different geometric entropy functional and fixed quantity if both are specified independently before the comparison.

1. **Fix the observables and region.** Specify the microscopic vacuum, the regional algebra and which clock and shell variables it contains, the conditioning and replica prescription, and any bulk subtraction or local counterterms. Define the region as a geodesic ball in the independently reconstructed spatial metric on a specified physical clock slice. In a spacetime model use the slice through the ball center associated with the chosen observer direction. Track the same physical center and keep the ball's physical volume fixed during each variation. A flat plane can calibrate the area coefficient and a slab can diagnose correlations, but the gate is evaluated on these balls.
2. **Fix the normalization and perturbations.** Obtain $\eta_0>0$ from the vacuum area coefficient or a matched action calculation in the same regulator, without fitting it to perturbed-ball data or to the static force law. Define allowed perturbations independently through the candidate's generator and constraints. Test a nonzero scalar curvature or density response, a tensor response when the candidate has that sector, and available control perturbations that test spurious uniform or angular entropy responses. Include multiple ball centers, radii, and perturbation profiles or wavelengths. When a Lorentzian metric and observer family are available, include several observer directions and test uniformity on a declared domain. State explicitly which perturbations and directions the candidate can realize.
3. **Measure the residual at fixed volume.** For the Einstein target, evaluate $R_{\rm UV}=\delta S_{\rm UV}|_V-\eta_0\,\delta A_h|_V$ under the Section 1 limit protocol. For a predeclared extension replace the area term and volume by the independently derived geometric entropy and fixed quantity. Report the signed residual, the coefficients of the $r^2$ and $r^4$ terms or bounds on them, and the numerical or analytic uncertainty. Require at least one independently computed nonzero geometric response at order $r^4$ so that a vanishing residual on symmetry-null tests cannot suffice.

**Pass.** For the declared model and perturbation class, show $R_{\rm UV}=o(\eta_0 r^4/R_*^2)$ in the stated limit, with a bound or convergence analysis that resolves the $r^4$ coefficient and includes a nonzero geometric test. The same normalization and regional prescription must work across the test family. Numerical work must report the probed class and resolutions. An extension beyond that class requires its own test.

**Fail.** A controlled nonzero $r^2$ or $r^4$ residual on an allowed perturbation rejects the candidate under the tested entropy functional and fixed-quantity prescription. A proposed change to that prescription requires independent justification and a new test across the same perturbation family.

**Inconclusive.** Leave the gate open if the uncertainty can hide an $r^4$ residual, the result depends on an unresolved order of limits or regulator choice, the regional algebra or subtraction is ambiguous, or only symmetry-null or planar tests are available. Missing tensor or observer tests also keep the full gate open if those sectors are part of the candidate's intended scope.

🟠 [Next] Extend the initial assessment to a candidate with independently specified dynamics and a controlled nonuniform entropy calculation. A pass advances the stated model and perturbation class to the joint response tests below. It does not establish the CFT modular balance, static coupling match, or massless TT dynamics; those checks remain part of Section 3.

### Initial filter assessment

| Candidate or comparison | Result under the stated prescription |
|---|---|
| Isotropic bond family with the Section 1 positive-hopping generator | **Fail**. The independently defined energy window contains the nonuniform tangent, and its fixed-volume response leaves a controlled nonzero $r^4$ residual. Other generators require their own admissibility test. |
| Static shell comparison with an independent nonzero shell entropy and the Einstein area target | **Fail** for the admitted conserved source in the comparison. The integrated shell term survives at order $r^4$ for generic nonzero coupling and Fourier amplitude. This classifies the stated entropy functional, not a completed microscopic candidate. |
| Linearly driven Gaussian shell with synchronized clock | **Inconclusive** for the full gate. The independent source-dependent shell entropy vanishes at fixed geometry. The minimal smooth effective-metric completion has mismatched leading Einstein coefficients for $v\ne1$. At $v=1$ the leading coefficients match and the isolated metric $R^2$ response is known; the projected connection has zero linear canonical response about the trivial flat frame. The full curved-ball trace and dynamical-clock tests remain open. |
| Clock-tensor slab models | **Inconclusive** for the gravitational entropy filter. Spatial mutual information removes local area terms and therefore does not test the required fixed-volume ball coefficient. |

No microscopic candidate has passed the full gate. Prioritize a model whose regional entropy and geometric vacuum response can be computed in the same regulator before extending the joint gravity comparison.

### Joint response checks

Check the candidate's vacuum, self-adjoint generator, clock convention, and preservation of the dynamical constraints.

1. Check for exactly two gapless TT polarizations with positive energy and linear dispersion. Compare their limiting speed with that of matter in the same reconstructed geometry.
2. Define the matter stress tensor independently and verify conservation. Compute the static density response and infer $G_{\mathrm N}$ from the Poisson coefficient.
3. Compute the entropy area coefficient from the same vacuum. Test $4\eta G_{\mathrm N}=1$ and the fixed-volume entropy balance for multiple excitations and observer directions with the same normalization.
4. Record where any mismatch occurs and revise the dependent conclusions. A model passes when the radiative, static, and entropy responses agree.

## Later and pending work

- 🔴 [Later] Determine when dynamics selects a stable $3+1$-dimensional phase without a prescribed spatial lattice or dimension.
- 🔴 [Later] Analyze nonconformal modular response, nonlinear constraint closure, and higher-curvature corrections. Higher derivatives can require changes to the entropy functional and the geometric quantity held fixed. [Bueno et al., *Entanglement equilibrium for higher order gravity*](https://arxiv.org/abs/1612.04374)
- 🔴 [Later] Predict the area coefficient and effective action couplings from microscopic parameters, then calculate an observable deviation from general relativity.
- ⭕️ [Pending] Observational or experimental testing of a quantitative QIEG-specific prediction.

## Consistency checks for every stage

Record the input geometry, symmetries, and fitted parameters. Check signs, units, and boundary conditions. For dimensionless entropy $[\eta]=L^{-2}$ and $G_{\mathrm N}=c^3/(4\hbar\eta)$ in SI units. Use the Section 1 limit protocol for curvature tests and document any justified exchange of limits. Recheck dependent conclusions after finding a contradiction. Preserve the nearest-neighbor anisotropy, the quadratic critical dispersion, and the TT and static linearized responses as reference cases.
