# Research objective, decisions and scope

[Roadmap index](../../roadmap.md)

## Research objective and current scope

QIEG studies whether entropy and spacetime geometry emerge from the same quantum information structure. The microscopic inputs are a subsystem structure, a quantum state, and a self-adjoint Hamiltonian or constraint. The goal is to derive spatial geometry, causal dynamics, and a gravitational response with the same independently calculated coupling in one model.

At low energies, a smooth Lorentzian metric, a local conformal vacuum, an orientation-independent area coefficient, and fixed-volume entanglement equilibrium give the linearized semiclassical Einstein equation. In natural units, the matching is $G_{\mathrm N}=1/(4\eta)$. Its covariant two-derivative completion is $G_{\mu\nu}+\Lambda g_{\mu\nu}=8\pi G_{\mathrm N}\langle T_{\mu\nu}\rangle$. The completion uses the additional assumption of a two-derivative metric effective theory. Microscopic equilibrium and the values of $\eta$ and $\Lambda$ remain open. [Jacobson, *Entanglement Equilibrium and the Einstein Equation*](https://arxiv.org/abs/1505.04753) · [Casini, Huerta, and Myers, spherical modular flow](https://arxiv.org/abs/1102.0440)

## How the research components fit together

| Component | What it establishes for the next calculation |
| --- | --- |
| Microscopic geometry and dynamics | The subsystem, state and generator define the candidate's distance and propagation measurements. Shared-state counterexamples test which claims require dynamics. [Theory foundations](01_theory_foundations.md) · [Relational position](07_relational_position.md) |
| Physical region and entropy | Clock and rod controls test how the region and algebra are identified. Moving-ball and collar controls specify the geometric variation, matter response and regulator before comparing entropy with area. [Independent lattice controls](04_benchmarks_and_open_problems.md) · [Collar and entropy response](03_collar_and_entropy_response.md) |
| Regional measure and constraints | The vacuum Einstein reference provides independent master-field dynamics. ADM constraint preservation tests whether the junction calculation reproduces those dynamics with the same boundary data. This benchmark supplies the method check for comparing cut and uncut measures. [Master variables](02_adm_and_master_variables.md) · [Constraint closure](02c_adm_constraint_closure.md) |
| Joint microscopic test | One candidate must give the entropy response, static coupling and tensor propagation on the same physical input. The independently measured area coefficient is compared with the gravitational coupling in that candidate. [Joint response](05_joint_response.md) |

The active ADM calculation starts with the [time-link assembly](../../experiments/einstein_compact_link_precision.py). The [profile calculation](../../experiments/einstein_stage_fifteen_profiles.py) exports the lifted equations and gauge frames. The [nested replay](../../experiments/einstein_stage_fifteen_nested.py) fixes one phase and maps it onto the valid radial charts. The [response replay](../../experiments/einstein_stage_fifteen_response.py) and [tangent comparison](../../experiments/einstein_stage_fifteen_tangent.py) use those same rows and that state to compare pairing and corrections across meshes. Changes to the tensor basis, the endpoint conditions or the state must be checked at the corresponding earlier step before interpreting a change in the response.

## Status

- 🟢 [Done] Implemented in the current workspace
- 🟠 [Next] High-priority unfinished work
- 🔴 [Later] Planned work after the nearest milestones
- ⭕️ [Pending] On hold because it cannot be tested in the development environment

## Current research decision

Retain the microscopic emergence objective. Give the source-free vacuum Einstein benchmark the next calculation. Its reference dynamics are independently available in master variables, so it can distinguish a discretization error from a restriction imposed by the continuum junction or boundary state.

Follow the [project decision order](../../roadmap.md#current-research-decision) for the next fixed-grid comparison. The higher-derivative ball, curved collar, null-cut and relational-clock comparisons have explicit prerequisites and separate acceptance checks. [Review priorities](06_review_priorities.md)

- 🟢 [Done] On two four-cell subdivisions the exactly represented regular $p=3$ lift passes the primary junction conditions and fails a stage 6 preservation row through the bulk spatial Hamiltonian. The sampled field is still reachable through stage 49 with coarse lapse tests. The first loss of master rank occurs at stage 50, or at stage 42 on imposing the four additional lapse moments. These are two knot placements at the same resolution. The continuum origin of the loss remains open. [Preservation results](02c_adm_constraint_closure.md#preservation-of-seam-matched-master-initial-data)
- 🔴 [Later] Revisit the $p=3$ and $p=8$ polynomial profiles as finite-regularity controls once the compact smooth packet has a resolved evolution. The location of the first seam mismatch depends on the derivative order.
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

🟢 [Done] Reconstruct the compact master displacement at common radial nodes and its independent momentum from weak ADM moments. Compare initial data, time derivatives, constraint tangency, and the canonical pairing on the three-, four-, and five-cell meshes with fixed three-cell lapse and shift spaces. Test the joint fit at a bounded distance from the reference data and quantify the symplectic coupling of unobserved directions. [Compact phase-space benchmark](02c_adm_constraint_closure.md#independent-compact-master-displacement-and-momentum)

🟢 [Done] Compare the weak spatial force of the smooth packet with its continuum value in both seam channels. A force-aware displacement fit reduces the early defects. For a spline packet that already satisfies the bulk constraints, the boundary-charge completion preserves its independently specified momentum and recovers both master time derivatives and the canonical pairing. [Compact seam and force benchmarks](02c_adm_constraint_closure.md#weak-spatial-force-and-the-compact-seam)

🟢 [Done] Construct a compact strong-momentum spline lift for the smooth packet and satisfy the finite primary conditions by projecting its scalar coefficients and completing the boundary charges. Check both master time derivatives and the canonical pairing with the original weak-force fit and a compact displacement through the first preservation step. [Compact spline phase benchmark](02c_adm_constraint_closure.md#constraint-compatible-lift-of-the-smooth-master-momentum)

🟢 [Done] Refine the compact displacement within the packet support at fixed momentum. Compare the master acceleration and pairing, and measure the shift residual in the production trial space and in a matched space. Replay the original finite-chart pair through stage 8. [Local displacement refinement](02c_adm_constraint_closure.md#local-displacement-refinement-and-the-range-of-the-shift)

🟢 [Done] Assemble the locally refined displacement, matched shift and spatial force lifts in one ADM time-link system. Recover the initial master derivatives and verify the knot-jump cancellation in both gauges on the resolved charts. [Unified ADM time link](02c_adm_constraint_closure.md#refined-displacement-and-shift-in-one-adm-time-link)

🟢 [Done] Rebuild the refined link at multiprecision with rational spline knots. Resolve the primary and preservation ranks independently in both gauges and track the stage-5 and stage-6 residuals with the physical momentum fixed. [Multiprecision preservation](02c_adm_constraint_closure.md#multiprecision-assembly-and-preservation-of-the-refined-link)

🟢 [Done] Resolve the stage-5 and stage-6 contributions of the ADM action and directly measure both gauge-local unnormalized preservation residuals at fixed compact momentum. [ADM term trace](02c_adm_constraint_closure.md#adm-terms-in-the-stage-5-and-stage-6-preservation-equations)

🟢 [Done] Evaluate independent master time derivatives on the fixed packet. The stage-5 residual is reproduced by the continuum velocity. At stage 6 the analytic lapse term accounts for the difference between the master acceleration and the existing ADM link. [Independent master evolution](02c_adm_constraint_closure.md#independent-master-evolution-at-stages-5-and-6)

🟢 [Done] Add the compact analytic lapse smearing space. Recover the master evolution in the lapse quotient and compare both preservation chains with free charge completion. A rank-one kinetic null response restores the original seam data in the initial-state equations. [Compact lapse completion](02c_adm_constraint_closure.md#compact-lapse-completion-in-the-adm-link)

🟢 [Done] Include the seam-active kinetic null velocity in the time link. Recover the original charge data and compare the affine preservation equations between gauges. The original and enlarged lapse links both give a stage-2 momentum residual when all six charges are prescribed. [Fixed-charge preservation](02c_adm_constraint_closure.md#adm-preservation-at-the-original-boundary-charges)

🟢 [Done] Identify the opposite boost rates required by the original initial momentum packet. Fix the three oriented charge sums and evolve the face differences through the seam equations. The stage-2 momentum obstruction drops to numerical precision in both gauges on the 8-, 16- and 32-panel refinements. [ADM boundary charge evolution](02c_adm_constraint_closure.md#which-adm-boundary-charges-can-remain-fixed)

🟢 [Done] Refine the radial panels at fixed multiplier cutoff and vary the cutoff on fixed matrices. The boost rate changes sign under radial refinement in both gauges. Trace the stage-5 and stage-6 residuals with fixed charge sums to the bulk kinetic and spatial terms. [Boost-rate convergence and term trace](02c_adm_constraint_closure.md#boost-charge-rates-and-adm-terms-with-conserved-charge-sums)

🟢 [Done] Identify the weakest retained stage-1 multiplier direction and trace its response through the face-charge and energy matching equations. Compare regular and shifted knot spaces at the same initial charge vector. The projected master derivatives recover the late preservation contractions on each discrete spline. [Multiplier spectrum and master derivatives](02c_adm_constraint_closure.md#multiplier-directions-carrying-the-boost-response)

🟢 [Done] Refine the boundary energy and area tests on the same mesh. Resolve the weak direction at the lower cutoff on the finest collar. Include the analytic compact packet and its lapse and shift tests and measure the affine corrections in both gauge sections. [Joint collar and smooth-packet verification](02c_adm_constraint_closure.md#joint-collar-refinement-of-the-energy-and-area-tests)

🟢 [Done] Split the weak-mode forcing and the stage-5 preservation residual into contributions from the bare master packet, the imposed charges, and the primary projection. Track the same weak direction at eight collar panels and compare the independent stage-6 master acceleration with the finite ADM residual. [Initial charge preparation](02c_adm_constraint_closure.md#initial-charge-preparation-in-the-preservation-chain)

🟢 [Done] Trace the stage-3 contribution to the original ADM equations and compare a separate analytic packet at the original initial charges. Resolve the stage-5 and stage-6 residuals and boost response on two interior grids and three collar resolutions in both gauges. [Stage-3 origin and independent packet](02c_adm_constraint_closure.md#origin-of-the-stage-3-condition-and-an-independent-smooth-packet)

🟢 [Done] Compare the two packets on a shared ADM link through stage 8 in both frames. Collar refinement suppresses both residuals, and the interior sequence remains nonmonotone. On the finest collar the original charges dominate the weak forcing while the total boost rate is much smaller. [Shared-space grid comparisons](02c_adm_constraint_closure.md#shared-space-grid-comparisons)

🟢 [Done] Include both analytic canonical momenta in the shared ADM chart and verify the weak master-momentum probes and canonical pairing. With the tensor momentum projection error reduced to working precision, the stage-6 residual still increases under interior refinement at fixed collar on the original packet. The weak boost contribution remains comparable to the preceding calculation while the projected total shrinks. [Analytic canonical momenta](02c_adm_constraint_closure.md#analytic-canonical-momenta-in-the-shared-tensor-chart)

🟢 [Done] Vary quadrature independently at fixed grids, charge levels, rank cutoffs and working precision. Resolve stable stage-6 residuals and suppress the unresolved boost gain by eleven or more orders. The independent packet's projected boost sign changes with order. [Fixed-charge quadrature sweep](02c_adm_constraint_closure.md#fixed-charge-quadrature-sweep)

🟠 [Next] Refine the interior and collar independently at quadrature orders checked on the new grids. Test which multiplier directions still act after subsequent preservation conditions before assigning physical meaning to the projected boost. [Project decision order](../../roadmap.md#current-research-decision)

## Established results

| Test | Result |
|---|---|
| Nearest-neighbor Bell pairs | The diffusion window has spectral dimension three. Shortest paths converge locally to Manhattan distance. The diffusion metric is Euclidean, and the pullback of the BKM metric from single-vertex states is degenerate because those states are identical. |
| Dynamics of a fixed vacuum | A sum of bond projectors and a hopping Hamiltonian can share the same unique vacuum while producing different propagation. At critical positive hopping, the dispersive branch closes quadratically and the vacuum becomes degenerate. |
| Linearized gravity benchmark | First-class constraints leave two positive-energy transverse-traceless (TT) polarizations. The Hamiltonian constraint with a conserved matter source controls the static Newtonian response. A periodic Poisson problem requires a mean-zero density perturbation. An isolated positive mass uses asymptotically flat boundary conditions. |
| Planar entropy | The nearest-neighbor area density is proportional to $\lVert n\rVert_1$ and varies by a factor of $\sqrt3$ with the unit normal $n$. An asymptotically uniform distribution of bond directions makes the planar entropy density and long-wavelength diffusion isotropic. The baseline coefficient is set by the chosen bond entanglement. |

## Later and pending work

- 🔴 [Later] Determine when dynamics selects a stable $3+1$-dimensional phase without a prescribed spatial lattice or dimension.
- 🔴 [Later] Analyze nonconformal modular response, nonlinear constraint closure, and higher-curvature corrections. Higher derivatives can require changes to the entropy functional and the geometric quantity held fixed. [Bueno et al., *Entanglement equilibrium for higher order gravity*](https://arxiv.org/abs/1612.04374)
- 🔴 [Later] Predict the area coefficient and effective action couplings from microscopic parameters, then calculate an observable deviation from general relativity.
- ⭕️ [Pending] Observational or experimental testing of a quantitative QIEG-specific prediction.

## Consistency checks for every stage

Record the input geometry, symmetries, and fitted parameters. Check signs, units, and boundary conditions. For dimensionless entropy $[\eta]=L^{-2}$ and $G_{\mathrm N}=c^3/(4\hbar\eta)$ in SI units. Use the Section 1 limit protocol for curvature tests and document any justified exchange of limits. Recheck dependent conclusions after finding a contradiction. Preserve the nearest-neighbor anisotropy, the quadratic critical dispersion, and the TT and static linearized responses as reference cases.
