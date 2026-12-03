# Quantum Information Emergent Gravity (QIEG) Research Roadmap

Updated 4 December 2026

## Current research decision

- 🟠 [Next] Trace the first discrepancy between source-free ADM evolution and the independent vacuum master field on nested radial meshes. Preserve the same collar, wall, seam and state. [Current ADM plan](docs/roadmap/00_overview.md#current-research-decision)
- 🟠 [Next] In the companion clock chain, tighten the source-step dependence of the entropy error. Two finite-step responses are negative at $a=1/32$, while the finer-grid and continuum signs remain open. [Clock-chain results](docs/roadmap/04_benchmarks_and_open_problems.md)
- 🟠 [Next] Match the radial gravitational boundary action and the microscopic determinant before using the moving collar to decide the fixed-generalized-volume $r^4$ residual. [Collar and entropy response](docs/roadmap/03_collar_and_entropy_response.md#proper-distance-collar-and-the-moving-vacuum-contribution)
- 🟢 [Done] Verify the classical tilted collar with oriented GHY faces and Hayward joints, and identify the zero-parameter Euclidean wall mode for the local induced-metric prescription. [Tilted collar](docs/roadmap/06_review_priorities.md#tilted-finite-time-caps) · [Wall symbol and determinant priorities](docs/roadmap/06_review_priorities.md#euclidean-wall-symbol-before-determinant-matching)
- 🟢 [Done] Reduce the flat Euclidean normal embedding sector in two gauges and identify its surviving invariant wall bending and the independent shape-momentum response. [Normal embedding and shape momentum](docs/roadmap/06_review_priorities.md#normal-wall-embedding-and-displacement-momentum)
- 🟢 [Done] Match induced metrics and corner data in the finite planar and spherical Euclidean collars. At zero spectral parameter and nonzero time wave number, both embedding gauges retain the planar bend and remove all spherical kernel directions after the ghost quotient. [Coupled finite-collar boundary equations](docs/roadmap/06_review_priorities.md#coupled-finite-collar-boundary-equations)
- 🟢 [Done] Extend the spherical collar to $\ell=1,2$ with orthogonal caps. The two even-parity kernel directions are gauge directions at each $\ell$. The odd sectors already have trivial kernels. Neither embedding gauge leaves a physical bend. [Dipole and quadrupole sectors](docs/roadmap/06_review_priorities.md#dipole-and-quadrupole-sectors-with-orthogonal-caps)
- 🟢 [Done] Solve the static and complementary time sectors for $\ell=1,2$. The matched cap removes the static dipole's relative translation and rotation directions. Both gauges have trivial physical kernels in the matched systems. [Static and complementary time sectors](docs/roadmap/06_review_priorities.md#static-and-complementary-time-sectors)
- 🟢 [Done] Match the tilted cap and corner equations for $\ell=1,2$ in a finite mixed time basis. Independently recover the physical even-quadrupole instability of the Dirichlet annulus at half-width $1/8$. [Tilted caps and the Dirichlet vacuum obstruction](docs/roadmap/06_review_priorities.md#tilted-caps-and-the-dirichlet-vacuum-obstruction)
- ⭕️ [Pending] The stationary vacuum endpoint comparison requires an admissible state prescription for the unstable Dirichlet wall sector. [Vacuum obstruction](docs/roadmap/06_review_priorities.md#tilted-caps-and-the-dirichlet-vacuum-obstruction)
- 🟢 [Done] Derive the signed reduced symplectic form and normalized tilted-cap packet measure. Retain the even quadrupole instability and match the finite Lorentzian and Euclidean amplitudes and the trivial packet bend kernel in both gauges. [Reduced tilted-cap measure and finite packets](docs/roadmap/06_review_priorities.md#reduced-tilted-cap-measure-and-finite-gaussian-packets)
- 🟢 [Done] Remove the radial proper-time cutoff for the reduced quadrupole packet in a declared finite prescription. Match the tilted normal ghost determinant and its inverse trace factor, and verify the absence of a reduced packet bend zero mode. [Proper-time removal](docs/roadmap/06_review_priorities.md#proper-time-removal-in-the-reduced-quadrupole-and-normal-ghost-sector)
- ⭕️ [Pending] Determine the full covariant metric and ghost heat trace with the coupled boundary and corner domain. The local bending symbol still obstructs the usual strong-ellipticity argument. [Remaining determinant problem](docs/roadmap/06_review_priorities.md#proper-time-removal-in-the-reduced-quadrupole-and-normal-ghost-sector)
- 🟢 [Done] Derive the spectral Ward completion and verify the four-component ghost trace in the tilted domain. The inner-wall bending branch shifts to unbounded negative spectral parameter and blocks ordinary metric heat evolution. [High-momentum Ward rows and metric heat obstruction](docs/roadmap/06_review_priorities.md#high-momentum-ward-rows-and-obstruction-to-the-metric-heat-trace)
- ⭕️ [Pending] A full determinant and covariant amplitude comparison require a domain or contour that handles the inner-wall branch. [High-momentum obstruction](docs/roadmap/06_review_priorities.md#high-momentum-ward-rows-and-obstruction-to-the-metric-heat-trace)
- 🟢 [Done] Derive the constraint-first contour for the tested ADM blocks. The negative covariant branch violates a proper lapse constraint in both gauges. Continue the retained physical pair and its endpoint integrations from the real Lorentzian contour. [Constraint-first ADM contour](docs/roadmap/06_review_priorities.md#constraint-first-adm-contour-for-the-tilted-packet)
- 🟢 [Done] Match the proper quadrupole constraints, wall coordinate embeddings and corner trace rows on the common tilted gauge grid. Restore the wall first-jet gauge condition and resolve the high-frequency lapse witness before raising the cutoff. [Common tilted gauge grid](docs/roadmap/06_review_priorities.md#common-tilted-gauge-grid-and-order-of-constraint-projection)
- 🟢 [Done] Expand the Einstein–GHY action independently on the fixed-wall collar, recover the proper multiplier equations, and remove the finite-basis Schur term by matching the velocity and multiplier spaces. Check the bare tilted cap measure and the selected quadrupole transfer in both gauges. [Bare action and cap momentum](docs/roadmap/06_review_priorities.md#bare-einsteinghy-hessian-and-tilted-cap-momentum)
- 🟢 [Done] Derive the tilted endpoint phase and corner measure, transform the same packet into both gauge sections, and compare the determinant and bend kernel of the retained time-link system. [Tilted cap phase and corner measure](docs/roadmap/06_review_priorities.md#tilted-cap-phase-and-corner-measure)
- 🟢 [Done] Check bare ADM multiplier and wall charge variations on the same links. Resolve the high-frequency constraint witness, enlarge the quadrupole packet to thirteen configuration modes, and match the finite determinant and reduced cutoff limit in both gauges. [Charged ADM links](docs/roadmap/06_review_priorities.md#charged-adm-links-and-radial-cutoff)
- 🟢 [Done] Derive the wall-clock source shift and check the causal ordering of the two-wall charges. Confirm convergence of the sourced reduced quadrupole transfer and compare the finite determinant and bend kernel in both gauges. [Independent wall clocks](docs/roadmap/06_review_priorities.md#independent-wall-clocks-and-causal-charge-order)
- 🟢 [Done] Derive the York variational problem for independent conformal wall sizes, recover its signed cap measure, and match the unreduced Fourier wall determinant and reduced causal cutoff ratio in both gauges. [York wall deformation and causal cutoff](docs/roadmap/06_review_priorities.md#york-wall-deformation-and-causal-cutoff)
- 🟢 [Done] Keep the York coupling active across the tilted cap interval in the quadrupole, and verify the normalized determinant and packet kernel with shared local massive subtractions. [Unswitched York transfer](docs/roadmap/06_review_priorities.md#unswitched-york-transfer-and-angular-instability)
- 🟢 [Done] Establish the outer-wall large-angular-momentum obstruction to an unrestricted causal York limit in the same annulus. [Angular instability](docs/roadmap/06_review_priorities.md#unswitched-york-transfer-and-angular-instability)
- 🟢 [Done] Derive a two-wall material action that allows independent conformal size variations. Establish uniform high-angular energy and radial causal propagation for the constrained radiation, and identify low-angular instabilities. [Elastic wall action](docs/roadmap/06_review_priorities.md#elastic-wall-action-and-uniform-angular-evolution)
- 🟢 [Done] Compare the elastic quadrupole packet and finite bordered determinant in both gauges at the same tilt and fixed corner sizes. Confirm convergence under radial subtraction and a nonzero endpoint history gap in that sector. [Elastic quadrupole comparison](docs/roadmap/06_review_priorities.md#elastic-wall-action-and-uniform-angular-evolution)
- 🟢 [Done] Match the unreduced elastic wall pencils, ghost factors and tilted corner variations. Check the monopole and dipole charge kernels. Resolve the \(\ell^{1/3}\) turning-point loss and \(\ell^{2/3}\) Neumann-resonance loss in the inherited normal gauge trace. Establish the uniform outgoing ghost trace estimate. [Unreduced elastic wall symbols](docs/roadmap/06_review_priorities.md#unreduced-elastic-wall-symbols-and-the-glancing-ghost)
- 🟢 [Done] Insert the outgoing gauge in the unreduced wall and tilted corner links. Prove angular causality of the coupled local curvature and wall sizes, including the exceptional charge sectors. Match the same quadrupole packet in both gauges and test the common signed contour and the isolated negative branch subtraction. [Outgoing elastic chart](docs/roadmap/06_review_priorities.md#outgoing-elastic-chart-and-angular-causality)
- 🟢 [Done] Separate all four signed wall branches from the reduced propagating determinant. Match the radial curvature logarithm and the angular coefficients to exact spectral and independent radial discretization checks. Identify the mixed logarithm in the ordered scheme and check a joint smooth contour cutoff. [Wall and propagation ultraviolet coefficients](docs/roadmap/06_review_priorities.md#ultraviolet-separation-of-wall-modes-and-radial-propagation)
- 🟢 [Done] Restore the proper-time references and stationary reduced logarithms. Verify the Dirichlet corner control and the full odd Robin trace independently. Find the critical Wick-rotated ghost obstruction, verify a subcritical chart with the same packet, and exclude a separate negative metric branch by the ADM constraints. [Proper-time reference and Wick-domain audit](docs/roadmap/06_review_priorities.md#proper-time-reference-and-wick-domain-audit)
- 🟢 [Done] Derive the tilted monopole ADM quotient and corner contribution. Verify the same canonical measure in the proper areal and radial-metric gauges. Compare a common projected regulator in the retained quadrupole packet and compute local tilted joint heat controls. [Constraint-first measure and tilted joint controls](docs/roadmap/06_review_priorities.md#constraint-first-measure-and-tilted-joint-controls)
- 🟠 [Next] Extend the projected regulator to the unreduced radiative lattice. Match the extrinsic tilted-joint terms and the metric and oblique-ghost corner coefficients in the same cutoff before the all-mode determinant comparison. [Constrained continuum comparison](docs/roadmap/06_review_priorities.md#constraint-first-measure-and-tilted-joint-controls)
- 🟢 [Done] Add a reference control that compares static clock redshift, free fall, and transported tides under the joint-response protocol. [Clock and free-fall control](docs/roadmap/05_joint_response.md#clock-redshift-free-fall-and-tides)
- 🟢 [Done] Compare the same finite-resolution spatial readout and moving interval in laboratory and measured-rod coordinates on the zero-reading clock slice. The position distribution, record-conditioned von Neumann response, and spatial-record-erased Rényi 2 response agree between frames under refinement. [Moving-interval benchmark](docs/roadmap/07_relational_position.md#moving-interval-benchmark)
- 🟢 [Done] Match the relative position distribution, the clock surface, and the proper-width moving interval response in both frames with a dynamically coupled spatial reference. Compare independently varied readout noises and retain subcell endpoint motion. [Dynamical rod benchmark](docs/roadmap/07_relational_position.md#dynamical-rod-on-a-nonuniform-clock-slice)
- 🟢 [Done] Certify a spacelike Gaussian record domain and bound the omitted tail. Match the record-averaged and erased responses in both frames, with a nonzero erased Rényi 2 gap on the fixed-rank interval algebra. [Coupled record averaging and erasure](docs/roadmap/07_relational_position.md#averaging-and-erasing-the-coupled-records)
- 🟢 [Done] Resolve the rod-record integral at proper endpoint crossings. Match the erased response at fixed 12- and 16-mode cutoffs under lattice refinement. [Endpoint quadrature and increasing mode rank](docs/roadmap/07_relational_position.md#endpoint-quadrature-and-increasing-mode-rank)
- 🟢 [Done] Check finite-delay relative position repeatability with both measurement disturbances and the same physical instrument in both frames. [Relative position repeatability](docs/roadmap/07_relational_position.md#relative-position-repeatability-after-a-delay)
- 🟠 [Next] Control the final lattice modes with an independent interval identification and uniform record quadrature. Add finite tests of correlation-derived distance and causal propagation. [Relational position and emergent geometry](docs/roadmap/07_relational_position.md)
- 🔴 [Later] Test layer-derived dimension and spinor Lorentzian kinematics against independent geometry and gravity controls. [Graph dimension](docs/roadmap/07_relational_position.md#correlation-geometry-and-causal-dynamics) · [Spinor kinematics](docs/roadmap/07_relational_position.md#spinor-kinematics-and-a-gravitational-test)

## Research index

| Topic | Records |
| --- | --- |
| Scope, decisions and consistency checks | [Research overview](docs/roadmap/00_overview.md) |
| Geometry, conditional Einstein response and the bond counterexample | [Theory foundations](docs/roadmap/01_theory_foundations.md) |
| Einstein comparison and spherical junction | [ADM and master variables](docs/roadmap/02_adm_and_master_variables.md) · [Sewing and boundary evolution](docs/roadmap/02b_adm_sewing.md) · [Constraint closure and physical scale](docs/roadmap/02c_adm_constraint_closure.md) |
| Curved balls, proper-distance collars and clock entropy | [Collar and entropy response](docs/roadmap/03_collar_and_entropy_response.md) · [Ultraviolet matching](docs/roadmap/03b_ultraviolet_matching.md) |
| Independent lattice controls | [Companion lattice benchmarks](docs/roadmap/04_benchmarks_and_open_problems.md) · [Clock replicas and separated slabs](docs/roadmap/04b_clock_replica_and_slabs.md) |
| Microscopic pass criteria | [Entropy-response filter and joint response](docs/roadmap/05_joint_response.md#entropy-response-filter) |
| Relational observables, causal geometry and spinors | [Relational position and emergent geometry](docs/roadmap/07_relational_position.md) |
| Review decisions and research output | [Research and reproducibility priorities](docs/roadmap/06_review_priorities.md) · [Area-response manuscript draft](docs/area_response_filter_draft.md) |

## Status

- 🟢 [Done] implemented in the current codebase
- 🟠 [Next] high-priority unfinished work
- 🔴 [Later] planned, but not the closest next step
- ⭕️ [Pending] On hold when the development environment cannot run the test.

## Previous section links

<a id="boundary-evolution-of-independent-radiative-data"></a>
- [Boundary evolution of independent radiative data](docs/roadmap/02c_adm_constraint_closure.md#boundary-evolution-of-independent-radiative-data)
<a id="bulk-master-field-through-constraint-preservation"></a>
- [Bulk master field through constraint preservation](docs/roadmap/02c_adm_constraint_closure.md#bulk-master-field-through-constraint-preservation)
<a id="classification-of-the-four-sampled-master-directions"></a>
- [Classification of the four sampled master directions](docs/roadmap/02c_adm_constraint_closure.md#classification-of-the-four-sampled-master-directions)
<a id="entropy-response-filter"></a>
- [Entropy response filter](docs/roadmap/05_joint_response.md#entropy-response-filter)
<a id="implementation-order-and-decision-criteria"></a>
- [Implementation order and decision criteria](docs/roadmap/02_adm_and_master_variables.md#implementation-order-and-decision-criteria)
<a id="nested-radial-and-constraint-space-refinement"></a>
- [Nested radial and constraint space refinement](docs/roadmap/02c_adm_constraint_closure.md#nested-radial-and-constraint-space-refinement)
<a id="order-of-limits-for-a-curvature-measurement"></a>
- [Order of limits for a curvature measurement](docs/roadmap/01_theory_foundations.md#order-of-limits-for-a-curvature-measurement)
<a id="origin-of-the-null-modes-relative-time-refinement-and-same-state-composition"></a>
- [Origin of the null modes relative time refinement and same state composition](docs/roadmap/02b_adm_sewing.md#origin-of-the-null-modes-relative-time-refinement-and-same-state-composition)
<a id="preservation-of-seam-matched-master-initial-data"></a>
- [Preservation of seam matched master initial data](docs/roadmap/02c_adm_constraint_closure.md#preservation-of-seam-matched-master-initial-data)
<a id="proper-lapse-moments-at-the-inserted-knots"></a>
- [Proper lapse moments at the inserted knots](docs/roadmap/02c_adm_constraint_closure.md#proper-lapse-moments-at-the-inserted-knots)
<a id="smooth-adm-variation-and-dynamical-boundary-response"></a>
- [Smooth adm variation and dynamical boundary response](docs/roadmap/02b_adm_sewing.md#smooth-adm-variation-and-dynamical-boundary-response)
<a id="source-coupling-and-independent-radial-and-temporal-refinement"></a>
- [Source coupling and independent radial and temporal refinement](docs/roadmap/02b_adm_sewing.md#source-coupling-and-independent-radial-and-temporal-refinement)
<a id="terminal-adm-compatibility-of-the-fixed-source"></a>
- [Terminal adm compatibility of the fixed source](docs/roadmap/02c_adm_constraint_closure.md#terminal-adm-compatibility-of-the-fixed-source)
<a id="uniform-multiplier-cutoff-through-closure"></a>
- [Uniform multiplier cutoff through closure](docs/roadmap/02c_adm_constraint_closure.md#uniform-multiplier-cutoff-through-closure)
