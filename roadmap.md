# Quantum Information Emergent Gravity (QIEG) Research Roadmap

Updated 3 December 2026

## Current research decision

- 🟠 [Next] Trace the first discrepancy between source-free ADM evolution and the independent vacuum master field on nested radial meshes. Preserve the same collar, wall, seam and state. [Current ADM plan](docs/roadmap/00_overview.md#current-research-decision)
- 🟠 [Next] In the companion clock chain, tighten the source-step dependence of the entropy error. Two finite-step responses are negative at $a=1/32$, while the finer-grid and continuum signs remain open. [Clock-chain results](docs/roadmap/04_benchmarks_and_open_problems.md)
- 🟠 [Next] Match the radial gravitational boundary action and the microscopic determinant before using the moving collar to decide the fixed-generalized-volume $r^4$ residual. [Collar and entropy response](docs/roadmap/03_collar_and_entropy_response.md#proper-distance-collar-and-the-moving-vacuum-contribution)
- 🟢 [Done] Verify the classical tilted collar with oriented GHY faces and Hayward joints, and identify the zero-parameter Euclidean wall mode for the local induced-metric prescription. [Tilted collar](docs/roadmap/06_review_priorities.md#tilted-finite-time-caps) · [Wall symbol and determinant priorities](docs/roadmap/06_review_priorities.md#euclidean-wall-symbol-before-determinant-matching)
- 🟢 [Done] Reduce the flat Euclidean normal embedding sector in two gauges and identify its surviving invariant wall bending and the independent shape-momentum response. [Normal embedding and shape momentum](docs/roadmap/06_review_priorities.md#normal-wall-embedding-and-displacement-momentum)
- 🟢 [Done] Match induced metrics and corner data in the finite planar and spherical Euclidean collars. At zero spectral parameter and nonzero time wave number, both embedding gauges retain the planar bend and remove all spherical kernel directions after the ghost quotient. [Coupled finite-collar boundary equations](docs/roadmap/06_review_priorities.md#coupled-finite-collar-boundary-equations)
- 🟢 [Done] Extend the spherical collar to $\ell=1,2$ with orthogonal caps. The two even-parity kernel directions are gauge directions at each $\ell$. The odd sectors already have trivial kernels. Neither embedding gauge leaves a physical bend. [Dipole and quadrupole sectors](docs/roadmap/06_review_priorities.md#dipole-and-quadrupole-sectors-with-orthogonal-caps)
- 🟢 [Done] Add a reference control that compares static clock redshift, free fall, and transported tides under the joint-response protocol. [Clock and free-fall control](docs/roadmap/05_joint_response.md#clock-redshift-free-fall-and-tides)

## Research index

| Topic | Records |
| --- | --- |
| Scope, decisions and consistency checks | [Research overview](docs/roadmap/00_overview.md) |
| Geometry, conditional Einstein response and the bond counterexample | [Theory foundations](docs/roadmap/01_theory_foundations.md) |
| Einstein comparison and spherical junction | [ADM and master variables](docs/roadmap/02_adm_and_master_variables.md) · [Sewing and boundary evolution](docs/roadmap/02b_adm_sewing.md) · [Constraint closure and physical scale](docs/roadmap/02c_adm_constraint_closure.md) |
| Curved balls, proper-distance collars and clock entropy | [Collar and entropy response](docs/roadmap/03_collar_and_entropy_response.md) · [Ultraviolet matching](docs/roadmap/03b_ultraviolet_matching.md) |
| Independent lattice controls | [Companion lattice benchmarks](docs/roadmap/04_benchmarks_and_open_problems.md) · [Clock replicas and separated slabs](docs/roadmap/04b_clock_replica_and_slabs.md) |
| Microscopic pass criteria | [Entropy-response filter and joint response](docs/roadmap/05_joint_response.md#entropy-response-filter) |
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
