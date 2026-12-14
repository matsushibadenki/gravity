# Quantum Information Emergent Gravity (QIEG) Research

QIEG studies whether entropy and spacetime geometry emerge from the same quantum information structure. The microscopic inputs are a subsystem structure, a quantum state, and a self-adjoint Hamiltonian or constraint. The goal is to derive spatial geometry, causal dynamics, and a gravitational response with the same independently calculated coupling in one model.

```mermaid
flowchart TD
    A[Microscopic state and generator] --> B[Reconstructed geometry and dynamics]
    A --> C[Regional entropy on a physical clock slice]
    F[Vacuum ADM gluing control] -.-> C
    B --> D[Entropy-response filter]
    C --> D
    D --> E[Joint static and radiative checks]
```

- [Current research and document index](roadmap.md)
- [Physical decisions from the research review](docs/roadmap/06_review_priorities.md)
- [Area-response filter and low-energy counterexample draft](docs/area_response_filter_draft.md)

## Research assessment

QIEG has developed a testable research program with analytic response conditions, explicit counterexamples, and reproducible numerical benchmarks. A unified microscopic derivation of gravity remains open. Its central requirement is a single model whose physical states and regional algebra give the same Newton coupling through vacuum entropy and static response, together with the corresponding causal propagation and tensor dynamics. [Microscopic pass criteria](docs/roadmap/05_joint_response.md#entropy-response-filter)

- **Strongest result.** The conditional linearized Einstein response gives \(G_{\rm N}=1/(4\eta)\) under the vacuum modular and entropy stationarity assumptions. The positive-hopping bond model supplies a low-energy \(r^4\) counterexample even though its flat reference satisfies the area-law calibration. Together these results make physical entropy response a discriminating test for microscopic candidates. [Area-response filter and counterexample](docs/area_response_filter_draft.md)
- **Main obstacle.** The source-free ADM calculation still needs to reproduce the independent master-field evolution for the same displacement, conjugate momentum, seam, and endpoint data under refinement. The moving-ball \(r^4\) comparison also requires the gravitational determinant, constraint and state variations, and boundary entropy to share one regulator and one generalized-volume prescription. The finite residuals measured in individual prescriptions cannot settle that comparison. [Vacuum ADM benchmark](docs/roadmap/00_overview.md#current-research-decision) · [Collar and entropy response](docs/roadmap/03_collar_and_entropy_response.md#proper-distance-collar-and-the-moving-vacuum-contribution)
- **Role of the clock and rod model.** This independent lattice control tests relational region selection, record erasure, and cutoff sensitivity. Several fixed-rank responses are negative and agree between the tested descriptions. The direct quadrature refinements resolve the 31-to-32-mode increment changes below \(5\times10^{-8}\) for each map at \(a=1/32\). With the combined rule, full nominal responses remain negative on all three lattices through \(a=1/40\). The two maps differ at each tested lattice. Both extrapolation choices give negative responses, and their numerical allowances leave the common-limit question open. A uniform tail bound is still needed for a continuum sign claim. [Direct pair comparisons](docs/roadmap/07_relational_position.md#direct-comparison-on-common-record-pairs) · [Full nominal cutoff](docs/roadmap/07_relational_position.md#full-nominal-cutoff-with-combined-quadrature)

### Priorities after the project review

| Question | Evidence and decision |
|---|---|
| Does an area law imply the required response? | The admitted bond perturbation gives $R_{\rm UV}/(\eta_0\,\delta A)\to-5$. The [small-ball regressions](docs/roadmap/01_theory_foundations.md#small-ball-numerical-control) now detect loss of this signal through floating-point cancellation. |
| Is the vacuum composition test ready? | Both packets reproduce the initial bulk pairing on the shared ADM chart, yet each chain adds a row at stage 8. At fixed collar resolution the stage-6 residual grows on the latest interior refinement. Separate quadrature error and unresolved multiplier sensitivity before interpreting a boost drift or extending the transfer. [ADM results](docs/roadmap/02c_adm_constraint_closure.md#analytic-canonical-momenta-in-the-shared-tensor-chart) |
| What would change the conclusion about gravity? | Demonstrate a common physical state and measure, then independently predict the ball entropy, static coupling and tensor propagation in one microscopic model. Neither a reduced determinant nor a finite clock-chain sign establishes this. [Decision order](roadmap.md#current-research-decision) |

### Current progress and open questions

- **Independent ADM refinements.** With eight collar panels, increasing the interior count from 16 to 32 raises the two stage-6 residuals by factors of 2.43 and 7.10. At 32 interior panels, refining the collar decreases both by nearly nine orders of magnitude. With 16 collar panels, a second interior refinement raises them by factors of 2.97 and 2.24. Gauss order and working precision reproduce the resolved residuals. Both packets retain a tangency defect at stage 8. The next test varies the ADM test functions contributing to stage 6 independently while holding the physical data fixed. [Crossed refinement](docs/roadmap/02c_adm_constraint_closure.md#first-crossed-refinement-at-fixed-collar)
- **Mode-resolved quantum correlations.** In the clock and rod vacuum, the selected narrow pairs are separable with nonzero mutual information. The wider local pairs retain positive logarithmic negativity on the tested boxes. The fixed variance witness misses the entangled width-2 matter–rod pair. For the uniform modes the localized mixing gives an $O(L^{-1})$ bound on negativity. Gaussian readout and erasure agree with the unchanged two-field marginal when the measurement acts on the third field and its outcomes are averaged on a fixed algebra. The comparison on moving intervals remains open. [Vacuum benchmark](docs/roadmap/07_relational_position.md#entanglement-of-extracted-vacuum-modes) · [Measurement control](docs/roadmap/07_relational_position.md#gaussian-measurements-on-the-preparation-slice)
- **Fixed-charge ADM quadrature.** With half-width $1/8$, a frozen initial charge target and 52 decimal digits, orders 20, 24 and 28 give the same preservation ranks through stage 6 for both packets in both gauges. Both stage-6 residuals and the original packet's stage-5 residual stabilize on each fixed grid. The independent packet's stage-5 residual falls by ten or more orders with increased quadrature. The response to unresolved stage-2 multipliers also falls by eleven or more orders, while the original packet's projected boost rate is stable at fixed mesh. The independent packet's boost changes sign along each order sequence. Terminal closure and the continuum boost remain open. [Fixed-charge quadrature sweep](docs/roadmap/02c_adm_constraint_closure.md#fixed-charge-quadrature-sweep)
- **Analytic canonical momentum.** Both packets use a shared tensor chart that includes their analytic momenta. The physical momentum moments and bulk pairing remain accurate after lapse restriction and primary preparation at the original boundary charges. The stage-6 residual increased on the tested interior refinements at the same collar width. [Analytic canonical momenta](docs/roadmap/02c_adm_constraint_closure.md#analytic-canonical-momenta-in-the-shared-tensor-chart)
- **Shared ADM space before momentum enrichment.** The two analytic packets used the same tensor, lapse, and shift spaces at the original initial face charges. Both gauges reproduced the normalized preservation tests. Both residuals decreased along the collar refinement and varied nonmonotonically with interior refinement. At 16 collar panels the common initial charges accounted for the weak multiplier's ratio of about $-0.00295518$. Its boost contribution was about $2.12\times10^{-4}$ while the total rate was sensitive to cancellation. [Shared ADM space](docs/roadmap/02c_adm_constraint_closure.md#two-smooth-packets-on-one-adm-trial-space)
- **ADM preservation.** The stage-3 contribution to stage 5 comes from bulk kinetic evolution. The inherited shift equation gives the largest term on the original 32-interior, two-collar control. An independent smooth packet at the same six initial charges and half-width $1/8$ gives decreasing stage-5 and stage-6 residuals on both collar sequences. At fixed collar resolution, doubling the interior panels reduces stage 5 and increases stage 6. Both frame gauges show this separation. The continuum limit and terminal closure remain open. [Stage-3 origin and independent packet](docs/roadmap/02c_adm_constraint_closure.md#origin-of-the-stage-3-condition-and-an-independent-smooth-packet)
- **Packet-adapted boost comparison.** In the preceding packet-adapted calculation with eight collar panels, the independent packet's total inner boost rate dropped from $5.54\times10^{-6}$ to $2.40\times10^{-7}$ between 16 and 32 interior panels. The identified weak multiplier contributed about $2.1\times10^{-4}$ on both grids. This comparison motivated the shared-space check of the cancellation in the total rate. [Crossed refinements](docs/roadmap/02c_adm_constraint_closure.md#independent-interior-and-collar-refinements)
- **Entropy-based gravity.** The conditional Einstein response supplies a calibration, and the positive-hopping counterexample supplies an exclusion test for the entropy-response filter. Matching the same physical clock slice, microscopic determinant, and fixed-generalized-volume response at order $r^4$ remains open. [Area-response filter](docs/area_response_filter_draft.md) · [Moving-ball collar](docs/roadmap/03_collar_and_entropy_response.md#proper-distance-collar-and-the-moving-vacuum-contribution)
- **Relational lattice control.** The compared interval identifications give negative Rényi-2 response estimates on the tested full nominal lattices. A uniform error bound over the mode tail and a common continuum limit for both identifications are still needed. [Clock and rod benchmark](docs/roadmap/07_relational_position.md#full-nominal-cutoff-with-combined-quadrature)

<details>
<summary>Earlier ADM comparisons and changes of trial space</summary>

The two-face ADM link includes the compact displacement refinement, the proper shift matched to the fixed momentum, and the strong spatial momentum derivative with its lapse image. The rebuilt multiprecision link gives stable preservation ranks through stage 8 in both gauges on the tested refinements. On the five-cell reference, the normalized stage-5 momentum residual decreases from $7.21\times10^{-7}$ to $1.18\times10^{-8}$ as the packet is refined from 4 to 64 panels. The normalized stage-6 displacement residual is nonmonotone and ends at $6.63\times10^{-8}$. [Multiprecision preservation](docs/roadmap/02c_adm_constraint_closure.md#multiprecision-assembly-and-preservation-of-the-refined-link)

The direct ADM term trace places the stage-5 momentum residual in the bulk kinetic term and the stage-6 displacement residual in the bulk spatial term. The explicit shift and boundary contributions have negligible contractions on these compact states. From 32 to 64 panels on the five-cell reference, the unnormalized residuals fall by factors of 1.37 and 4.97, respectively. The full unnormalized sequences vary nonmonotonically. Terminal closure and the continuum residual remain open. [ADM term trace](docs/roadmap/02c_adm_constraint_closure.md#adm-terms-in-the-stage-5-and-stage-6-preservation-equations)

Independent evolution of the fixed momentum spline reproduces the stage-5 residual. At stage 6 the continuum master acceleration and the analytic lapse term nearly cancel on the preservation row. Their sum reproduces the original ADM residual. [Independent master evolution](docs/roadmap/02c_adm_constraint_closure.md#independent-master-evolution-at-stages-5-and-6)

Adding the compact lapse tests removes this lapse contribution and recovers the pure master acceleration on the fixed data. The free charge completions differ, and the stage-6 preservation residual still survives on the tested links. A rank-one kinetic null response restores the original boundary charges in the initial-state equations and preserves the master momentum and pairing. [Compact lapse completion](docs/roadmap/02c_adm_constraint_closure.md#compact-lapse-completion-in-the-adm-link)

The oriented sums of the inner and outer time, tangential and boost charges can be fixed. Allowing the face charges to evolve through the seam equations reduces the stage-2 momentum residual to numerical precision in both gauges. The required inner boost rate is stable across the tested multiplier cutoffs on each fixed grid and changes sign under radial refinement. The multiplier sensitivity grows by about 330 times from 32 to 64 panels. With the charge sums fixed, the stage-5 residual comes from the bulk kinetic term and the stage-6 residual from the bulk spatial term. Both decrease from 32 to 96 panels and increase again at 128 in both gauges. The continuum limits remain open. [ADM boundary charge evolution](docs/roadmap/02c_adm_constraint_closure.md#which-adm-boundary-charges-can-remain-fixed) · [Boost-rate convergence and term trace](docs/roadmap/02c_adm_constraint_closure.md#boost-charge-rates-and-adm-terms-with-conserved-charge-sums)

The weakest retained multiplier direction carries almost all of the boost sensitivity. Its unit area response stays close across the regular and shifted radial trial spaces. At 32 panels the inner boost rate changes sign after shifting interior knots, including in the control with the same trial-space dimension. The projected master equation on each discrete spline reproduces the stage-5 and stage-6 ADM residuals in both gauges. The smooth-state limit remains open. [Multiplier spectrum and master derivatives](docs/roadmap/02c_adm_constraint_closure.md#multiplier-directions-carrying-the-boost-response)

Refining the energy and area tests together through four collar panels reduces the magnitude of the weak-mode forcing divided by its singular value for the fixed momentum. At four collar panels, lowering the multiplier cutoff retains the same weak direction in both gauges. With an analytic smooth packet and its matching lapse and shift in the trial space, the independent master acceleration reproduces the finite stage-6 residual. The prepared smooth momentum retains a stage-5 difference and a strong interior-grid dependence in the weak-mode forcing. [Joint collar and smooth-packet verification](docs/roadmap/02c_adm_constraint_closure.md#joint-collar-refinement-of-the-energy-and-area-tests)

The stage-5 trace separates the analytic momentum, the imposed charges, and the primary projection. The inherited constraints suppress the contribution of the projection to below $0.6\%$ of the stage-5 residual on the tested grids. At 16 interior panels, the four-to-eight-panel collar refinement lowers that residual from $2.38\times10^{-8}$ to $4.51\times10^{-12}$ in both gauges. The stage-6 residual agrees with the independent master acceleration and depends separately on the interior resolution. The small total boost-charge rate of the archived packet at eight collar panels comes from cancellation among resolved multipliers. The continuum limits remain open. [Initial charge preparation](docs/roadmap/02c_adm_constraint_closure.md#initial-charge-preparation-in-the-preservation-chain)

</details>

## What we learned

- Mutual-information distances, diffusion metrics, and dynamical propagation can disagree for the same vacuum. The nearest-neighbor Bell-pair grid has isotropic diffusion and an orientation-dependent entropy density.
- Increasing the number of bond directions can make the flat-space area law isotropic and extend it to spheres and ellipsoids. Matching the reference area density leaves the response to physical perturbations to be tested.
- A linear force changes a Gaussian shell's mean while preserving its regional entanglement. Changes in covariance can change that entropy. The shell's classical curvature contribution appears once in the effective action.
- Clock conditioning and the regional algebra affect replica sewing. Exact synchronization gives canonical sewing. Tracing physical clocks can change the shell entropy and produce a volume term even without a spatial cut.
- Separated slabs retain a distance-dependent information signal after local area subtraction. Complex-momentum branch points explain the distinct decay scales measured in the mixed and unmixed Gaussian sectors.
- Moving a clock-defined ball can change its vacuum entropy even when the state perturbation preserves the entanglement on each fixed cut.
- Matching static clock gaps leaves the motion of a released probe to be tested. A Rindler control has a clock-rate gradient and zero transported tidal response, and two Hamiltonians with identical static gaps give different release accelerations. [Clock and free-fall control](docs/roadmap/05_joint_response.md#clock-redshift-free-fall-and-tides)

## Established results and their scope

<details>
<summary>Detailed results, comparison models and limitations</summary>

- **Conditional Einstein response.** Vacuum ball modular flow, fixed-volume stationarity, and an orientation-independent area coefficient give linearized semiclassical Einstein response with $G_{\rm N}=1/(4\eta)$ under the stated low-energy assumptions.
- **Low-energy counterexample.** The positive-hopping bond Hamiltonian admits a low-energy tangent whose fixed-volume entropy mismatch remains at order $r^4$. This candidate fails the area-response filter.
- **Linear gravity benchmark.** Solved linearized metric constraints leave two positive-energy tensor polarizations and yield the static Poisson response. The comparison models show that linear dispersion and polarization counting require separate checks.
- **Curved balls in local effective theories.** The Weyl boundary contribution cancels its matter modular term in the tested linear metric theory. The isolated $R^2$ term uses the generalized volume derived from its action. Under identity gluing, the projected connection has zero first-order canonical entropy about the flat reference.
- **Coupled clock.** In the expanding Einstein-scalar comparison, a momentum displacement with unchanged intrinsic metric changes clock density and extrinsic curvature by equal constraint contributions. The apparent clock-energy residual is absent for this perturbation.
- **Moving-ball collar.** A symmetric proper-distance collar gives a finite shape response from the reduced vacuum area and logarithmic terms. In the Einstein area subtraction matched to that collar, the calculated $r^4$ response remains. This result uses a specified local renormalization condition. The smooth gravitational determinant has yet to be matched microscopically to the collar.

- **Local curvature terms on the moving ball.** Evaluated on the solved Einstein-scalar initial data, ordinary metric curvature-squared entropy terms add an area-density shift and no independent first-order shape term. A second profile removes the collar logarithm at order $r^4$ while retaining the area response. Corrected higher-derivative dynamics and clock-dependent terms remain open.

- **Induced clock-foliation terms.** A specified heavy-field proper-time band gives distinct intrinsic-curvature, expansion, and area coefficients. Solving the modified two-derivative constraints leaves a nonzero fixed-volume $r^4$ response in the retained entropy comparison. Higher-derivative and finite clock entropy terms are still open.

- **Four-derivative moving-ball test.** In the luminal member, the same heavy proper-time band induces scalar-curvature, Weyl, and projected-connection terms. The corrected constraints change the clock density, while the retained one-loop boundary entropy leaves a nonzero fixed-volume $r^4$ coefficient. Finite microscopic boundary matching remains open.

- **Shared-regulator volume benchmark.** A common proper-time band for an explicitly chosen light Gaussian completion and the heavy tensor gives matching local cone and action coefficients. The action's Einstein-frame volume leaves a nonzero $r^4$ response for the tested data. The true reduced light operator on the inhomogeneous clock background has yet to be derived.

- **Inhomogeneous light operator.** Constraint substitution gives a scalar bulk Hessian and its canonical configuration measure. A noncollinear Fourier test distinguishes its kinetic response from the minimal scalar completion. On a regulated spherical set of sites, the ADM kinetic block gives a nonzero transported seam response in integer replicas. The complete replica derivative and finite ball coefficient remain open.

- **Reduced clock transfer.** The frozen-reading transfer includes the time, space, and mixed quadratic terms. Its normalized canonical replica derivative can be computed directly, and a separate shared-band integer calculation subtracts the one-sheet trace. These finite tests leave the continuum moved-cut and band-matched entropy coefficient open.

- **Time-dependent transfer.** Both sectors evolve on a common spatial lattice and admit direct canonical replica derivatives at one. Averaging over the lattice cell resolves the reference shape derivative, but the centered state response varies strongly between grid spacings. No continuum fixed-volume cancellation has been established.

- **Adiabatic moving-cut average.** Light and heavy initial covariances now include a first adiabatic correction on the inhomogeneous lattice. The same center average is used for state and boundary motion. The bare responses still do not converge across the tested cutoffs, and the smooth curvature subtraction requires a second background variation of the reduced operator.

- **Quartic light-clock reduction.** The projected second-order lapse and shift give the second background variation of the reduced scalar Hessian and canonical measure. The same spatial lattice gives a smooth finite-band determinant response independent of the moving-ball entropy calculation. The quartic insertion changes the response substantially, and backgrounds with identical intrinsic curvature give different results. Independent curvature counterterms and the continuum fixed-generalized-volume coefficient remain open.

- **Time-dependent ultraviolet control.** A minimal scalar independently reproduces the local curvature and potential coefficients on refined spectral lattices. The curvature coefficient cancels the local continuum cone area term at fixed Einstein-order volume. The full clock and tensor counterterms and the coupled moving-ball coefficient remain open.

- **Projected-connection matching and clock source rank.** Temporal and spatial probes reproduce the rank-five connection's logarithmic coefficient on the spectral regulator. Its linear ball response vanishes about the trivial bundle connection. The constrained clock's intrinsic curvature, expansion and lapse sources have rank two, which limits independent matching from these reduced backgrounds.

- **Independent lapse and metric sources.** The static off-shell lapse–metric cross response and the time-dependent metric response agree on the leading heavy Einstein divergence as the spectral lattice is refined. The associated local area subtraction cancels at fixed Einstein-order volume. The clock and higher-curvature part of the coupled ball subtraction remains open.

- **Canonical ADM gauge and measure.** The homogeneous clock gauge gives an explicit Faddeev–Popov determinant and its canonical cancellation for the nonzero lattice modes. The unreduced lapse–shift Schur complement recovers the physical scalar kinetic measure on three grids. The off-shell source-dependent Hessian and its curvature counterterms remain open.

- **Off-shell Ward check.** A time-dependent Einstein–clock sector with independent sources recovers the classical Ward identity under spectral refinement at fixed smooth profiles. The source term is essential, and profiles near the cutoff exhibit a large lattice defect. The complete gravity and ghost determinant and the coupled ball subtraction remain open.

- **Four-dimensional gauge and heat-trace calibration.** The complete flat metric, clock and ghost symbols give the de Donder Ward identity and the expected net heat weight of three. The primed trace converges under refinement at fixed proper-time band and determines the leading volume divergence. Curvature and clock-gradient coefficients require the varying-background determinant.

- **Independent clock-gradient divergence.** The full flat metric–clock Hessian gives a clock kinetic power divergence from two metric–clock insertions in the specified de Donder prescription. The off-shell Ward test includes the metric tadpole. The kinetic counterterm affects the constraint and has no direct local conical entropy. The coupled curved-background and finite ball tests remain open.

- **Curved four-dimensional Ward test.** The full metric–clock Hessian and de Donder ghost are implemented as lattice operator applications on pure-curvature and combined backgrounds. The classical Ward defect decreases under refinement for a smooth gauge probe. Independent curvature–clock probes were identified. The curved heat traces and the subtracted sphere response remain open.

- **Curved Gaussian heat trace.** A conformal contour and low-mode projection give stable metric–clock and ghost heat traces at fixed positive proper time on a weak conformal family. Separate tests vary the inhomogeneous resolution and transverse cutoff. The curvature and mixed coefficient fit and the subtracted sphere response remain open.

- **Temporal curvature and flat clock wave.** The same curved heat-trace prescription extends to curvature along the winding direction. The independent flat clock-wave calculation gives zero logarithmic coefficient for the clock Hessian invariant in the chosen gauge and basis. The curvature and mixed coefficients and the subtracted ball response remain open.

- **Mixed heat differences and shear probe.** Temporal and spatial finite-shell differences separate the mixed invariants algebraically, but cutoff sensitivity prevents an ultraviolet coefficient fit. A nonconformal shear separates the pure curvature invariants modulo Euler. The conditional fixed-volume local expression exposes an \(r^4\) clock-gradient term whose fully renormalized balance remains open.

- **Direct heat-trace derivatives.** Automatic differentiation and a block exponential give curvature and mixed clock derivatives without finite-amplitude extrapolation. At shorter proper time the mixed response still changes under longitudinal refinement. The controlled full momentum sum and the subtracted ball test remain open.

- **Transverse insertion sums.** The direct heat derivatives factor into a transverse Gaussian times a finite polynomial. This resolves the transverse sum efficiently and exposes longitudinal sensitivity at shorter proper time. The ultraviolet fit and the fully subtracted sphere response remain open.

- **Proper-time band and momentum checks.** The band integrator separates the Einstein and curvature-squared momentum scalings and checks the shear response independently. The short mixed band remains sensitive to longitudinal resolution. The corrected coupled ball response remains open.

- **Short-band refinement.** Four pure-metric band responses pass numerical refinement. The independent shear response rejects the two-wave local Einstein and curvature-squared fit at the tested momenta. Mixed short-band quadrature and the ultraviolet and sphere matching remain open.

- **Temporal mixed quadrature.** The short-band temporal integral is stable under the tested quadrature and transverse refinements. The leading lapse constraint gives a profile-dependent local mixed sphere term. The longitudinal check and full renormalized entropy balance remain open.

- **Resumable band matching.** Shear exchange symmetry reduces the number of operator samples. The long-box band driver can save and resume individual completed grid runs.

- **Temporal mixed band convergence.** The short-band integral agrees between the 17- and 21-point grids at nine quadrature nodes. Both band drivers support checkpoints. The long-box numerical checks pass, while the two-wave local fit disagrees with the independent shear response by 19.3%.

- **Common flat volume subtraction.** Reusing the full flat reference removes the constant introduced by the primed subtraction. The two curvature-squared projections move closer together but remain momentum dependent.

- **Spatial mixed convergence.** Both mixed orientations pass the numerical checks on the shorter band. The independent matching gives finite-band estimates with residual cutoff dependence. The longer-box pure fit requires a tighter transverse check.

- **Tight transverse cutoff.** All four pure probes pass numerical refinement on the longer box at the shorter band. The Einstein intercept is stable across the two diagnostic fits, while higher-curvature intercepts retain substantial uncertainty.

- **Third-wave curvature test.** The third harmonic passes refinement at fixed geometry and proper-time band. The held-out trace is consistent with a $q^6$ correction at the tested precision, and independent Einstein fits reproduce one another within the observed numerical shifts. A same-box cutoff comparison supports the Einstein scaling but leaves the higher-curvature intercepts uncertain.

- **Fixed-box multi-band sweep.** Finer fundamental grids reduce the low-wave numerical shifts. The third harmonic detects omitted momentum terms at the two longer bands. Both mixed orientations converge at the shorter band, but their ultraviolet extrapolations still depend on the selected bands.

- **Fourth-wave and mixed checks.** At fixed box length, the fourth-wave test supports a $q^8$ fit within the observed shifts on the shorter bands. Neither the higher-curvature nor the clock-mixed cutoff extrapolation has stabilized enough for the full entropy subtraction.

- **Lower-momentum boxes.** The longer pure box adds independent smaller-momentum probes in both short bands. The mixed response passes numerical refinement at lower momentum but differs significantly between boxes even when the global zero sector is restored for diagnosis.

- **Matched physical momentum.** Pure-curvature and clock-mixed projections exhibit resolvable longitudinal-box dependence at the same external momentum. Range and refinement checks still leave the higher-curvature and mixed ultraviolet coefficients open.

- **Matched-band zero-sector diagnostic.** Restoring the global sector removes the resolved same-momentum pure box difference within numerical precision. The restored low-wave Einstein projections agree across boxes. The two-band mixed differences likewise fall below observed numerical shifts when restoring the global sector. Ultraviolet extrapolation and the physical entropy subtraction remain open.

- **Restored short-cutoff checks.** The low-momentum clock-mixed responses converge at the new shortest band. The joint momentum and cutoff diagnostic gives a stable scale for the $RX$ projection and a Ricci–clock projection compatible with zero within the observed shifts. A third low momentum and the matched entropy calculation remain open.

- **Restored shortest band.** The pure and mixed responses pass numerical refinement at the new shortest band. The restored Einstein scale is stable, and the mixed Ricci–clock projection is compatible with zero. Higher-curvature uncertainty and the independent low-momentum checks still prevent the full entropy subtraction.

- **Paired numerical refinement.** Tracking signed grid changes across both pure response families reduces the observed variation of the curvature-squared fits. The restored third-wave Ricci–clock response departs from the two-wave prediction in both proper-time bands. At matched momentum the short-band difference between the original and doubled box falls below observed numerical refinement. The cutoff intercept remains sensitive to the momentum fit.

- **Independent cutoff and momentum tests.** At all three fixed momenta the Ricci–clock response in the third band departs from the two-band linear prediction by more than the paired refinement variations. The fourth wave passes refinement in all three bands and shows same-sign Ricci–clock residuals against the three-wave fit. The inferred divergence depends on the momentum and cutoff fit, and the corresponding fixed-generalized-volume entropy balance remains open.

- **Fourth-wave box control and cutoff refinement.** At fixed fourth-wave momentum and $[0.024,0.048]$, the restored Ricci–clock difference between the original and doubled boxes is smaller than the paired variation and the fourth-wave holdout residual. Transverse refinement produces the largest observed simultaneous change in the four-wave quadratic cutoff estimate. Factorized transverse Gaussian sums support tighter cap comparisons.

- **Production transverse convergence and fourth cutoff band.** Cap 12 to 16 passes at all four physical momenta on production grids. The new shortest proper-time band passes longitudinal and quadrature refinement. The Ricci–clock ultraviolet intercept still changes sign with cutoff fit degree, and the fixed-generalized-volume entropy balance remains open.

- **Separate time and grid refinement.** Romberg integration reduces observed quadrature sensitivity. Independent 17-node and 53-point checks at the lowest momentum change the quadratic Ricci–clock cutoff intercept by $3.33\times10^{-10}$. The cutoff fit degree still determines the sign of the estimated intercept.

- **Refined cutoff fit and ultraviolet audit.** Targeted grid and quadrature refinements reduce the four-band quadratic Ricci–clock intercept's observed variation to $3.46\times10^{-8}$. The intercept still changes sign with fit degree. The roadmap prioritizes an independent short-time expansion, an invariant-basis rank check, and physical-volume controls before applying counterterms to the fixed-generalized-volume sphere.

- **Pointwise heat kernel and mixed basis.** The momentum sensitivity persists before time integration. The flat clock wave completes the rank of the three-invariant bulk probe basis. At fixed longitudinal momentum, increasing the transverse physical period changes the long-time Ricci–clock endpoint by $3.35\times10^{-7}$ despite cap convergence in both boxes.

- **Transverse infinite-volume comparison.** Analytic transverse Gaussian integrals agree with two large periodic boxes across all four waves and bands. The Ricci–clock cutoff extrapolation is much smaller in the transverse continuum and still changes sign with fit degree. The fixed-generalized-volume entropy balance remains open.

- **Matched longitudinal boxes.** At the same physical momentum and with the transverse continuum in place, doubling the longitudinal box resolves a small finite-volume effect at the highest wave in the longest band. At the lowest wave the observed grid variation exceeds the box difference. Substituting both matched waves leaves the curvature-clock cutoff coefficient unresolved.

- **Independent mixed local expansion.** The gauge-fixed operator gives an $RX$ constant consistent with $1/(96\pi^2)$ and a Ricci–clock constant consistent with zero in the Euclidean kernel normalization. The calculated finite-momentum terms through $(sq^2)^5$ reproduce the four-wave, four-band data. The 97-point refinement reduces the shortest-band longitudinal variation in the doubled box.

- **Independent pure-curvature matching and sphere control.** The conformal and shear expansions with ghosts give logarithmic coefficients consistent with $-1/(1280\pi^2)$ for $R^2$ and $-43/(1920\pi^2)$ for Ricci squared. Two wave numbers and four bands verify the expansion against transverse-continuum traces. The matched local flat CFT sphere cancels through $r^4$ at fixed generalized volume. The active-clock replica and state calculation remains open.

- **Vacuum spherical sewing and boundary packets.** The constrained Einstein–GHY action and the flat master action agree at fixed collar half-width $1/8$ with normalized endpoint flux packets centered at $(2,-3)$ and unrestricted interior momenta. In the moving proper-distance collar comparison the log determinant and source quadratic differences are below $7.1\times10^{-12}$ and $5.3\times10^{-10}$. The wave packets in both calculations use the same Dirac normalization. [Physical packet transfer](experiments/einstein_geometric_packet_transfer.py)

- **Joint ADM tensor and frame measure control.** The two-sided time-link matrix includes proper lapse and shift constraints, gauges, geometric jumps and tilted-frame variables. Its combined bracket has rank 28 and mixes the frame and junction rows. The bordered determinant agrees with direct Dirac projection to $3.6\times10^{-15}$ in log units. This measure control uses auxiliary quadratic stabilization and a fixed embedding for the collar source. [Joint time-link calculation](experiments/einstein_joint_adm_time_control.py)

- **Physical ADM momentum contour.** Removing auxiliary momentum stabilization from the current weak constraint space exposes eight negative kinetic directions. The minimum eigenvalue remains $-1/2$ at common flux $(2,-3)$. A strong polynomial divergence constraint with trace-free momentum gives a positive five-mode block per region and retains both fluxes. Its equivalence to a boundary-compatible ADM gauge still requires proof. [Contour diagnosis](experiments/einstein_joint_physical_contour.py)

- **Trace-free gauge obstruction.** A strong divergence-free momentum with common nonzero flux $(2,-3)$ can retain a nonzero quadrupole trace moment. Proper lapses preserve this moment. The positive trace-free momentum block therefore covers a restricted boundary sector. Extending its contour to the full ADM integral requires retaining the obstructing boundary data and their embedding partners. [Exact counterexample](experiments/einstein_tt_gauge_obstruction.py)

- **Harmonic trace data and a compatible temporal gauge.** On the strong momentum constraint the trace moments are fixed by master momentum and endpoint fluxes. A lapse gauge can remove the trace component orthogonal to the harmonics while preserving the moments and the sphere charges. The joint ADM measure with this gauge remains to be derived. [Moment identity](experiments/einstein_harmonic_trace_moments.py)

- **Projected lapse gauge and physical momentum contour.** The proper lapse image gives a full-rank discrete gauge matrix on both regions while retaining the harmonic trace moments. An exact two-mode ADM momentum integral at common nonzero flux reduces to a positive master kinetic form. The joint tensor and boundary measure with this gauge remains open. [Gauge determinant](experiments/einstein_projected_lapse_gauge.py) · [Physical kinetic check](experiments/einstein_fixed_flux_physical_kinetic.py)

- **Physical phase-space packet transfer.** Explicit real momentum integration in the constrained polynomial Einstein–GHY action agrees with the master configuration transfer at collar half-width $1/8$. The log determinant and curvature-source quadratic gaps are below $2.0\times10^{-12}$ and $4.3\times10^{-10}$. The calculation uses the same declared reduced boundary state in both amplitudes. [Phase-space transfer](experiments/einstein_polynomial_packet_phase.py)

- **Projected temporal gauge in the transfer.** Proper lapse orbit and gauge variables now couple to the reconstructed ADM momentum trace in the same packet time-link matrix. After including the Faddeev–Popov factor, the log determinant and source quadratic gaps against the master transfer are below $3.7\times10^{-12}$ and $5.6\times10^{-10}$. This extends the constrained transfer with its temporal gauge sector. [Gauge-extended transfer](experiments/einstein_polynomial_packet_phase.py)

- **Joint tensor control with the projected temporal gauge.** The lapse-image trace gauge is included with the lapse, shifts and embedding rows on the same time lattice. The stabilized bordered Gaussian agrees with direct Dirac projection to $2.2\times10^{-14}$ in log determinant. Removing stabilization still leaves eight negative momentum directions in the weak constraint space. [Joint calculation](experiments/einstein_joint_adm_time_control.py) · [Contour check](experiments/einstein_joint_physical_contour.py)

- **Strong-constraint momentum basis.** Four independent master momentum profiles and two free shared fluxes reconstruct tensors with exact strong constraints and projected lapse gauge. Direct ADM kinetic integration agrees with the positive master kinetic form without auxiliary stabilization. The measure of the common flux and embedding sector remains open. [Compatible momentum basis](experiments/einstein_compatible_momentum_basis.py)

- **Tensor-derived time links.** The strongly constrained ADM momentum basis now supplies the kinetic and canonical-link matrices in the packet transfer. With the projected time gauge and a radial embedding lift, the log determinant and source quadratic gaps against the master calculation are below $5.1\times10^{-12}$ and $5.8\times10^{-10}$. The complete geometric embedding measure remains open. [Tensor-derived packet transfer](experiments/einstein_polynomial_packet_phase.py)

- **Geometric flux packet before matching.** The oriented endpoint action pairs the common flux with the jump of the geometric traces. Matching both geometry and flux removes that endpoint pairing. The Gaussian in the pre-matching jump polarization is normalized explicitly. Its map to the Dirac packet of the bulk tensor regulator remains open. [Flux polarization](experiments/einstein_flux_junction_symplectic.py)

- **Separate endpoint traces.** The constrained geometric and master transfers agree when both use the same normalized jump packet. The earlier packet on the Dirac-reduced shared trace produces a different curvature response in the tested regulator. The embedding-dependent state map and full ADM boundary measure remain open. [Endpoint comparison](experiments/einstein_jump_packet_transfer.py)

- **Sharp endpoint projection.** Evaluating the geometric jump packet at a smooth junction leaves a constant on the shared trace. The Dirac packet instead has nonzero Gaussian curvature there. A link incident to an independent jump retains time and boost charge phases even with matched frames. Their full ADM integration remains open. [Projection and frame-phase calculation](experiments/einstein_jump_state_reduction.py)

- **Endpoint time and boost integral.** A Gaussian integral of the common frame increments penalizes geometric jumps without generating the shared-trace Dirac packet. With the same regulated endpoint prescription, the constrained geometric and master calculations agree. The embedding weight from the full ADM action remains open. [Endpoint frame integral](experiments/einstein_endpoint_frame_integral.py)

- **Sharp projection with a shared-state preparation.** Canonical Fourier projection of the jump packet leaves a constant. A separately specified normalized shared Dirac packet restores agreement of the constrained geometric and master transfers. The full original ADM endpoint multiplier measure remains open. [Sharp endpoint calculation](experiments/einstein_sharp_endpoint_measure.py)

- **Isolated endpoint normalization.** The canonical Liouville and Faddeev–Popov factors cancel the raw Fourier charge Jacobian. The projected jump packet still supplies a separate constant state factor. The calculation fixes the density of the isolated endpoint reduction. The full bulk and embedding measure remains open. [Absolute density check](experiments/einstein_endpoint_absolute_density.py)

- **Common flux and the junction gauge.** In the bulk-derived trace bracket a transformation generated by the metric jump changes the flux jump. The common flux remains a physical momentum label after direct Dirac reduction of all four jump conditions. The isolated flux-gauge normalization does not fix the full endpoint measure. [Common flux gauge test](experiments/einstein_common_flux_gauge_test.py)

- **Physical flux density on the smooth embedded junction.** The two-face symplectic pullback retains both common fluxes and agrees with the direct Dirac density in the linear trace-and-frame model. Using this density for the shared endpoint packets yields the same constrained geometric and master amplitudes. The original ADM integral with independent relative frames remains open. [Embedded trace calculation](experiments/einstein_physical_flux_density.py)

- **Independent relative-frame determinant.** The linear trace model with independent frames on the two faces gives a rank-16 mixed junction matrix. Its determinant reproduces the direct Dirac density while retaining the common physical flux. The resulting packet gives the same reduced geometric and master response. [Relative-frame determinant](experiments/einstein_relative_frame_density.py)

- **Frame histories in the physical transfer.** The tensor-derived packet matrix now contains independent two-face time, tangent and boost histories and their charge momenta before frame constraints. With the declared smooth reduced junction it agrees with the master determinant and curvature-source response. The endpoint measure before bulk constraint elimination remains open. [Frame-extended transfer](experiments/einstein_polynomial_packet_phase.py)

- **Strong tensor flux pairing.** With both geometric traces matched, pure common flux shifts have zero bulk pairing at fixed master momentum. The spatial embedding shift charge supplies a candidate conjugate relative displacement. Its survival under the full geometric junction is unresolved. [Strong tensor flux test](experiments/einstein_strong_flux_pairing.py)

- **Dressed spatial displacement.** The ADM momentum pairing reproduces both oriented shift charges. A compensating embedding cancels the coordinate variation, and smooth matching of both induced trace and shear fixes both relative displacement components in this block. The dynamical geometric flux measure remains open. [Spatial embedding junction](experiments/einstein_spatial_embedding_junction.py)

- **Normal-frame fluxes.** A time displacement and a normal boost give explicit linear corrections to both quadrupole fluxes. For a surface-fixed lapse with a varying normal frame, the bare combination $a+2b$ is invariant under its slope. The dressed two-face matching gives two independent relations among the bare jumps and relative frame variables. Their physical brackets remain open. [Normal-frame flux calculation](experiments/einstein_normal_frame_flux.py)

- **Oriented lapse-slope charge.** At matched induced area the common radial lapse derivative has zero total ADM charge. A relative lapse derivative pairs with the shared area when the frame is fixed. The compensating boost cancels its charge variation in the extended area–boost sector. [Charge calculation](experiments/einstein_boost_junction_charge.py)

- **Compensated slopes on time links.** The master momentum and dressed fluxes are invariant on the linear constraint surface. The canonical link variation telescopes to a boost-polarization endpoint phase and vanishes link by link in area polarization. [Time-link check](experiments/einstein_boost_time_links.py)

- **Kinetic surface energy under lapse slopes.** A common slope cancels between faces at matched bare fluxes. Independent slopes change the bare kinetic surface energy. Substituting the boost-corrected fluxes gives the required quadratic completion at fixed zero time displacement. The comparison with the tilted ADM boundary action remains open. [Kinetic surface check](experiments/einstein_boost_kinetic_boundary.py)

- **Quasilocal boost energy.** At unit boundary lapse and zero boundary shift the boost of the mean curvature reproduces both coefficients of the kinetic completion, including the Einstein normalization. The remaining Hamiltonian check uses the full lapse and shift decomposition of the boundary evolution vector. [Energy check](experiments/einstein_boost_boundary_energy.py)

- **Fixed boundary evolution.** The lapse and radial shift terms combine into a frame-invariant boundary energy. The boost gradient in the normal connection keeps the nonzero tangential-shift term invariant. The unreduced constraint determinant and dressed flux bracket remain open. [Boundary evolution check](experiments/einstein_boundary_evolution_boost.py)

- **Dressed trace pairing.** At fixed time embedding and master momentum, the compensating boost is a one-face null direction. Matching both metric traces and dressed fluxes gives a zero shared mixed block in either order of boost quotient and matching. [Symbolic trace calculation](experiments/einstein_dressed_trace_pairing.py)

- **Temporal embedding charge.** The ADM lapse-value column and unreferenced quasilocal energy agree in the master-trace direction. Their difference lies entirely in the induced area and cancels from the jump at matched area. [Temporal charge check](experiments/einstein_temporal_trace_charge.py)

- **Adapted temporal corner coordinate.** The unsubtracted mean-curvature and Green charges give the same corner potential after the unit-Jacobian change $\beta=\eta-T/r$. A matched flat reference subtraction contributes an additional area-dependent term before matching. [Corner polarization check](experiments/einstein_temporal_corner_shear.py)

- **Temporal junction rank.** The adapted time and boost shifts give a zero shared trace block in either reduction order. Holding the transformation law of the original boost fixed instead leaves a relative time–area pairing when the area fluctuates. [Exact rank calculation](experiments/einstein_temporal_dressed_junction.py)

- **Fixed tube lapse jet.** The slice and cut normals give the geometric transformation $\delta\eta=-N'$ and $\delta\beta=-N'+N/r$ on the round reference tube. It selects the relative time–area pairing in the linear trace calculation. [Fixed tube geometry](experiments/einstein_fixed_tube_lapse_jet.py)

- **Relative time and area.** Matching the geometric traces and dressed fluxes leaves a rank-one mixed block at fixed master momentum. Its conjugate pair is shared induced trace and relative time. The common flux columns vanish in this sector. [Exact pullback](experiments/einstein_relative_time_area.py)

- **Radiative momentum and relative time.** Allowing radiative momentum to fluctuate absorbs the time–area term by a unit-Jacobian momentum shift. The common dressed flux directions still have zero pairing in the tested block. [Radiative symplectic check](experiments/einstein_radiative_time_area.py)

- **Relative-time Hamiltonian check.** In the bare two-mode model the relative-time condition and its preservation form a second-class pair. The calculation fixes the kinetic correction required for a gauge direction in the completed boundary Hamiltonian. [Preservation check](experiments/einstein_relative_time_hamiltonian.py)

- **Radial refinement of the time–area shift.** Seam-localized test profiles show that the sharp induced trace is unbounded in the radiative kinetic norm. The quadratic coefficient grows at least as the inverse cube of the test width in spaces containing these profiles. [Refinement calculation](experiments/einstein_relative_time_refinement.py)

- **Finite-width time–area controls.** At half-width $1/8$, averaging the trace and averaging the full thin-sphere potential yield squared kinetic norms of $796.994548078$ and $804$. The action must fix the temporal regularization before the determinant comparison. [Collar calculation](experiments/einstein_relative_time_collar.py)

- **Single-tube support.** A perturbation supported away from the tube changes both averaged time–area functionals and leaves the sharp trace zero. The instantaneous curvature-source potential supplies no unreduced corner kinetic term. [Support check](experiments/einstein_time_collar_support.py)

- **Sharp time coupling under polynomial refinement.** Exact kinetic Gram matrices give a sharp trace norm squared rising from $23.2171$ at two modes to $1070.6803$ at sixteen, with the outer master value fixed. These numbers calibrate the proposed relative-time completion at finite cutoff. [Cutoff calculation](experiments/einstein_sharp_time_cutoff.py)

- **ADM bulk kinetic cutoff comparison.** At matched dressed flux the oriented DeWitt surface term is linear in relative time and angular flux. Its bare radiative-momentum and relative-time Hessian entries vanish. The conditional Dirac factor is one at each tested cutoff. The full tilted boundary Hamiltonian and constraint determinant remain open. [Cutoff comparison](experiments/einstein_relative_time_adm_cutoff.py)

- **Tilted temporal multiplier.** At the round reference, the common lapse imposes the oriented energy jump. This row replaces the master trace match when the area trace is matched. Appending both makes the constraint set redundant. Independent temporal embedding momenta give a unit determinant in the conditional clock block. [Multiplier calculation](experiments/einstein_tilted_time_multiplier.py)

- **Joint constraint determinant with the lapse-charge row.** The independent row gives a rank-28 constraint matrix at both tested orders. The auxiliary Gaussian agrees with direct pullback. The original kinetic form retains eight and ten allowed negative directions, respectively. The physical contour and relative-time coefficients remain open. [Joint tensor control](experiments/einstein_joint_adm_time_control.py)

- **Lorentzian momentum contour check.** With real Lorentzian momenta and Abel damping, the restricted momentum Gaussian has a finite limit at both tested tensor orders. Its per-link phase is $-4\pi$ and $-5\pi$, respectively, under the control normalization. Full ADM composition and the endpoint measure remain open. [Joint tensor control](experiments/einstein_joint_adm_time_control.py)

- **Joint Lorentzian phase.** The constraint-bordered and directly reduced three-link controls agree in phase, modulus and collar response with the original DeWitt momentum block. The configuration Hessian and time matching are still those of the control. [Joint phase calculation](experiments/einstein_joint_adm_time_control.py)

- **Einstein spatial action with independent boundary times.** The finite tensor calculation with the geometric spatial Hessian gives relative-time curvatures of 430.818 and 1429.827 at orders two and three. Integrating the allowed momenta reduces these coefficients to 0.125488 and 0.101850. The same radiative momentum probe couples at both orders. Including the rank-28 Dirac bracket gives consistent damped Lorentzian integrals and leaves near-zero modes in the open kernel. The continuum cancellation remains unresolved. [Open-time calculation](experiments/einstein_open_time_link.py)

- **Identified residual spatial gauge histories.** The 10 and 14 open-link near-zero modes are static proper spatial diffeomorphisms. Fixed metric endpoints remove them all. The time Hessian residual decreases to 0.003876 at radial order 128, or 0.004011 when the proper smearing families are refined as well. The normalized radiative endpoint packet gives a cut-to-uncut complex amplitude ratio within $1.1\times10^{-10}$ of one at orders two through four. In the weak tensor model, the source-normalized amplitude with flat endpoints differs from the global-polynomial result at both tested cutoffs. [Derivations, endpoint assumptions and comparisons](docs/roadmap/02b_adm_sewing.md#origin-of-the-null-modes-relative-time-refinement-and-same-state-composition)

- **Common radial mesh for the ADM amplitude.** At collar half-width $1/8$, the cut and uncut calculations use the same radial elements, proper gauge tests and endpoint state. Sewing all tensor values and first derivatives reproduces the uncut source-normalized Lorentzian amplitude to within $6\times10^{-13}$, including the residual shift and frame measures. With only the geometric junction rows, the gaps at 1, 2, 4 and 8 cells per side are 0.022445, 0.165794, 0.000173 and 0.238669. Refinement gives no evidence for a vanishing gap in that sequence. With independent time refinement to 12 links, the gaps at four and eight cells are 0.092960 and 0.128605. The relative-time secondary row also excludes one conforming direction. The geometric tangent space has 13 directions outside the common intersection, and its direct source projection lies in metric value and derivative jumps. [Mesh, endpoint states and results](docs/roadmap/02b_adm_sewing.md#source-coupling-and-independent-radial-and-temporal-refinement)

- **Smooth ADM variation and boundary response.** On the smooth seam the oriented boundary variations cancel. The independent relative-time direction in the broken model changes the bare momentum-flux jump and therefore lies outside the smooth variation space. Its preservation row accounts for the extra restriction found on smooth configurations. At fixed six time links the uncut susceptibility rises from 40.45 to 113.26 between four and sixteen radial cells per side, and the geometric amplitude gap grows from 0.0659 to 0.5643. Momentum traces and relative time respond indirectly to the curvature source. [Variational and numerical checks](docs/roadmap/02b_adm_sewing.md#smooth-adm-variation-and-dynamical-boundary-response)

- **Preservation of radiative data.** The independent polynomial ADM data give vanishing radial and tangential flux derivatives at the seam. Preservation recovers all 18 temporarily omitted linear shift equations at the first stage in both two-cell frames. An independent replay lowers the multiplier cutoff from $10^{-6}$ to $10^{-8}$ and reduces the largest constraint-inclusion defect through the reference's stage 15 from 1 to below $3\times10^{-11}$ in both frames. The physical status of the radiative direction still requires a multiprecision closure check. [Diagnostics and comparison procedure](docs/roadmap/02c_adm_constraint_closure.md#boundary-evolution-of-independent-radiative-data)

- **Two-cell closure in both frames.** With a uniform multiplier cutoff of $10^{-8}$ and 55-digit arithmetic, both homogeneous chains stop at stage 73. The sampled bulk master rank drops from 24 to zero, and the independent metric and charge-completed momentum leave the constraint space at stages 6 and 7. An independent average-frame run at $10^{-10}$ agrees, and the multiplier spectrum places both cutoffs in a gap throughout both chains. [Closure and refinement checks](docs/roadmap/02c_adm_constraint_closure.md#uniform-multiplier-cutoff-through-closure)

- **Three-cell closure and source compatibility.** Both homogeneous chains stop at stage 105 with 197 independent constraints and zero sampled master rank. The retained multiplier projector is stable between $10^{-8}$ and $10^{-10}$. The fixed signed source passes the affine test on the two-cell mesh with residual $8.80\times10^{-8}$ per frame and fails in both three-cell frames with residual 0.149. [Finite-mesh results](docs/roadmap/02c_adm_constraint_closure.md#uniform-multiplier-cutoff-through-closure)

- **Rational three-cell knots.** Forming the radial knots directly from integer ratios preserves stage 105 closure and zero sampled master rank in both frames. It reduces the fixed-source residual from 0.149 to 0.01975 in both frames. The residual remains above the $10^{-6}$ affine compatibility criterion. [Controlled knot comparison](docs/roadmap/02c_adm_constraint_closure.md#uniform-multiplier-cutoff-through-closure)

- **Terminal ADM source compatibility.** The fixed-source residual is concentrated in a signed cosine condition derived from the original ADM drift and source. It remains $0.0197544279229$ when precision increases from 55 to 70 digits at fixed quadrature, and when Gauss quadrature increases from 20 to 28 nodes at fixed precision. Each independent refinement preserves stage 105 closure and zero sampled master rank in both frames. [Derivation and independent refinements](docs/roadmap/02c_adm_constraint_closure.md#terminal-adm-compatibility-of-the-fixed-source)

- **Nested four-cell refinement.** At fixed three-cell lapse and shift tests, the four-cell tensor mesh closes at stage 137 with sampled master rank four and cosine residual $1.33\times10^{17}$. With the four-cell tests, both frames close at the same stage with sampled rank zero and residual $1.40\times10^{17}$. The normalized signed source condition agrees between the two four-cell tests at the working precision. [Separated refinement effects](docs/roadmap/02c_adm_constraint_closure.md#nested-radial-and-constraint-space-refinement)

- **Lapse and shift tests separated.** The four coarse-test master components are gauge-invariant and have vanishing mutual reduced brackets within numerical precision. The refined lapse metric tests span their restricted row space. The lapse-only closure removes all four components, and the shift-only closure retains them. The direct projections in both frames give symplectic ranks 18 with the fine lapse tests and 10 with the fine shift tests. [Canonical and sector checks](docs/roadmap/02c_adm_constraint_closure.md#classification-of-the-four-sampled-master-directions)

- **Bulk lapse moments traced to inserted knots.** On two rational tensor subdivisions with the lapse and shift trial spaces fixed, four proper bulk lapse smearings reproduce the kernel of the sampled master map on the closed homogeneous tangent. The bidirectional defects are below $1.08\times10^{-15}$ in the average frame. The fixed signed source still fails terminal compatibility on both meshes. [Knot-moment check](docs/roadmap/02c_adm_constraint_closure.md#proper-lapse-moments-at-the-inserted-knots)

- **Regular master data pass the initial bulk lapse test.** The scalar curvature vanishes for two independently reconstructed inner master profiles. The tensor Gram projection preserves all four knot moments because their lapse representatives belong to the tensor trial space. The profile outside that space acquires a seam mismatch, so its subsequent junction and time-preservation checks remain open. [Initial-data calculation](experiments/einstein_lapse_initial_data.py)

- **Seam-matched master data and preservation.** With the seam traces matched, the two regular time-symmetric lifts pass the primary charge and flux conditions on both meshes. The first rejecting row is at stage 6 and contracts with the bulk spatial Hamiltonian. The sampled profiles remain reachable through stage 49 using the coarse tests. Imposing the four extra lapse moments moves the first rank loss to stage 42, with no further rank change from their first time derivatives. [Preservation audit](docs/roadmap/02c_adm_constraint_closure.md#preservation-of-seam-matched-master-initial-data)

- **Erased clock record in a free-boson interval.** Rod-label and proper-arclength identifications give the same negative continuum extrapolation of the second Rényi response gap within the tested errors. Retaining four effective matter modes in a quantum filter narrows the finite-grid von Neumann bounds by 56 and 52 percent for one and three auxiliary clock modes, respectively. Both bounds still include zero. [Multimode calculation](experiments/free_boson_clock_ensemble.py)

- **Measured spatial reference in the clock chain.** The same relative position readout and rod-selected interval give matching probabilities and entropy responses in the laboratory and measured-rod coordinates across four lattice spacings. The finite-box continuum estimates are about 0.02587 for the record-conditioned von Neumann response and 0.02082 for the spatial-record-erased second Rényi response. [Moving-interval benchmark](docs/roadmap/07_relational_position.md#moving-interval-benchmark)

- **Dynamical rod on a nonuniform clock slice.** A third propagating field supplies the rod. Both frames reproduce the relative position distribution and the proper-width interval response through lattice refinement. For the selected clock and rod record, the conditioned-minus-traced von Neumann response extrapolates to about \(-4.94\times10^{-4}\) at fixed box size. [Dynamical rod benchmark](docs/roadmap/07_relational_position.md#dynamical-rod-on-a-nonuniform-clock-slice)

- **Erasure of coupled clock and rod records.** A certified spacelike record disk excludes probability \(1.27\times10^{-14}\). The two frames give the same moving-interval response on four proper-distance modes, and the erased Rényi 2 gap relative to the matched trace extrapolates to about \(-1.42\times10^{-5}\) at fixed box size. [Record averaging and erasure](docs/roadmap/07_relational_position.md#averaging-and-erasing-the-coupled-records)

- **Endpoint quadrature at higher interval rank.** Dividing the rod record at proper endpoint crossings resolves the strongest placement dependence. With a common fixed 16-mode cutoff, the erased Rényi 2 gap extrapolates to about \(-2.30\times10^{-5}\). The full-algebra limit requires control of the final lattice modes. [Endpoint quadrature](docs/roadmap/07_relational_position.md#endpoint-quadrature-and-increasing-mode-rank)

- **Near-cutoff interval response.** The 31-mode calculation agrees in the laboratory and rod frames. Two interval identifications give negative erased Rényi 2 gaps on all three near-cutoff grids. Their finite-grid magnitudes and sensitivity to the last retained mode leave a common full-algebra coefficient open. [Overlap bounds and cutoff comparison](docs/roadmap/07_relational_position.md#overlap-bounds-and-the-final-lattice-modes)

- **Finer-grid endpoint phase.** At \(a=1/36\) with 35 modes, central panel subdivision leaves a negative erased Rényi 2 gap in both interval identifications. The difference between the maps falls to \(2.04\times10^{-7}\), while fixed-rank comparisons give smaller differences. A flat-slice calculation locates persistent phase sensitivity in the highest sine modes. [Central subdivisions and endpoint phase](docs/roadmap/07_relational_position.md#central-subdivisions-and-endpoint-phase)

- **Matched interval cutoffs.** On the 6-, 9-, and 12-mode path, the erased Rényi 2 gaps are negative and the Cholesky and polar estimates agree within the pair-overlap allowances. At \(a=1/64\), central panel bisection leaves all three ranks consistent within those allowances, and the shift from nine to twelve modes is \(6.08\times10^{-7}\) after refinement. The proper-length Gram estimate gives geometric alignment when \(a^2m^3\to0\). The growing-rank limit still requires a bound on the contribution of additional modes. [Matched cutoff results](docs/roadmap/07_relational_position.md#matched-cutoffs-and-sublinear-rank)

- **Added interval modes.** An exact same-pair calculation separates the Schur overlap increment and the rank-dependent polar map correction. Both maps give negative gaps in the tested runs, including nominal full ranks through 64. The highest mode shows resolved dependence on both the identification and record quadrature. A direct-sum control includes all sites with their count as a classical label. The full-mode continuum coefficient and its sign remain open. [Added-mode results](docs/roadmap/07_relational_position.md#added-modes-on-the-same-record-pairs)

- **Highest-mode quadrature.** At \(a=1/32\), direct sums with both quadrature weight sets give error-inclusive upper bounds on the 31-to-32-mode increment change of \((4.08,2.53)\times10^{-8}\) for regular six to eight, \((2.71,2.92)\times10^{-8}\) for narrow three to four, and \((2.12,2.15)\times10^{-8}\) for clock six to eight, in Cholesky and polar order. The three comparisons pass the resolution target for each map. The full-cutoff continuum test uses the combined rule. [Direct pair comparisons](docs/roadmap/07_relational_position.md#direct-comparison-on-common-record-pairs)

- **Combined full-cutoff sequence.** A common \((8,8,4)\) quadrature prescription gives negative responses on \(a=1/32,1/36,1/40\). At \(a=1/40\), the Cholesky and polar results are \((-30.71520,-29.79038)\times10^{-6}\), and their absolute difference is at least \(3.64\times10^{-7}\) after accounting for pair and record-tail uncertainties. Fits in \(a\) and \(a^2\) give negative intercepts in both maps and leave a common limit unresolved. [Combined cutoff results](docs/roadmap/07_relational_position.md#full-nominal-cutoff-with-combined-quadrature)

- **Signed von Neumann response.** A common-reference calculation bounds the occupation tail and verifies a negative response on three retained matter modes under both interval identifications at $a=1/64$ and $1/128$, with one and three auxiliary clock modes. The uncertainty from the remaining matter modes leaves the full response sign open. [Signed response calculation](experiments/free_boson_clock_entropy_response.py)

- **Joint projection of all interval modes.** A shared Gaussian reference defines a ranked Fock projection and an energy bound on its complement. The full response intervals narrow at $a=1/32$ and $1/64$. Fixed rank 512 gives wider intervals than the earlier four-matter-mode filter at $a=1/128$, and the full sign is open. [Joint projection calculation](experiments/free_boson_clock_joint_loss.py)

- **Pooled-density projection.** Selecting a common eigenspace inside a larger energy basis reduces the full response interval widths at fixed retained rank. At $a=1/64$ and rank 512, enlarging the candidate from 768 to 1024 gives a further 21 percent reduction with three auxiliary clock modes. At $a=1/128$, the earlier four-matter-mode intervals remain narrower, and both methods give intervals containing zero. [Candidate comparison and tail diagnostics](roadmap.md)

- **Paired source-endpoint tail.** Bounds on the difference of complementary entropies narrow the full response interval by 21 and 42 percent at $a=1/128$ with one and three auxiliary clock modes, respectively, compared with separate Gibbs bounds in the same candidate space. The remaining uncertainty is dominated by the pinching loss and still permits both signs. [Paired-tail calculation](experiments/free_boson_clock_paired_tail.py)

- **Aligned Gaussian purifications.** A common unitary aligns the candidate blocks, and separate head and tail bounds reduce the previous full intervals by 89 and 95 percent at $a=1/128$. The finer-grid sign remains open. At $a=1/16$, one auxiliary clock mode has negative full intervals at half-steps $0.005$ and $0.0025$ using candidate ranks 1280 and 1536, respectively. [Alignment calculation](experiments/free_boson_clock_pinching_alignment.py)

- **Finer-grid entropy bounds.** For one auxiliary clock mode and candidate rank 1536, the full proper-arclength intervals narrow by 27, 18, and 38 percent at $a=1/32$, $1/64$, and $1/128$. Each contains zero. Halving the source step at $a=1/32$ leaves the candidate response stable to $4\times10^{-10}$ while increasing the full interval width by 32 percent. The paired calculation now reports the sensitivity to enlarged overlap margins. The continuum sign remains open. [Refinement and overlap diagnostics](roadmap.md)

- **Projected pinching correction.** A regularized head Gram matrix and a separate bound for small head eigenvalues constrain the part of the complement that enters the pinching gradient. Analytic controls cover a rank-deficient Gram matrix and an exact noncommuting gradient. At $a=1/32$, the finite-band calculation narrows the response interval by 5 percent at candidate rank 128 and audit rank 256. At candidate rank 1536 and audit rank 2048, it gives the same interval as the original bound, with 73 to 96 percent of the candidate's omitted probability outside the audit. [Regularized head calculation](experiments/free_boson_clock_pinching_alignment.py)

- **Full Gaussian complement product.** Gaussian operator composition integrates over the entire complement and reproduces coherent, thermal, and mixed controls. At $a=1/32$ and candidate rank 1536, it gives the same response interval as the original bound, approximately $[-8.3163,1.5034]\times10^{-4}$. The complement has substantial overlap with the resolved head directions, and the weak Gram directions amplify cancellation error. A new spectral bound weights the head log gradient by the tail operator norm. The lattice sign remains open. [Product calculation and spectral bound](roadmap.md)

- **Continuous weighted head bound.** Full-complement endpoint purities bound the tail operator norm. A spectral estimate with explicit interpolation allowances bounds the head log gradient throughout the aligned path. At $a=1/32$ and candidate rank 1536, the sixteen-panel interval is approximately $[-8.31329,1.50041]\times10^{-4}$ with product and purity allowances of $2\times10^{-13}$. The interval contains zero. The tested allowances remain conditional on physical kernel roundoff. [Purity and path calculation](roadmap.md)

- **Complementary Gaussian tangents.** Differentiating the projected kernel at fixed Fock projection bounds the complement trace norm and the phase-pinned pinching correction. Coherent controls and 65-digit mixed Gaussian derivatives verify the implementation. At candidate rank 1536, halving the source step increases the full interval width by 6.4 percent at $a=1/32$ and 13 percent at $a=1/64$, compared with 32 and 34 percent using endpoint overlaps. At $a=1/32$, candidate ranks 2048 and 2304 give negative full centered responses at half-steps $0.005$ and $0.0025$, respectively, under the tested numerical allowances. The $a=1/64$ response at rank 1536 and the continuum sign remain open. [Derivative-scale bounds and checks](roadmap.md)

</details>

## Open problems

- Recompute multiprecision ADM closure with the weak multiplier directions resolved. Determine which radiative and flux data survive smooth gluing before choosing a physical endpoint packet. [Current preservation checks](docs/roadmap/02c_adm_constraint_closure.md#sensitivity-of-the-projected-boost-rate)
- Once the endpoint state is identified, complete the original ADM time-link integral with the physical geometric Hessian, a derived contour, the displaced collar source, and the geometric embedding measure. Compare the absolute amplitude and the finite source response with the master transfer for that state.
- Derive the allowed low-energy states, physical regional algebra, and regulator matching in a single microscopic model that passes the entropy-response filter.
- Match the smooth gravitational determinant and geometric boundary terms to the proper-distance collar. Determine the finite curvature and clock contributions independently and repeat the moving-ball test across perturbation profiles.
- Derive a common causal cone, two gapless tensor polarizations, and the same Newton coupling from vacuum entropy and static response.
- Extend the coupled-clock test to higher-derivative generalized volumes and tilted observers, with a controlled order of limits.
- Establish the integrated long-distance information exponent with independent error controls and a continuum extrapolation. A local gravitational area coefficient requires a separate renormalization condition.

## Research and reproduction

The roadmap index links the historical calculations, current decisions and microscopic pass criteria. The experiments run from the repository root. [Research roadmap](roadmap.md) · [Experiments](experiments/)

Use Python 3.10 and install the reference test dependencies. Run the fast regression suite with:

```sh
python3 -m pip install -r requirements-test.txt
OPENBLAS_NUM_THREADS=1 python3 -m pytest -m 'not slow'
```

Run the independent multiprecision control and the collar comparisons with:

```sh
OPENBLAS_NUM_THREADS=1 python3 -m pytest -m slow
python3 -B experiments/proper_distance_collar.py
python3 -B experiments/curved_collar_action.py
python3 -B experiments/tilted_collar_action.py
python3 -B experiments/euclidean_boundary_symbol.py
python3 -B experiments/embedded_euclidean_wall.py
python3 -B experiments/curved_collar_boundary_domain.py
python3 -B experiments/curved_collar_angular_domain.py
python3 -B experiments/tilted_collar_angular_domain.py
python3 -B experiments/tilted_collar_packet.py
python3 -B experiments/tilted_collar_cutoff.py
python3 -B experiments/tilted_wall_high_momentum.py
python3 -B experiments/tilted_adm_contour.py
python3 -B experiments/tilted_adm_grid.py
python3 -B experiments/tilted_adm_hessian.py
python3 -B experiments/tilted_adm_endpoints.py
python3 -B experiments/tilted_adm_charged_links.py
python3 -B experiments/tilted_adm_wall_order.py
python3 -B experiments/tilted_adm_york_wall.py
python3 -B experiments/tilted_adm_york_unswitched.py
python3 -B experiments/tilted_adm_york_angular.py
python3 -B experiments/tilted_adm_elastic_walls.py
python3 -B experiments/tilted_adm_elastic_domain.py
python3 -B experiments/tilted_adm_elastic_causality.py
python3 -B experiments/tilted_adm_elastic_outgoing.py
python3 -B experiments/tilted_adm_elastic_ultraviolet.py
python3 -B experiments/tilted_adm_proper_time_reference.py
python3 -B experiments/tilted_adm_proper_time_ghost.py
python3 -B experiments/tilted_adm_monopole_measure.py
python3 -B experiments/tilted_adm_constraint_regulator.py
python3 -B experiments/tilted_adm_corner_wedge.py
```

The tilted collar reproduces the smooth split-to-uncut action and first variation. A shrinking smooth cap also recovers the finite Hayward term of a crease. The Euclidean wall symbol identifies an obstruction for the local induced-metric and de Donder boundary data. The physical metric and ghost determinant remains open. [Tilted-collar and wall-symbol results](docs/roadmap/06_review_priorities.md#tilted-finite-time-caps)

Including a normal embedding on the flat Euclidean wall removes the common displacement gauge and retains one invariant bending direction at zero bulk parameter. The flat shape momentum starts at quadratic order in this sector. Curved wall controls distinguish changes in induced metric from a genuine linear shape-momentum response. [Embedding and momentum checks](docs/roadmap/06_review_priorities.md#normal-wall-embedding-and-displacement-momentum)

With both wall metrics, cap metrics and corner data fixed, the finite collar retains one planar bend and has a trivial spherical kernel after the ghost quotient in each gauge. The comparison uses the linearized Euclidean vacuum sector at nonzero time wave number, with orthogonal caps and flat bulk. [Coupled finite-collar boundary equations](docs/roadmap/06_review_priorities.md#coupled-finite-collar-boundary-equations)

The extension to $\ell=1,2$ solves both angular parities with the same wall and corner data. Both even sectors have only ghost-generated zero directions before gauge fixing. Both odd sectors have trivial kernels. [Dipole and quadrupole sectors](docs/roadmap/06_review_priorities.md#dipole-and-quadrupole-sectors-with-orthogonal-caps)

The static and complementary time sectors also have trivial physical kernels after matching both caps. In the static dipole the cap corner conditions remove an additional relative translation and a relative rotation present in the wall equations alone. [Static and complementary time sectors](docs/roadmap/06_review_priorities.md#static-and-complementary-time-sectors)

With tilted caps, a finite mixed-time calculation gives no physical bend among the tested modes after matching the induced metrics and corner data. The same Dirichlet wall data admit a growing physical even-quadrupole mode, which rules out a stationary positive Gaussian endpoint vacuum for this annulus. [Tilted caps and the Dirichlet vacuum obstruction](docs/roadmap/06_review_priorities.md#tilted-caps-and-the-dirichlet-vacuum-obstruction)

The signed wall contribution makes the unstable pair part of a nondegenerate reduced symplectic form. A finite nonstationary Gaussian normalized in that measure gives matching amplitudes in both embedding gauges and no homogeneous bend zero mode in the packet equations. [Reduced tilted-cap measure and finite packets](docs/roadmap/06_review_priorities.md#reduced-tilted-cap-measure-and-finite-gaussian-packets)

Summation of the stable quadrupole spectrum removes the radial proper-time cutoff for the reduced packet in a specified finite scheme. The relative normal ghost determinant cancels its trace factor on the tilted strip under the same cutoff. The full covariant metric and corner determinant remains open. [Proper-time removal and determinant scope](docs/roadmap/06_review_priorities.md#proper-time-removal-in-the-reduced-quadrupole-and-normal-ghost-sector)

The full vector ghost trace converges at fixed positive proper time in the tested angular sector. The metric inner-wall bending branch instead develops unbounded negative spectral parameter. Localized modes satisfy the same tilted endpoint and corner conditions and rule out an ordinary metric heat evolution for this domain. [High-momentum Ward rows and metric heat obstruction](docs/roadmap/06_review_priorities.md#high-momentum-ward-rows-and-obstruction-to-the-metric-heat-trace)

Direct ADM multiplier variation gives a nonzero constraint on the isolated negative covariant branch. In the tested constraint and wall blocks the Fourier projection and the continued physical Gaussian give the same tilted-packet amplitude in both gauges. [Constraint-first ADM contour](docs/roadmap/06_review_priorities.md#constraint-first-adm-contour-for-the-tilted-packet)

The common tilted gauge grid retains the proper lapse, shift and wall and corner embedding rows. Correcting the wall first jet removes a coordinate near-zero direction. Joint radial and temporal refinement recovers the high-frequency constraint residual that a fixed grid loses. [Common tilted gauge grid](docs/roadmap/06_review_priorities.md#common-tilted-gauge-grid-and-order-of-constraint-projection)

The independent Einstein–GHY expansion reproduces the lapse and shift constraints on the collar. Including their velocity images in the discretization eliminates a spurious multiplier Schur term. The bare tilted-cap symplectic form and the selected quadrupole packet transfer agree in both gauges. [Bare action and cap momentum](docs/roadmap/06_review_priorities.md#bare-einsteinghy-hessian-and-tilted-cap-momentum)

The cap and Hayward joint variations determine the endpoint phase and the boundary measure in the retained chart. Transforming the same packet with this phase gives matching determinants and amplitudes after integrating the finite lapse, shift, embedding and ghost system. Radial and time refinement preserve a trivial physical bend kernel for the retained unstable pair. The unrestricted determinant and full-domain kernel remain open. [Tilted cap phase and corner measure](docs/roadmap/06_review_priorities.md#tilted-cap-phase-and-corner-measure)

The charged-link comparison recovers the wall stress and the proper multiplier rows from the bare ADM action. It resolves the constraint signal of the negative wall branch through \(k=8192\), and extends the matched finite determinant and physical bend test to thirteen quadrupole configuration modes. The reduced cutoff limit applies at zero wall source. The Euclidean cap-ordered cross-wall response grows with the stable-mode cutoff, while an independent geometric-time ordering control stays bounded over the tested range. [Charged ADM links and radial cutoff](docs/roadmap/06_review_priorities.md#charged-adm-links-and-radial-cutoff)

Independent wall clock variations preserve the pulled-back boundary source with its lapse Jacobian. The retarded quadrupole resolvent shows the cross-wall light-travel delay. Ordering the wall events before analytic continuation gives a convergent sourced reduced cutoff amplitude in both gauges. The unrestricted determinant still requires independent physical boundary fluctuations and the remaining off-shell bulk blocks. [Independent wall clocks and causal charge order](docs/roadmap/06_review_priorities.md#independent-wall-clocks-and-causal-charge-order)

The York wall calculation allows an independent conformal size on each wall and fixes its outward mean curvature. The bare tilted cap and corner measure matches the signed wall oscillator form in both gauges. The unreduced Fourier wall determinant and the causal reduced relative determinant also agree between gauges. The absolute unrestricted York determinant remains open. [York wall deformation and causal cutoff](docs/roadmap/06_review_priorities.md#york-wall-deformation-and-causal-cutoff)

The unswitched York calculation couples the quadrupole wall histories from cap to cap. The fixed-size kernel in the declared reduced normalization converges in both gauges. The all-angular causal limit is obstructed by a physical outer-wall branch whose growth increases as \(\ell^{1/3}\) in the same two-wall annulus. [Unswitched York transfer and angular instability](docs/roadmap/06_review_priorities.md#unswitched-york-transfer-and-angular-instability)

The elastic boundary action gives the two conformal wall sizes independent dynamics at proper background half-width \(1/8\). Different material coefficients on the two walls give a uniform high-angular evolution norm for the physical radiation and preserve the radial light-travel delay. A derivative-free pressure spring retains the York instability, and equal material coefficients can give a faster inner-wall instability. The tested asymmetric action keeps one real negative-energy branch at high angular momentum and finite complex modes at low angular momentum. The static vacuum bend kernel is trivial for \(\ell\ge2\). Both gauges give the same reduced quadrupole packet limit and a nonzero endpoint history gap. The unrestricted ADM and ghost estimate, angular domain of dependence, and all-mode cutoff comparison remain open. [Elastic wall action](docs/roadmap/06_review_priorities.md#elastic-wall-action-and-uniform-angular-evolution)

The unreduced elastic calculation matches the tilted boundary and corner geometry and the finite-frequency Faddeev–Popov determinant ratios. Matched tilted caps eliminate the monopole mass, the affine electric dipole charges and the axial spin in the tested vacuum kernel. The common coordinate frames remain as gauge directions. The inherited normal ghost chart loses \(\ell^{1/3}\) in the ordinary trace norm at the turning point and \(\ell^{2/3}\) near the first Neumann resonance. An outgoing normal condition restores a uniform ghost trace bound. The all-angular Lorentzian contour and cutoff-removed determinant require an estimate for the physical boundary system coupled to the ghost and corner conditions. [Unreduced elastic wall symbols](docs/roadmap/06_review_priorities.md#unreduced-elastic-wall-symbols-and-the-glancing-ghost)

The outgoing normal gauge now shares the tilted corner data and quadrupole packet with the position gauge. A causal bulk-wave and wall-wave iteration controls the angular propagation of the local curvature and wall sizes. The position and outgoing gauges give the same radial cutoff limit for the quadrupole. Both real signatures and the tested complex mode planes admit a common real phase-space contour at finite cutoff. The isolated high-angular negative-energy branch has a convergent phase after four angular subtractions. The full determinant still needs a common subtraction for all metric and ghost towers, the angular cap-state normalization and the unreduced corner domain. [Outgoing elastic chart](docs/roadmap/06_review_priorities.md#outgoing-elastic-chart-and-angular-causality)

The elastic ultraviolet calculation separates three positive and one negative localized wall branch from the propagating radial determinant. The independent radial discretization matches the even and odd relative resolvents. Both parity channels give the same oriented wall logarithm. A fixed-scale radial subtraction before the angular sum gives a mixed \(L^2\log L\) term in the reduced energy, and a joint smooth contour cutoff has a different verified divergence structure. The common four-dimensional metric and ghost subtraction remains open. [Wall and propagation ultraviolet coefficients](docs/roadmap/06_review_priorities.md#ultraviolet-separation-of-wall-modes-and-radial-propagation)

The proper-time comparison restores the Dirichlet and odd references. The independently computed odd Robin logarithm matches the reduced spectral reconstruction, and the orthogonal scalar corner gives a separate normalization check. The critical outgoing ghost acquires an unbounded negative branch after Wick rotation. An outgoing coefficient of \(1/2\) preserves the tested Lorentzian packet and restores the smooth-wall ghost heat domain. A separate off-shell elastic metric branch still diverges and is excluded by the ADM constraints. The full determinant requires the regulated constrained system and its tilted-corner terms. [Proper-time reference and Wick-domain audit](docs/roadmap/06_review_priorities.md#proper-time-reference-and-wick-domain-audit)

The tilted monopole mass chart recovers the canonical wall-area measure when the ADM edge pairing is included. In the retained quadrupole history the regulated physical Green block agrees in the wall-position and subcritical outgoing gauges. A local tilted Dirichlet wedge gives a separate leading joint-area term. The orthogonal warped shell and the intrinsic sphere product have different corner logarithms, providing a test for the missing extrinsic terms in the tilted calculation. [Constraint-first measure and tilted joint controls](docs/roadmap/06_review_priorities.md#constraint-first-measure-and-tilted-joint-controls)

The GitHub workflow runs the fast suite for pushes and pull requests and adds the multiprecision control on scheduled and manual runs. [Research checks workflow](.github/workflows/research-checks.yml)
