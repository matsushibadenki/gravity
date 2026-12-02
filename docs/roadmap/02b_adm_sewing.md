# ADM sewing and boundary evolution

[Roadmap index](../../roadmap.md)

### Origin of the null modes, relative-time refinement and same-state composition

🟢 [Done] Construct the spatial shifts $W=f(r^2)Qx+g(r^2)Yx$ separately on each face. The polynomials vanish at the seam and, on the outer shell, at the outer wall. Take their symmetrized gradients in the original Cartesian tensor basis, impose the existing primary rows and repeat the surviving metric variations unchanged on every time slice. At orders two and three these spaces have dimensions 10 and 14. All principal-angle cosines against the measured near-zero eigenspaces are one within $10^{-7}$. Endpoint metric evaluation has full rank on each space. Thus these are static residual proper spatial gauge histories admitted by the free endpoints. Fixing both endpoint metrics removes every one of them. [Gauge generator reconstruction](../../experiments/einstein_residual_spatial_gauge.py)

🟢 [Done] Independent radial refinement of the stationary time Hessian uses shifted Legendre polynomials in $r^2$ spanning the same Cartesian tensor families. At fixed configuration, whiten the spherical radial and angular momentum components by QR quadrature, restrict the DeWitt inverse to the two shift tests and projected trace gauge, and form the interface flux compliance. For a unit relative time the dressed flux condition fixes the bare jump $u=(-6,1)/16$. The remaining time curvature is $u^T(S_L+S_R)^{-1}u$, with $S_i$ the conditional flux compliance. This reproduces both full-link Schur residuals. At $N=16,32,64,96,128$ the residual is $0.02848273,0.01496229,0.00766207,0.00514791,0.00387579$. Extending each of the three proper smearing families to $N-1$ tests per side gives $0.02857723$, $0.01522035$, $0.00787694$, $0.00531499$, and $0.00401085$ at the same five orders. Its largest relative change under twelve additional quadrature points is below $5\times10^{-9}$. The collar half-width is $1/8$ throughout. Only the momentum Schur coefficient is refined to these high orders. [Refinement and quadrature checks](../../experiments/einstein_time_schur_refinement.py)

A free-intercept fit $A+B/N+D/N^2$ using $(24,32,48,64)$ gives $A=-1.34\times10^{-6}$, and using $(48,64,96,128)$ gives $A=-1.03\times10^{-6}$. The fixed-smearing sequence supports decay approximately as $0.50/N$ in this radial regulator. These fit shifts measure sensitivity to the fit window. They do not bound the physical continuum residual under other time or boundary prescriptions.

🟢 [Done] In the radiative sector, use a normalized product Gaussian on the private interior master coefficients and the existing trace polarization for the endpoint flux packet with center $(2,-3)$ and width $0.2$. Use this preparation at both temporal ends. For each cut face, integrate private histories first with the geometric spatial action and the proper-distance source. Integrate the shared two-component trace history once. Carry the free-propagator mass determinant and its Lorentzian phase through the same composition. The independently assembled full-domain master kernel uses the same field space and endpoint wavefunctions. For three links at orders two through four and source strengths $0,\pm0.1$, the largest absolute deviation of the complex amplitude ratio from one is below $1.1\times10^{-10}$. This comparison uses a declared flux map and a unit precision for the interior packet arguments in the specified coordinates. [Lorentzian packet comparison](../../experiments/einstein_endpoint_packet_composition.py)

🟢 [Done] Also compare the weak ADM links directly to a single global Cartesian tensor polynomial on $[0,2]$ with no seam variables. Prepare flat configurations at both temporal endpoints, use the same three-link evolution and signed proper-distance curvature source, and preserve the marked probe sphere and outer wall in the global proper smearings. The distributional endpoint normalization and source-independent determinants cancel in $Z[j]/Z[0]$. Both endpoint-restricted Hessians have zero measured nullity at the two orders. For $j=0.1$ the deviation of the cut-to-uncut ratio of these normalized amplitudes from one is 0.0548363 at order two and 0.0757790 at order three. The cut and uncut source susceptibilities are respectively $(46.14015,35.17151)$ and $(52.97409,37.81466)$. Independent piecewise tensors and a single global polynomial give different finite approximation spaces even at the same named order. Thus this direct weak comparison fails to match at these cutoffs. The agreement of radiative packet amplitudes and the small time Schur residual do not resolve this discrepancy. [Single-domain ADM endpoint test](../../experiments/einstein_uncut_endpoint_response.py)

### Matched radial mesh and the geometric junction

🟢 [Done] At collar half-width $1/8$ and unit elapsed time, assemble the unreduced linear quadrupole ADM action on $[0,2]$ with the marked sphere at $r=1$. Use uniform radial cells and quartic splines in $r^2$ for the four regular Cartesian tensor coefficients of both the metric and momentum. The uncut chart uses one $C^1$ space. The cut chart starts with independent face coefficients. Matching their values and first derivatives gives precisely the uncut approximation space. Use the same global proper shift and lapse test functions in both charts, assembled by restriction on each face. The shifts vanish at the marked sphere and outer wall. The lapse and its first derivative vanish there. Use the same proper-distance curvature source, including the displacement of the collar, and three real Lorentzian time links. [Bulk, source and time-link assembly](../../experiments/einstein_matched_mesh_sewing.py)

For the retained proper shift rows $S$, pair $Sp=0$ with $Sq=0$ in the radial Gram metric. The Faddeev–Popov determinant is $\det(SS^T)$. The source is orthogonal to these shift directions to relative tolerance $10^{-7}$. The numbers of independent shift rows on the four meshes are 10, 18, 34 and 66. For orthonormalized configuration and momentum rows $C_q,C_p$, the integrated Dirac density is $|\det(C_q C_p^T)|$. It equals the absolute determinant of the pairing of their null-space bases, which cancels the Jacobian to canonical momenta. In the cut frame calculation the matched bare momentum traces leave two dressed flux equations proportional to $6\Delta T-2\Delta\eta$ and $-\Delta T+\Delta\eta$. Together with the tangential match and the common frame gauge these fix the frame displacements. The additional Dirac factor and the ordinary frame constraint Jacobian both equal $1/64$ in the specified frame coordinates. Their ratio is one. [Frame rows and mixed Poisson brackets](../../experiments/einstein_matched_mesh_frames.py)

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

Project the source covector onto the Gram-orthogonal geometric complement of the intersection. There is one directly sourced linear combination and a 12-dimensional source kernel within this complement. Its Gram norms at 1, 2, 4 and 8 cells per side are 1.62504, 1.52520, 2.82220 and 1.95150. The jump components are metric values and metric derivatives. The momentum jumps and relative time vanish in this direct projection. At eight cells, the normalized derivative traces in the Cartesian coefficient order $(YI,Q,x(Qx)^T+(Qx)x^T,Yxx^T)$ are $(-0.525,-1.425,0.985,-0.241)$ with derivatives taken in $s=r^2$. Each trace covector is divided by its ambient Gram norm. These numbers describe the Gram representative of the direct source, with dynamical mixing still present in the inverse time-link operator. The excluded conforming direction has direct source overlap below $3	imes10^{-15}$. [Constraint and source projections](../../experiments/einstein_matched_mesh_frames.py)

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

For the broken primary rows $C$, the relative-time variation is $v=JC^T u$ with $CJC^T u=0$ and $\delta\Delta T(v)=1$. Its secondary row is $v^T H$ for the quadratic Hamiltonian Hessian $H$. At fixed relative boost, the dressed radial and tangential flux constraints require the bare jump to vary by $(-6,1)/16$ along $v$. The numerical constraint calculation verifies this identity and the nonzero discontinuity along $v$. Smooth momentum matching forbids it. Consequently, varying the broken action along $v$ and then restricting its secondary row to smooth histories imposes an extra condition on one linear combination. Varying the smooth action directly admits only smooth tangent variations and contains no independent equation from $v$. This argument applies to the linearized smooth identification and the stated boundary polarization. [Primary null vector and preservation check](../../experiments/einstein_matched_mesh_frames.py)

🟢 [Done] Keep the collar half-width at $1/8$ and the flat endpoint state. Invert the constrained Lorentzian Hessian against the same source covector. At four, eight, twelve and sixteen cells per side and six time links, the per-unit-source peak norms of the normalized momentum traces are 12.17, 28.29, 64.50 and 111.17. The corresponding normalized relative-time peaks are 0.873, 1.019, 1.241 and 1.420. Both channels have zero direct projection. In the face Gram metric the components of the driven boundary history perpendicular to the directly sourced metric axis carry between 0.99883 and 0.99982 of its norm across those meshes. This measures dynamical mixing in the regulated coordinates. [Driven history](../../experiments/einstein_matched_mesh_frames.py)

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

On independent faces, pairing the bare one-sided lapse and shift charge rows with the bulk Poisson tensor gives rank two for the mixed block at two, four and eight radial cells on both sides. At eight cells its unit-row singular values are $(0.0422,0.00800)$ inside and $(0.0530,0.00907)$ outside. Appending independent canonical coordinates and imposing four commuting constraints $P+Q=0$ on these bare charges would therefore miss the mixed brackets. The calculation concerns the bare trace charges and leaves the full ADM constraint algebra with embedding and corner terms open. [Symbolic and finite-dimensional checks](../../experiments/einstein_marked_sphere_charges.py)

### Independent faces and the mixed Dirac measure

🟢 [Done] Keep the interior and exterior tensor coefficients and frame variables independent before imposing the junction. In the regulated round-tube model the Einstein corner potential contains $\sum_i\sigma_i A_i\delta\eta_i/(8\pi G)$, with $\sigma_i=(+1,-1)$ for the two faces. The time and tangential displacement terms pair with the oriented energy and tangential momentum. Absorb the orientation into the canonical frame momenta. With the existing model normalization the three face momenta obey
$$(P_T,P_X,P_\eta)_i=\sigma_i(-E_i,\ 9.6 b_{p,i}+0.6(\eta_i-T_i),\ 0.1 K_i).$$
The oriented corner form is used together with the bulk metric–momentum form. Match induced trace and energy, relative tangential position and boost, and the two dressed fluxes. Their frame-dependent shifts are $(6T-2\eta,-T+\eta)/16$. Keep the relative time independent at the primary stage. The primary mixed Poisson matrix has one null direction with nonzero relative-time variation. Preservation against the quadratic Hamiltonian gives the secondary row. The full second-class matrix uses both metric and momentum derivatives of the charges, plus the frame Poisson terms. [Tilt and multiplier conventions](../../experiments/einstein_joint_adm_time_control.py)

For the complete row matrix $C$ and bulk-plus-frame canonical Poisson tensor $J$, the finite measure is $\delta(Cz)\sqrt{\det(CJC^T)}\,dz$. In the orthonormal null basis $V$ of $C$, coarea divides the bracket factor by $\sqrt{\det(CC^T)}$. Check the resulting density independently against $\sqrt{\det(V^T J V)}$. Compare the common average-frame section with the section that sets the interior frame to zero. Translate the two frame positions together and include the compensating change $\pm0.6(\delta\eta-\delta T)$ of the tangential momenta. This map preserves the junction, the canonical link bilinear, the source and the flat endpoint lift. The Dirac density transforms with the determinant of the explicit tangent-coordinate map.

🟢 [Done] At collar half-width $1/8$ and flat metric and frame endpoints, independently reduce the time links in the two sections. At one through eight radial cells per side and three and six time links the susceptibilities agree within $1.2\times10^{-9}$. At eight cells and three links the coarea-adjusted log density in the average section and the Jacobian-transported density in the interior section are both $-12.436237$ in the reported coordinates. At $j=0.1$ the measured susceptibility agreement bounds the complex ratio of source-normalized amplitudes to within $6\times10^{-12}$ of one. These results concern the three-frame regulated junction with independently prepared faces and the stated flat endpoint coordinates. A separate normal embedding coordinate and its charge have yet to be represented in this model. [Mixed matrix, coarea and gauges](../../experiments/einstein_matched_mesh_frames.py)

### Independent radial coordinates and the ADM momentum generator

🟢 [Done] Use the canonical kinetic term on each face to vary a radial embedding coordinate $R_i$ independently. For a vector $W_i$ with unit radial quadrupole at the sphere, the bare metric changes as $q_i=\bar q_i+R_i\mathcal L_{W_i}g$. The coefficient of $\dot R_i$ in the bare bulk kinetic term is the differentiable ADM generator
$$G_i[W_i]=\int_i p_i^{ab}(\mathcal L_{W_i}g)_{ab}
=-2\int_i W_{i,a}\nabla_b p_i^{ab}+2\int_{\partial i}W_{i,a}p_i^{ab}n_b.$$
Use the same oriented surface momentum flux as in the marked-sphere Green identity. The outer-wall term vanishes for the chosen shift, and the center is regular. In the Gram-normalized quadrupole basis the two sphere terms are $\sigma_i1.6p_{nn,i}$. The sign of the constraint below uses $R_i$ as the coordinate shift, with the physical collar anchor displacement $-R_i$.

🟢 [Done] Put both $R_i$ and their momenta in the same finite time-link matrix as the existing mixed junction. The canonical extension keeps $\bar P_i=P_i+G_i$ as the momentum in the invariant chart. Pull the tensor Hamiltonian and junction rows back to the dressed variables, and impose $\bar P_i=0$ with two radial gauge rows. The source is the bare metric functional minus $C_iR_i$ on each face. Each $C_i$ is the integral of $48[1-64(r-1)^2]/r^3$ over that face's part of the half-width-$1/8$ collar. This cancels the variation of the bare source along each radial shift separately. Test the full bracket determinant, including the pullback of the old mixed rows and the new radial momentum and gauge rows, against the coarea-adjusted symplectic measure. The two radial sections fix $R_i=0$ or make it linear in the dressed metric. Both give $R_i=0$ at the same flat endpoints. Repeat each section in the average-frame and interior-frame gauges. This is a canonical extension of the existing regulated action with transported dynamics.

For 2, 4 and 8 radial cells per side and 3 and 6 links, the radial-section susceptibilities agree with their zero-embedding frame controls within $1.3\times10^{-9}$. The relative bulk-defect norm decreases from roughly 1.032 at two cells to 1.005 at eight. Reproduce with `python3 -B experiments/einstein_matched_mesh_sewing.py --cells 2 4 8 --steps 3 6 --radial-embedding`.

The ADM Green identity identifies the surface charge on the strong momentum constraint. On the actual weakly constrained tensor chart, the norm of the difference between the full generator and the surface charge is comparable to the norm of the charge itself. Thus the numerical phase-space integral uses the full differentiable generator. The surface-charge-only action for an independently moving geometric seam and its state still require the bulk momentum constraint and the embedding variation of the Hamiltonian. [Radial momentum and phase-space integration](../../experiments/einstein_radial_embedding_control.py)

### Flux-preserving momentum tests and the moving-tube action

🟢 [Done] For each independent face, add the volume part of the momentum constraint, computed as the smeared Lie-gradient pairing minus the oriented sphere charge. Use the two shifts generated by $(4-r^2)/3$ times $Y_{\rm cart}x$ and $Qx-Y_{\rm cart}x$. They give unit radial and half-unit tangential gradient amplitude at the marked sphere. Both vanish at the Dirichlet wall. Test the two other profiles with the same sphere values and radial factor $[(4-r^2)/3]^2$. The new momentum subspace is nested in the old one, and the joint map to the four oriented face fluxes keeps rank three in both frame sections. Equality of the ranks on nested spaces implies equality of the allowed flux images. In particular the tests permit the previously allowed nonzero radial and tangential fluxes.

| Cells per side | Targeted volume residual divided by radial flux | Independent residual divided by joint flux, before | Independent residual divided by joint flux, after |
|---:|---:|---:|---:|
| 2 | $<3\times10^{-15}$ | 1.1183 | 0.1252 |
| 4 | $<5\times10^{-15}$ | 1.0505 | 0.0721 |
| 8 | $<1.3\times10^{-14}$ | 1.0209 | 0.0447 |

The two inequalities summarize the results of both frame sections. The targeted cancellation follows from imposing the new rows. The independent profiles measure residual bulk divergence beyond those rows. This is a momentum subspace check. The previous complete phase-space integral still uses its original weak constraints. [Flux test implementation](../../experiments/einstein_radial_embedding_control.py)

🟢 [Done] Obtain the pure geometric moving-boundary block directly from the Einstein boundary action in the flat reference, including the endpoint joint. For an outward-oriented round tube of radius $R(t)$, velocity $v=\dot R$, and boost $\eta=\operatorname{atanh}v$, the timelike extrinsic curvature is $\gamma^3\dot v+2\gamma/R$. In units $4\pi/(8\pi G)$, the GHY density is $R^2\dot\eta+2R$. The joint subtraction removes the endpoint difference of $R^2\eta$, giving $L=2R-2Rv\eta$. Its Legendre expression is $H=-2R/(1-v^2)$. No reference boundary subtraction is applied here. For the quadrupole tube $R=a+u(t)Y$, direct expansion of the timelike unit normal and its divergence gives
$$L^{(2)}=\frac{\int Y^2d\Omega}{8\pi G}\left(\frac{6u^2}{a}-2a\dot u^2\right).$$
The quadratic Hamiltonian from this block has the opposite sign on the $u^2$ term and the same sign on the velocity term. Orientation reverses the full block. It cancels for a common smooth trajectory and contributes on independently moving faces. The normal-motion coupling to bulk momentum follows from the $dot R G[W]$ term in the ADM canonical one-form. The mixed metric, momentum and moving-frame terms required for a full quadrupole Hamiltonian remain to be derived. [Moving tube and joint expansion](../../experiments/einstein_moving_tube_action.py)

🟢 [Done] Recheck the inherited canonical extension at half-width $1/8$ and flat endpoints. For two, four and eight radial cells with three time links, the Dirac and pullback measures agree in both frame sections and in both radial sections. The largest susceptibility change from adding the radial coordinates with transported dynamics is below $6.5\times10^{-10}$. This check precedes incorporation of the new volume rows and the moving-tube block as one constrained Hamiltonian.

### Mixed moving-tube variation and sourced momentum preservation

🟢 [Done] On the flat timelike cylinder of radius $a$, write $B^{ab}=K^{ab}-K\gamma^{ab}$ and use the outward convention in which the on-shell covariant metric variation is $-\int\sqrt{|\gamma|}B^{ab}\delta\gamma_{ab}/(16\pi G)$. Let $U$ be the deformation along the cylinder normal. Vary the curvature by $\delta_U K_{ab}=-D_aD_bU+UK_a{}^cK_{cb}$, the induced metric by $2UK_{ab}$ and the metric perturbation evaluated on the moving surface by
$$U\partial_r h_{ab}+h_{ra}D_bU+h_{rb}D_aU.$$
In an orthonormal angular frame, the components of $\delta_U(\sqrt{|\gamma|}B^{ab})/\sqrt{|\gamma|}$ are $2U/a^2-\Delta_{S_a}U$, $D^A\dot U$ and $-D^AD^BU+(-\ddot U+\Delta_{S_a}U+U/a^2)\gamma^{AB}$. Contract these with $h_{tt}=-2n$, $h_{tA}=\beta_A$ and $h_{AB}$ and add the pullback term contracted with the background $B^{ab}$. For example, in units $1/(8\pi G)$ the lapse and radial shift terms are
$$ n(2U/a^2-\Delta_{S_a}U)+2U\partial_r n/a-2\beta_r\dot U/a.$$
Reverse the sign on the opposite face. Use the same flat temporal endpoint in taking the variation. This yields the mixed boundary variation before eliminating the lapse and shift. The time-discrete Hamiltonian still needs the corresponding momenta and multiplier equations. [Symbolic checks](../../experiments/einstein_moving_tube_action.py)

🟢 [Done] Insert the four flux-preserving volume rows into the existing first-order time-link integral at collar half-width $1/8$. Their mutual bracket after the old Dirac reduction vanishes numerically, so pairing these rows with themselves gives a singular measure. Their Hamiltonian preservation gives four additional rows. The source projection onto the primary null directions is nonzero. Impose these secondary conditions with an affine displacement proportional to the link source. Include the induced constant and linear terms in the Gaussian. The displacement vanishes at the flat endpoints. The augmented bracket is nonsingular on each slice and the completed rows retain joint flux rank three. Compare the bracket density with the coarea-adjusted induced measure and transport the latter between the two common-frame sections.

With 2, 4 and 8 radial cells per side and three time links the flat-endpoint Hessian of this inherited-action integral has two null directions in each frame section. The source projection onto the null space has magnitude about 0.526, 0.534 and 0.539, respectively. A zero eigenvalue with a nonzero source projection produces a distributional constraint upon Lorentzian integration. Dropping that mode would change the source response. Thus this calculation supplies no finite source-normalized susceptibility. [Affine volume integral](../../experiments/einstein_radial_embedding_control.py)

### First-order moving-tube link and endpoint null support

🟢 [Done] Integrate the metric acceleration cross term by parts at the flat temporal endpoints. For a quadrupole tube, the coefficient of the embedding velocity in the mixed boundary Lagrangian is $B=-\partial_t\operatorname{tr}_{S_a}h/2-2\beta_r/a-6\beta_t/a^2$, where $\beta_t$ multiplies the angular gradient of the quadrupole. The remaining metric terms enter the velocity-independent potential $V_h$. Before harmonic projection the mixed spatial density is $h_{AB}D^AD^BU/2-(\Delta U+U/a^2)\operatorname{tr}_{S_a}h/2+U\partial_r(\operatorname{tr}_{S_a}h)/(2a)+h_{rA}D^AU/a$, with the radial derivative taken in the fixed cylinder frame. With orientation $\sigma$ and the common angular normalization suppressed, the midpoint potential is $V=6u^2/a+u(8n/a^2+2\partial_r n/a+V_h)$. The first-order Hamiltonian of this boundary block is
$$H_{\rm tube}=-\frac{(P-\sigma B)^2}{8\sigma a}-\sigma V.$$
Use $P\Delta u-\Delta t H_{\rm tube}$ on one link, plus the collar source of half-width $1/8$. Direct substitution of the momentum equation $P=\sigma(B-4a\Delta u/\Delta t)$ recovers the quadratic boundary link. At this stationary momentum, varying the lapse value, normal lapse jet, radial shift and angular shift adds $\sigma\Delta t(8u/a^2,2u/a,-2v/a,-6v/a^2)$ to the respective bulk-plus-boundary equations, where $u$ is the midpoint and $v=\Delta u/\Delta t$. These are contributions to the multiplier equations. If imposed by themselves, the lapse jet and radial shift variations would freeze both the midpoint and the velocity. The bulk and charge terms must share those multipliers. [Symbolic link and multiplier checks](../../experiments/einstein_moving_tube_first_order.py)

🟢 [Done] In the existing flux-preserving volume integral, reconstruct the projection of the affine source onto the endpoint Hessian null subspace as a full history. At 2, 4 and 8 cells per side and three time links, the source-coupled null history has slice norm fractions near $(0.45,0.62,0.65,0)$ in both frame gauges. The fractions are normalized in the Euclidean norm over all history slices. The last slice carries no resolved component. Deleting only the surplus terminal momentum therefore cannot remove this source coupling. The previous result of no finite susceptibility applies to this inherited-action diagnostic. [Null reconstruction](../../experiments/einstein_uncut_endpoint_response.py)

### Shared-multiplier Legendre transform

🟢 [Done] At fixed collar half-width $1/8$, write $q$ for the angular metric trace of the quadrupole and $u$ for the radial worldtube coordinate. In the trace projection, the bulk velocity is $w=\dot q-g\beta$ with $g\beta=4\beta_r/a-12\beta_t/a^2$. The tube gives $-\sigma\dot q\dot u/2$ and the explicit velocity coupling $\sigma d\beta\dot u$ with $d\beta=-2\beta_r/a-6\beta_t/a^2$. The sign $\sigma$ is the face orientation. The joint Legendre transformation therefore gives the metric momentum $p=mw-\sigma\dot u/2$, where $m$ is the trace kinetic coefficient. With the same shift in both terms, its variation reads $-g^Tp+\sigma(d-g/2)^T\dot u$. In the normalization of the existing tube calculation the direct tangential velocity term cancels, while the radial coefficient becomes $-4\sigma\dot u/a$. The two lapse variations add $8\sigma u/a^2$ and $2\sigma u/a$ to the unspecified bulk-plus-charge rows $C_n,C_{n_r}$, respectively. A block-matrix Legendre transform of the trace and embedding velocities reproduces all four shared variations by symbolic substitution on a midpoint time link.

The trace-projected Hamiltonian has a rank-one shift Hessian. At a nonsingular joint kinetic matrix, the radial shift carries a quadratic coefficient and the tangential shift retains its multiplier role in this projection. Verify explicit elimination of that quadratic slot against the Schur complement. This is a property of the trace projection with the mixed terms shown above. The rank for the combined constraint problem must be computed after including the remaining bulk, boundary charge and corner contributions. [Symbolic time link](../../experiments/einstein_shared_worldtube_link.py)

For a quadratic auxiliary block $A$, with mixed block $L$ and auxiliary source covector $e$, the elimination replaces the Hamiltonian Hessian by $H-LA^{-1}L^T$ and the physical source covector by $d-LA^{-1}e$ when the Hamiltonian includes $-j(d^Tz+e^T\beta)$. The corrected physical source enters the secondary equation $v^T H_{\rm red}z=jv^Td_{\rm red}$ for each null Hamiltonian direction $v$ of the completed primary matrix. Lapse and shift slots must first be classified jointly to identify these directions.

### Numerical common-multiplier trace maps

🟢 [Done] Keep the curvature collar prescription at half-width $1/8$. On the actual compatible quartic spline spaces, use the wall-clamped but seam-released lapse and shift functions. For $s=r^2$, write the lapse as $r^2 f(s)Y$, and the shift as $f_s(s)Qx+g_s(s)Y_{\rm cart}x$. The map to the four shared multiplier amplitudes at $r=1$ is $(f,2f+2f',f_s+g_s,f_s/2)$ evaluated at $s=1$. Its kernel is the previously seam-clamped test space. Construct unit lifts of the four amplitudes and restrict them separately to both faces. Compute the ADM bulk rows by combining the numerical lapse Hessian and shift-gradient pairings with the oriented Green charges. The scalar and momentum constraint Green subtractions have opposite signs in this convention. Reassembling the lapse pairings from their unit-lift spline basis verifies the change of smearing coordinates.

| Cells per side | Multiplier trace rank | Seam-clamped test dimension | Relative charge defect on the matched trace space |
|---:|---:|---:|---:|
| 2 | 4 | 31 | $3.70\times10^{-16}$ |
| 4 | 4 | 63 | $2.46\times10^{-16}$ |
| 8 | 4 | 127 | $1.46\times10^{-15}$ |

The two-face volume row rank is four throughout. In this test the lapse-value charge matches the one-sided radial derivative of the angular trace as well as the metric values and bare flux traces. The compatible $C^0$ tensors do not supply that derivative match automatically.

As a separate bare kinetic check, insert the numerical angular trace covector $\ell$ into the mixed momentum contribution $-\sigma\kappa\ell\dot u/2$, with $\kappa=I_Y/(8\pi G)=0.1$ in the regulated units. The partial bulk Legendre transform with inverse mass $D$ gives the embedding velocity coefficient $-4\sigma\kappa-\kappa^2\ell^TD\ell/4$ at the unit sphere. The values for the inner and outer face are $(-0.26552,0.46060)$, $(-0.32313,0.44573)$ and $(-0.36355,0.42751)$ at the three cutoffs. These coefficients precede the joint lapse and shift elimination and the Dirac reduction. [Numerical jet and kinetic checks](../../experiments/einstein_shared_multiplier_traces.py)

### Shared radial shift in the two-face kinetic block

🟢 [Done] At fixed collar half-width $1/8$, assemble the two independent face kinetic matrices with a single shared shift. After accounting for the mixed trace velocity in the metric momentum, the embedding part of the Hamiltonian on each face is $(P_i+\sigma_i\kappa\ell_i^TD_i p_i/2+4\sigma_i\kappa\beta_r)^2/(2I_i)$ at unit radius. Here $I_i$ is the bare embedding velocity coefficient and $\ell_i$ is the angular trace row. The bulk shift term uses the numerical unit-jet gradient rows and the corrected canonical metric momentum. Reconstruct both momenta from the link velocities and verify stationary elimination against the Schur expression.

| Cells per side | Shared radial shift Hessian | Absolute inverse |
|---:|---:|---:|
| 2 | −0.2552174 | 3.9182 |
| 4 | −0.1361929 | 7.3425 |
| 8 | −0.0658399 | 15.1884 |

The two oriented contributions do not cancel in this bare block. The tangential shift has zero quadratic coefficient in this projection. The shrinking radial coefficient makes its inverse sensitive to missing corner terms and to radial refinement. These tests keep the two embedding velocities independent and precede imposing the corner constraints. [Two-face kinetic calculation](../../experiments/einstein_shared_multiplier_traces.py)

### Lapse-restricted shared shift

🟢 [Done] Keep collar half-width $1/8$. In the kinetic link include the two numerical differentiable lapse rows plus the oriented moving-tube contributions $\sigma\kappa(8u,2u)$ at unit radius. Restrict the velocity to the kernel of those rows before the Legendre transform. For the two-face velocity matrix $K$, velocity–shift block $B$, explicit shift block $A$ and orthonormal lapse kernel $V$, the shift Hessian is $B^TV(V^TKV)^{-1}V^TB-A$. With no lapse restriction this reproduces the bare radial coefficient. For 2, 4 and 8 cells per side, the Frobenius norms with the restriction are $3.78\times10^{-15}$, $4.45\times10^{-15}$ and $1.12\times10^{-14}$. The remaining linear shift map has rank two in every case. There is no radial quadratic Schur elimination on this restricted kinetic block.

Check also the smooth sub-block with matched angular metric trace and matched radial trajectory. The common displacement direction has zero kinetic pairing and zero shift–velocity pairing on that sub-block. The oriented area–boost corner potential is first order in velocity and does not supply a velocity Hessian in this test. Its effect on the symplectic constraints and the source has yet to be worked out. The common displacement check concerns the kinematic block with matched traces. It does not classify a flat-endpoint null mode of the full Lorentzian Hessian. [Lapse-restricted kinetic calculation](../../experiments/einstein_shared_multiplier_traces.py)

### Corner pairing and primary null directions on the lapse surface

🟢 [Done] Keep the collar half-width $1/8$. Add independent boost coordinates to the lapse-restricted kinetic chart. The corner potential on each face is $\sigma\kappa(\ell q/2+2u)d\eta$, with the reference area removed and the radius set to one. Pair its momentum constraint with the two linear shared shift rows. The four-row Poisson matrix has rank two at 2, 4 and 8 cells per side. Its nonzero singular values occur in equal pairs of about 0.9813, 0.9122 and 0.9110, respectively. Common unit radial motion changes the two signed area charges by $(0.2,-0.2)$. Hence this motion pairs with a relative boost despite being a null direction of the smooth kinetic Hessian. Its pairing cancels for a common boost.

Add the two bare flux jumps evaluated using the reconstructed bulk momentum at zero shift. This diagnostic six-row system has independent rows and Poisson rank four at each mesh. Project the completed collar source, including its displacement contributions, onto the primary null Hamiltonian directions. The projection in orthonormal primary null coordinates has norm 19.53, 7.38 and 13.71. Any preservation equations for this diagnostic must therefore include source terms. These are null directions of a primary bracket matrix. The zero-shift bare flux diagnostic does not include the independent-face dressed flux and embedding-dependent charge equations, so its rank and source projections do not fix the full secondary matrix or flat-endpoint response. [Corner and primary-bracket calculation](../../experiments/einstein_shared_multiplier_traces.py)

### Dressed primary constraints on the lapse chart

🟢 [Done] At collar half-width $1/8$, combine the existing time and boost corrections to the radial and tangential fluxes with the two linear shift rows and the oriented time, tangential and area charges. Lift independent time, tangential position and boost pairs on both faces. Reconstruct the bulk momentum on the lapse chart and add $(6T-2\eta,-T+\eta)/16$ to the two flux traces. The tangential charge uses the dressed tangential flux. Impose the two flux jumps, the energy jump, relative tangential identification and relative boost. Use either the average-frame or inner-frame condition for the common coordinates.

For 2, 4 and 8 cells per face, both sections give 15 independent rows with primary Poisson rank 10. Compute the affine source term $U^TCJd$ from the null basis $U$ of $CJC^T$, including the two collar-anchor contributions. As a map from the scalar source amplitude it has rank one at each cutoff, so at least one null combination is sourced. The preservation equation takes the form $U^TCJH z=jU^TCJd$. The kinetic reconstruction here uses the zero-shift representative and the previously calibrated frame and flux corrections. It supplies the primary matrix and its affine source term on this chart. It leaves the complete moving-boundary Hamiltonian, shifted flux evaluation and the Hamiltonian part of the secondary matrix open. [Dressed primary matrix](../../experiments/einstein_shared_multiplier_traces.py)

### Primary rank with the shared shift retained

🟢 [Done] At collar half-width $1/8$, reconstruct the metric velocity at nonzero shared shift by $\dot q=V(V^TKV)^{-1}(p-V^TB\beta)$ on the lapse chart. Subtract the bulk Lie gradient of that same shift before reconstructing the bare ADM momentum. Propagate its shift dependence into both dressed flux rows and the tangential frame charge. Retain both shifts as coordinates with zero conjugate momenta. If $C(z,\beta)=C_z z+C_\beta\beta$, the primary bracket gains off-diagonal blocks $C_\beta$ and $-C_\beta^T$.

In both frame sections and all three meshes (2, 4 and 8 cells per face), the restriction of $C_\beta$ to the old five-dimensional bracket kernel has rank one. One old null direction pairs with a shift momentum. The extended matrix has 18 displayed rows, 17 independent rows and bracket rank 12. Its six null vectors include one row relation, leaving five independent null directions. In the 16-row zero-shift matrix there is also one row relation. The rank-one coupling removes one of its five independent null directions by pairing it with a shift momentum, and a remaining null direction appears in the enlarged system. These counts precede the endpoint kernel.

The complete collar source projected on the surviving extended primary null space is below $8\times10^{-13}$ in the tested row coordinates. Thus the nonzero affine term seen at zero shift is removed from the surviving null preservation equations in this block. This statement uses the reconstructed momentum and previously calibrated frame charges. It leaves the Hamiltonian part of the preservation equations and any further stages of the constraint algorithm open. [Nonzero-shift primary matrix](../../experiments/einstein_shared_multiplier_traces.py)

### Preservation with the moving-boundary potential

🟢 [Done] At collar half-width $1/8$, add the quadratic moving-tube potential and the spatial metric cross term to the lapse-chart Hamiltonian. At unit radius the spatial trace row is $4c+c'+6d+6b$ in the radial, mixed and angular tensor convention of the assembly. Use the oriented corner charges in the primary rows, keep the shared shifts and their primary momenta, and remove the redundant primary row by singular-value decomposition. For an independent primary matrix $C$, form $U^TCJH$ and $jU^TCJd$ with $U$ spanning the kernel of $CJC^T$. At 2, 4 and 8 cells in both frame sections, all five preservation rows are independent modulo the primaries. Their affine source norm is below $1.6\times10^{-12}$ in the reported normalization. The 22-row primary-plus-secondary bracket has rank 18. A further null-space consistency projection of the same Hamiltonian has rank two. The remaining singular bracket prevents taking a full Dirac determinant at this stage.

The common displacement holding the boost momenta fixed has a primary defect. Lifting it by the accompanying changes of signed area momenta gives a primary defect below $1.3\times10^{-16}$ and a secondary defect below $1.8\times10^{-12}$ in both frame sections. It is therefore tangent to the tested constraint surface after the charge lift. This tangent check leaves its status in the full endpoint Hessian unresolved. [Preservation and common-displacement lift](../../experiments/einstein_shared_multiplier_traces.py)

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

At higher stages the chains fail the affine compatibility tolerance, and the ranks near the failure depend on the section. The algorithm stops before a closed reduction. These late-stage results require a conditioning and covariance audit of the combined Hamiltonian and gauge rows. They do not determine which surviving multiplier flows are genuine gauge generators, an endpoint Fresnel determinant, or a gauge-independent susceptibility. [Primary-multiplier chain](../../experiments/einstein_shared_multiplier_traces.py)

### Frame transport and the singular kinetic block

🟢 [Done] At half-width $1/8$, map the average-frame section to the inner-frame section by a common translation of both frame positions and the compensating signed tangential momentum changes. The map transports the primary row space and its restricted symplectic form. The Hamiltonian and source are invariant under this map in the tested chart. With the former unrestricted inverse of the lapse-restricted kinetic matrix, the first preservation stage already fails transport. The largest row defects are 0.921, 0.945 and 0.959 at 2, 4 and 8 cells, concentrated in normalized inner-frame rows 22, 22 and 21.

The kinetic restriction has a single numerical null direction with smallest singular value between $8.1\times10^{-18}$ and $1.8\times10^{-17}$ and negligible shift overlap. Its unrestricted inverse amplifies errors and gives Hamiltonian norms of order $10^{17}$. Replace that inverse by the inverse on the range and impose the null projection of the momentum as an explicit primary constraint. This supersedes the previous chain that used the near-singular inverse.

| Cells per side | Stage-one transport defect | Stage-two transport defect | Stage-three transport defect | Largest offending inner row at stage three |
|---:|---:|---:|---:|---:|
| 2 | $6.47\times10^{-14}$ | $3.46\times10^{-8}$ | 0.03789 | 24 |
| 4 | $1.10\times10^{-13}$ | $5.24\times10^{-9}$ | 0.00649 | 24 |
| 8 | $8.23\times10^{-14}$ | $1.05\times10^{-12}$ | $2.67\times10^{-5}$ | 24 |

The row number refers to the orthonormal basis of that run. Stage three is the first detected violation above $10^{-7}$ after the repair. Its affine terms also differ, and late chain ranks remain sensitive to section and cutoff. The calculation stops short of a closed common constraint surface. [Frame transport audit](../../experiments/einstein_shared_multiplier_traces.py)

### Primary multiplier transport and rank sensitivity

🟢 [Done] Keep the collar half-width $1/8$. In each common-frame section take the primary Hamiltonian flows that are tangent to its primary constraint surface. Transport the average-frame flows by the common-frame map, including the induced tangential charge shift. At 2, 4 and 8 cells per side there are five such flows and their relative leakage outside the inner-frame span is below $6.5\times10^{-14}$. The Hamiltonian and source also pass the direct pullback check.

Run the preservation chain with absolute SVD thresholds $10^{-8}$, $10^{-7}$ and $10^{-6}$ for the multiplier and new-row ranks. With $10^{-8}$ the third-stage residuals include small singular values around $10^{-6}$ and below. At $10^{-6}$ the largest residual singular values at that stage are 7.37, 24.56 and 97.81, followed by values below $10^{-9}$. This is a change in admissible multiplier combinations at earlier stages and changes the projected preservation equations. It is not equivalent to truncating the final third-stage residual alone.

| Cells per side | Stage-three transport defect at $10^{-8}$ | Stage-three transport defect at $10^{-6}$ |
|---:|---:|---:|
| 2 | 0.03789 | $2.96\times10^{-10}$ |
| 4 | 0.00649 | $1.84\times10^{-10}$ |
| 8 | $2.67\times10^{-5}$ | $1.07\times10^{-11}$ |

At $10^{-6}$ both sections have 25 rows by stage three on every mesh. The first transport violation above $10^{-7}$ moves to stage four. Continuing up to stage eleven does not establish common closure. These results identify numerical rank sensitivity of the stage-three discrepancy while leaving the correct structural ranks at later stages open. [Multiplier flow and rank sweep](../../experiments/einstein_shared_multiplier_traces.py)

### Common-chart fourth-stage elimination

🟢 [Done] Use the average-section third-stage null basis as a common state coordinate, and apply the explicit frame transport before evaluating the inner-section elimination. Orthonormalize the accumulated row space before eliminating primary multipliers. Repeat after multiplying each constraint row by factors spanning $10^{-2}$ to $10^2$. The residual singular spectra agree to the checked tolerance. At the $10^{-6}$ multiplier threshold there is one resolved fourth-stage row on this shared tangent at each of 2, 4 and 8 cells per side. Its singular value in the average section is $2.75\times10^{-4}$, $2.70\times10^{-3}$ and $1.34\times10^{-3}$, respectively. The normalized residual rows in the two sections differ by at most $1.7\times10^{-8}$ up to overall sign. The next residual singular value is below $5\times10^{-9}$. The multiplier spectrum still contains a small nonzero singular value between $1.55\times10^{-8}$ and $8.90\times10^{-8}$. Row normalization does not settle the structural classification of that multiplier direction.

Remove the three common-frame gauge rows from the primary matrix and run the same consistency calculation before imposing any common-frame condition. Through stage four the unfixed independent row counts are $(16,20,23,24,25)$ at two and four cells and $(16,20,23,25,27)$ at eight cells. Fix the frame afterward and compare the homogeneous tangent spaces in both directions. The resulting ranks are 28, 28 and 30, and the difference from the gauge-first spaces remains resolved. This disagreement shows that the two orders of the present numerical reduction have not been reconciled. The source collar has half-width $1/8$ throughout. [Common-coordinate and unfixed checks](../../experiments/einstein_shared_multiplier_traces.py)

### Preserving the common-frame section with unfixed multipliers

🟢 [Done] At collar half-width $1/8$, start with the unfixed independent primary matrix $C_0$. Write the multiplier vector as a particular solution plus $U\alpha$, where $U$ spans the kernel of $C_0JC_0^T$. For a common-frame section $Gz=0$ and the drift $w$ before the free multiplier is chosen, solve $GJC_0^TU\alpha=-Gw$. Check the minimum-norm solution and verify that it preserves the primary rows. The three gauge equations have rank three in both sections at 2, 4 and 8 cells per side. The smallest singular values are 0.5174, 0.4870 and 0.4315, respectively.

Run the joint preservation chain with the gauge equations included as restrictions on the state and with multiplier flow from $C_0$ only. Both gauges add four, three, two and two rows through stage four. At the 8-cell cutoff the stage-four matrix has a weak singular direction near $2.015\times10^{-7}$ with unit Hamiltonian flow norm. Its direct gauge variation is at most $3.24\times10^{-9}$ in both sections. This direction is nearly tangent to the common-frame section and makes a weak contribution to the accumulated constraint preservation. The well-conditioned rank-three gauge fixing does not classify it as a gauge generator. Its structural classification remains open.

The chain still adds rows at stage eight. At that stage the 2-cell section counts are 40 and 41, while the 4- and 8-cell counts are 38 in both sections. None of these counts establishes a closed common constraint surface. [Preserved-section chain](../../experiments/einstein_shared_multiplier_traces.py)

### Multiprecision audit of the weak fourth-stage multiplier

🟢 [Done] At collar half-width $1/8$, retain the unfixed primary multiplier space and enforce the two common-frame sections as preservation equations. At eight cells per side recompute the fourth-stage multiplier product and thin SVD at 65 decimal digits. The input chart and accumulated third-stage rows are still assembled in double precision. The weak singular value is $2.01478921\times10^{-7}$ in the average section and $2.01478923\times10^{-7}$ in the inner section. Their unit multiplier flows differ by $2.69\times10^{-7}$ up to sign after explicit transport into the same frame coordinates.

Project the Hamiltonian tangency equation onto the left singular vector of that pivot. In both sections, the norm of its coefficient on the stage-three tangent is 4.9574 and the norm of its affine sine/cosine forcing is 0.19331. Its gauge variation is below $3.24\times10^{-9}$. In this assembled system retaining the pivot therefore fixes a multiplier with a nontrivial preservation equation. Dropping the pivot transfers that equation to the state as a compatibility condition. Its small gauge variation alone gives no evidence that the direction is pure gauge. The fixed-input multiprecision check does not certify the upstream structural rank.

Retain this pivot at stage four while keeping the preceding thresholds and new-row tolerance unchanged. Both sections fix 14 multiplier combinations and add two fourth-stage rows. By stage eight the resulting row counts are 38 and 39, so this local repair does not close a common chain. The flat endpoint null mode, Dirac factor and Lorentzian response remain open. [Multiprecision and pivot checks](../../experiments/einstein_shared_multiplier_traces.py)

### Upstream accumulation test of the stage-eight row count

🟢 [Done] Keep the collar half-width $1/8$. Add compensated summation at quadrature assembly for the DeWitt kinetic matrix, spatial quadratic form, lapse and shift rows, trace gauge and collar load. Keep the same mesh, whitening, quadrature nodes and rank thresholds. Compare the ordinary and compensated runs at eight cells per side, retaining the weak multiplier at stage four and transporting the two frame sections into the same chart. The fourth-stage multiprecision SVD is applied to the matrices from each run.

| Assembly | Average-frame weak singular value | Inner-frame weak singular value | Stage-eight rows, average / inner |
|---|---:|---:|---:|
| Ordinary accumulation | $2.01478921\times10^{-7}$ | $2.01478923\times10^{-7}$ | 38 / 39 |
| Compensated accumulation | $2.01478908\times10^{-7}$ | $2.01478909\times10^{-7}$ | 38 / 38 |

The compensated bracket ranks are 34 and 34 at stage eight. The count difference is sensitive to upstream floating-point accumulation. Even in the equal-count run, the stage-seven transported homogeneous defect is $3.56\times10^{-7}$ and the affine defect is $1.89\times10^{-6}$. New rows still enter at stage eight. Equality of these counts leaves closure and common constraint transport unresolved.

The compensated run improves accumulation of double-precision summands. Spline evaluation, Gram whitening, individual quadrature products and the affine chain still use double precision. The 65-digit audit covers the small fourth-stage multiplier product and SVD. The experiment identifies a rounding-sensitive count but does not establish whether the remaining transport defect is a model inconsistency. Reproduce with `python3 -B experiments/einstein_shared_multiplier_traces.py --cells 8` and with `--compensated` added. [Assembly](../../experiments/einstein_matched_mesh_sewing.py) · [Chain comparison](../../experiments/einstein_shared_multiplier_traces.py)

### Multiprecision Gram assembly and affine propagation

🟢 [Done] Keep collar half-width $1/8$ and use multiprecision Cox–de Boor evaluation, Gauss–Legendre integration and Cholesky factorization for the radial tensor Gram matrix. At eight cells per face the 65-digit relative Gram factorization defects are $1.15\times10^{-66}$ and $7.62\times10^{-67}$. Use the resulting factors to whiten the face assembly. Round each factor to double on entry to the existing ADM matrix assembly. The physical action, boundary trace maps and primary basis still contain double-precision inputs. The Gram defect measures the factorization arithmetic.

Hold the rank thresholds fixed and propagate the affine preservation system at 45 and 65 decimal digits. Use multiprecision Gram eigensystems for the rectangular multiplier and residual row maps, with the original singular-value cutoffs applied to the squared spectra. Keep the source and its derivative in the same sine/cosine representation. Round only the saved histories for the frame-transport diagnostic. [Spline and preservation arithmetic](../../experiments/einstein_multiplier_precision.py)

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

🟢 [Done] At fixed collar half-width $1/8$, build the $C^2$ lapse and $C^1$ shift spline knot and jet maps in multiprecision. Project the seam jet rows into the outer-wall kernel and invert their two-by-two Gram matrices to obtain the unit jets. Check the wall clamps and the unit jet values. Evaluate both derivative orders for the lapse Hessian by differentiated spline recursion and the first derivative for the shift Lie gradient. Integrate the four lifted rows against the bare Cartesian tensors, and whiten the pairings with the same multiprecision Cholesky factor as the kinetic matrix. Independently assemble the four oriented Green charge rows from the one-sided metric and momentum traces. These rows and their quadrature products remain in multiprecision in this diagnostic. [Smearing and charge assembly](../../experiments/einstein_multiplier_precision.py)

At eight cells per side the minimum squared seam singular values in the wall kernel are 0.374060980977037 for the lapse and 0.0588378317107599 for the shift. The unit jet and wall defects are at arithmetic precision. This audit evaluates the four released directions. It leaves the full proper smearing spaces, their coupled primary reduction, and the kinetic inverse on its range to be wired into the affine chain. There is no new stage-seven estimate from these multiprecision rows.

### Complete lapse projector and kinetic range inverse

🟢 [Done] Retain half-width $1/8$ for the curvature collar. Extend the two unit lapse jets by an orthonormal basis of the quartic smearing kernel with value and derivative zero at the seam and the wall. Assemble all common lapse Hessian pairings in multiprecision, add the moving-face terms to the first two rows, and use a multiprecision QR factorization to construct their configuration kernel. Project the two-face kinetic form with its embedding velocity cross terms onto that kernel. Keep eigenvalues with absolute magnitude above $10^{-12}$ times the largest absolute eigenvalue and invert only that range.

At two radial cells per side there are nine independent lapse rows and the restricted kinetic block is 65-dimensional with nullity eight at both 45 and 65 digits. Its range inverse has Frobenius norm 2236.199150712774669 at both precisions. The norm of $KK^+-P_{\rm range}$ decreases from $4.31\times10^{-43}$ to $9.96\times10^{-63}$. The kernel basis satisfies the lapse rows to substantially smaller error. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --full-lapse`. [Full lapse and range calculation](../../experiments/einstein_multiplier_precision.py)

The new kernel uses all common lapse tests and changes the number of kinetic null directions relative to the earlier unit-jet-only chart. This inverse is currently checked in isolation. It has yet to be used to reconstruct the full primary matrices with both shift, frame and boundary-flux sectors. No stage-seven transport comparison with these inputs is available.

### Full lapse kinetic null momenta in both frame sections

🟢 [Done] At fixed collar half-width $1/8$, carry the eight null eigenvectors of the two-cell complete lapse kinetic form into the phase space as eight primary momentum rows. Use the common radial and tangential unit-jet shifts. Reconstruct the bulk momentum before shift elimination, and impose the dressed flux differences, time and tangential charge definitions, the area–boost charges, frame identifications and shift momenta. The two shift quadratic terms vanish to arithmetic precision. With primary singular-value threshold $10^{-10}$, both frame sections have 26 independent rows and Poisson rank 14 at 45 and 65 digits. The 12 bracket nulls are primary directions awaiting preservation or gauge classification.

Verify the primary frame map by combining the common translation with the opposite tangential charge adjustments. Evaluate its leakage into the inner primary rows on the orthogonal projector onto the average primary tangent. All operations here retain multiprecision. The rows use the complete lapse tests and the two shared shift jets. The proper shift constraints, multiprecision spatial Hamiltonian and full collar source still need to be connected to this chart for the preservation chain. This primary result leaves the stage-seven affine transport and the flat-endpoint response open. [Primary assembly](../../experiments/einstein_multiplier_precision.py)

### Multiprecision spatial action and sourced first preservation

🟢 [Done] Integrate the ADM spatial quadratic form in the same one-sided tensor spline basis as the kinetic matrix, and transform it using the multiprecision Gram factor. Add the oriented moving-tube potential and its spatial metric cross term in the embedding chart. Compute the fixed proper-distance collar source by integrating the radial primitive on each crossed element and splitting the collar at the marked sphere. Keep the collar half-width $1/8$ and include the two embedding displacements in the source. Their coefficients sum to 8.15255251153272 in the regulated units.

Project the resulting Hamiltonian and source preservation terms along the null directions of the existing full-lapse primary matrix. The calculation retains the two unit-jet shifts and the eight kinetic null momentum rows. At two cells per side, the homogeneous rank is three at threshold $10^{-6}$ and the affine source norm is 0.829560380673 in both frames at both 45 and 65 digits. The additional proper shift smearing rows have yet to be incorporated in the dynamical chart. Thus this is a first-preservation calculation for the unit-jet shift model, prior to transport of the complete chain. [Spatial and collar assembly](../../experiments/einstein_multiplier_precision.py)

### Complete shift tests and unfixed multiplier propagation

🟢 [Done] Keep the source half-width $1/8$. Extend the two unit-jet shift lifts by both Cartesian shift families with coefficient functions in the common seam and outer-wall value kernel. Integrate these rows with the multiprecision spline quadrature and Gram factor. Give each shift slot a primary zero momentum and use the full gradient map to reconstruct face momenta in the flux and charge conditions. The configuration lapse kernel and eight kinetic null momentum directions are unchanged by adding the shift slots at the two-cell cutoff.

For each common-frame section use its gauge rows as restrictions on the histories and retain multiplier flow from the unfixed primary rows alone. Propagate the affine equations in multiprecision with fixed rank thresholds, including the previous $10^{-8}$ fourth-stage multiplier threshold and $10^{-6}$ for the other multiplier and new-row decisions. Use the same common translation and tangential charge compensation when comparing the two sections. [Full shift and affine assembly](../../experiments/einstein_multiplier_precision.py)

At two radial cells per side, both sections have 66 independent primary rows and bracket rank 14. The map from free primary multiplier directions to the gauge conditions has rank three in both sections. The primary transport defect decreases from $3.30\times10^{-44}$ at 45 digits to $5.05\times10^{-64}$ at 65 digits. By contrast, the stage-seven transport defect is $7.96931\times10^{-5}$ for the homogeneous rows and $7.40548\times10^{-4}$ for the affine source at both precisions to the displayed accuracy. Both sections have 82 rows at stage seven and add two more at stage eight. The precision test shows a persistent disagreement with the prescribed rank thresholds despite common row counts. This leaves rank truncation and the higher-stage constraint prescription to be investigated.

Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --full-lapse`.

### Pullback of the multiplier equations before rank selection

🟢 [Done] At half-width $1/8$, extend the average-to-inner section map to an invertible shear of the full regulated space. The extension uses half of the relative frame coordinates and agrees with the previous map on the average section. Pull back the inner constraint rows, Hamiltonian drift, source drift and primary multiplier flows before applying the singular-value thresholds. Orthonormalize multiplier directions in the same Euclidean metric after pullback. At two cells per side and 45 digits the pulled-back full primary multiplier span has leakage 0.31664695 outside the average-section unfixed primary flow span. The full off-section multiplier distributions differ, even though the primary surface and its restricted symplectic form pass transport. This leakage depends on the chosen off-section extension and does not itself identify a physical mismatch. [Common-chart propagation](../../experiments/einstein_multiplier_precision.py)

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

The homogeneous transport defect at stage twelve is $1.23426\times10^{-10}$. These matching rank counts and small transport defects do not constitute closure because new rows still enter. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 12`. [Primary-normal and later-stage audit](../../experiments/einstein_multiplier_precision.py)

### Preservation through stage twenty

🟢 [Done] Keep the collar half-width $1/8$, two radial cells per face, 45-digit arithmetic and the same common chart and rank thresholds. Through stage twenty both sections still add two independent rows per stage, and the number of fixed multiplier combinations stays at 16. The affine consistency stop is not triggered in this window.

| Stage | Independent rows in each section | Homogeneous transport defect | Affine transport defect |
|---:|---:|---:|---:|
| 12 | 92 | $1.23426\times10^{-10}$ | $5.70353\times10^{-10}$ |
| 13 | 94 | $2.68685\times10^{-10}$ | $1.84414\times10^{-9}$ |
| 16 | 100 | $2.79496\times10^{-10}$ | $2.00230\times10^{-9}$ |
| 20 | 108 | $2.52102\times10^{-10}$ | $5.11005\times10^{-9}$ |

The last added pair still passes the prescribed independence criterion, so no closure stage is identified. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 20`. [Preservation chain](../../experiments/einstein_multiplier_precision.py)

### Preservation after stage twenty

🟢 [Done] Keep the collar half-width $1/8$, two cells per face, 45-digit arithmetic, common chart and the same rank thresholds. Cache the Hamiltonian, source and multiplier products of the accumulated rows, evaluating those products only for each newly added pair. Use the multiplier-coordinate Gram matrix to reconstruct the resolved left singular directions and project their complement from the preservation conditions. Compute the independence and affine checks after subtracting the accumulated constraint rows and their source terms. [Incremental products and residual checks](../../experiments/einstein_multiplier_precision.py)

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

At stages 37 and 38 both gauges add two independent rows, reaching 144 rows. Stage 39 leaves no homogeneous residual singular value above $10^{-6}$. The source compatibility defects are $7.91282\times10^8$ and $7.93346\times10^8$, respectively, in the normalized residual equations. Both runs stop on affine incompatibility. Exhaustion of homogeneous rows does not establish closure for this source prescription. At stage 38 the homogeneous transport defect is $2.27\times10^{-16}$ and the affine defect is approximately 3.01704. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 42`. [Rowwise source audit](../../experiments/einstein_multiplier_precision.py)

### Affine compatibility before normalization

🟢 [Done] Keep the half-width $1/8$, two radial cells per face, common coordinates, 45-digit arithmetic and the same singular-value thresholds. Let $R$ denote the residual operator after eliminating primary multiplier directions and subtracting the accumulated constraint rows. Let $f$ be the corresponding sine/cosine source matrix after subtracting the source already implied by those rows. Record $\|R\|_F$, each of the two source norms entering that subtraction, $\|f\|_F$, the retained singular values and the projections of $f$ onto their left singular vectors. Each new normalized row divides its projected source by the corresponding singular value. The previous stages retain their orthonormal row coordinates.

| Stage | Average-frame retained singular values | Inverse gains |
|---:|---:|---:|
| 35 | $(0.06236,2.09984)$ | $(16.04,0.476)$ |
| 36 | $(0.03842,0.47859)$ | $(26.03,2.089)$ |
| 37 | $(0.05081,1.43486)$ | $(19.68,0.697)$ |
| 38 | $(0.06615,1.10520)$ | $(15.12,0.905)$ |

The inner-frame gains agree at the shown scale. Convert the transported error of a normalized inner row back to the current preservation equation by multiplying it by its inner singular value. For the dominant second row at stage 36 the error before normalization is $2.29\times10^{-3}$, which becomes $4.79\times10^{-3}$. For the dominant first row at stage 37 it is $1.68\times10^{-2}$, which becomes 0.3314. For the dominant second row at stage 38 the error is 3.334 before normalization and 3.017 afterward. The large late error therefore also enters the source before the current row normalization.

At stage 39 the residual operator Frobenius norm is $1.76288\times10^{-15}$ in both sections, and no singular value is retained. The source defects before any new singular-value division are $7.91282\times10^8$ and $7.93346\times10^8$. Dividing each residual by the sum of the two subtracted source norms gives 0.58196 and 0.58209. The stage-39 incompatibility is resolved on the scale of its own right-hand-side terms. This audit uses the prior accumulated orthonormal rows and the specified rank cutoffs. It establishes incompatibility of that finite, thresholded source problem. It leaves open whether a different source with the required gauge and boundary variations, or a structurally different reduction of the same action, restores compatibility. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 39`. [Pre-normalization diagnostics](../../experiments/einstein_multiplier_precision.py)
