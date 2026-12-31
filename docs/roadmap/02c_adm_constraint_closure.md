# ADM constraint closure and physical scale

[Roadmap index](../../roadmap.md)

### Homogeneous closure and compatibility of the collar source

🟢 [Done] At the same collar half-width $1/8$, two-cell mesh, common chart, 45-digit arithmetic and fixed rank thresholds, calculate the constraint ranks and stopping stage from the homogeneous operators alone. In a separate affine column calculation, replay every left projection, previous-row subtraction and retained singular-value rescaling on the sine and cosine coefficients. These source columns enter neither the rank tests nor the homogeneous stop.

For a stage with row matrix $C$, write $Cz=j b(t)$, $\dot z=Az-jd(t)+F\lambda$, and let $Q$ project off the resolved range of $CF$. Differentiating the constraints gives $QCAz=jQ(Cd+\dot b)$. Subtract the accumulated constraints to obtain
$$R=QCA(I-C^TC),\qquad f=Q(Cd+\dot b)-QCA C^Tb.$$
Here $C$ has orthonormal rows. Once no additional homogeneous singular value is retained, compatibility requires the unresolved coefficient $f$ to vanish within tolerance. For the prescribed sine source and its generated cosine terms, this means both coefficient columns must vanish. This derives a necessary source condition from the closed homogeneous chain. [Homogeneous and source audit](../../experiments/einstein_multiplier_precision.py)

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

These are norms of compatibility-map columns and of their vector sum. The smallest unscaled compatibility singular value is approximately 0.55872 in each section. Each terminal map has full column rank. Therefore no nonzero linear combination of these three fixed-profile components satisfies even the terminal condition of either section. In particular the geometric ray, which passes the spatial shift Ward check, fails Hamiltonian preservation. The test leaves other collar shapes, source time profiles and covariant boundary completions open. Reproduce with `python3 -B experiments/einstein_multiplier_precision.py --cells 2 --digits 45 --full-lapse --common-chart --max-stage 39 --homogeneous-audit --split-source`. [Compatibility columns and Ward test](../../experiments/einstein_multiplier_precision.py)

### Radial profiles with complete first-order embedding variation

🟢 [Done] Keep two radial cells per side, 45 digits, the common chart, and all preservation rank thresholds. For $x=8(r-1)$ use the four profiles $(1-x^2)P_k(x)$ on $|x|\leq1$, for $k=0,1,2,3$, and zero outside. For each, jointly assemble the local angular curvature term, the radial primitive for fixed proper distance and the normal embedding displacement. The zeroth profile reproduces the original source. All four pass the spatial shift Ward check on both faces with residual below $5.0\times10^{-44}$.

On the static flat reference the first-order ADM lapse deformation of the spatial metric is $2N K_{ij}=0$. Displacing the time of the cut leaves the static reference geometry invariant. A boost of the normal frame leaves its induced metric invariant. The reference-subtracted curvature couples linearly to the metric perturbation and radial embedding, so a change of the external temporal envelope under an infinitesimal time displacement multiplies a first-order perturbation and enters at second order. Consequently the independent time and boost displacements supply no further linear source coefficients in this reference problem. Check their directional derivatives and the Poisson brackets with the time and area frame-charge rows directly in the regulated chart. All vanish. These are first-order frame Ward tests, while Hamiltonian preservation imposes the terminal affine compatibility map. [Profile and frame variation calculation](../../experiments/einstein_multiplier_precision.py)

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

🟢 [Done] Add an independent exact continuum control in [einstein_adm_radiative_control.py](../../experiments/einstein_adm_radiative_control.py). Reconstruct the strong momentum tensor from $P_\Psi=\Psi=r^3(1-r^2)^3$ in the ball with zero shell data. Its two divergence constraints and its normal and tangential momentum fluxes vanish at the appropriate bulk and seam locations. The momentum reconstruction returns the prescribed $P_\Psi$. In units with $\dot\gamma_{ij}=2(\pi_{ij}-\delta_{ij}\operatorname{tr}\pi/2)$, the master velocity is $\dot\Psi=P_\Psi/6$. The linear Einstein tensor gives $\dot P_\Psi=6(\Psi''-6\Psi/r^2)$ on the open ball. This checks the local source-free vector field on the independent configuration and momentum data.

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

### Independent compact master displacement and momentum

Use the smooth quadrupole displacement supported on \([1/4,3/4]\), with independent initial velocity \(v=(4r-2)\Psi\). The reference time derivatives follow the flat master equation \(\dot\Psi=v\) and \(\dot P=(3/8)(\Psi''-6\Psi/r^2)\) in the production normalization \(P=3v/8\). The wall, seam, and half-width \(1/8\) collar remain fixed. Finite propagation makes the continuum seam data vanish for \(|t|<1/4\).

Sample \(\Psi\) at the same weighted physical radii on each mesh. Measure the momentum with independent weak moments. For each function \(\phi\) that vanishes with its first derivative at the side endpoints, the reconstruction \(k_\phi=\phi'+3\phi/r\) and \(h_\phi=r\phi''+\phi'-3\phi/r\) gives

$$
\int \phi P\,dr = \int r^2\bigl(h_\phi\pi_{rr}+2k_\phi\pi_{\rm tr}\bigr)\,dr.
$$

This is the distributional master momentum. Integrating against the reconstructed metric test includes derivative jumps of the piecewise tensor momentum at the knots. Use eight polynomial tests per side, orthonormalized in the radial measure \(dr\), and evaluate their targets directly on the continuum packet. The predicted canonical pairing of displacement-only and momentum-only data is \((4/5)\int\Psi P\,dr\) in the production angular Gram convention.

At each selected stage with constraint rows \(C\), fit the two initial data independently on \(Cz=0\). Compute the primary multiplier image \(CB\) for the free ADM drift \(A\) and multiplier flow \(B\). Resolve the obstruction to \(C(Az+B\lambda)=0\), and minimize the velocity residual over the remaining multiplier flows. Then vary the state and velocity jointly on both constraints, with displacement and momentum residuals weighted by the corresponding continuum norms. The fit reports independent errors for \(\Psi,P,\dot\Psi,\dot P\), time tangency, changes to the original projected states, and their canonical pairing. The homogeneous equations use zero source even when the archive also records a source compatibility diagnostic.

For a bounded comparison, first eliminate the observable image of the free multipliers. Project each reference state onto the tangent admitting a constraint-preserving derivative. Solve the resulting constrained least-squares problem with the distance to each original projected reference bounded by its norm in the common canonical chart. This radius is a diagnostic scale. It keeps a fit with large corrections in weakly measured directions from being treated as a match of the reference state. Separately test the symplectic coupling of the kernel of the combined initial-data and velocity observation map. A nonzero coupling means that these observed data alone leave the pairing undetermined on the selected tangent.

The five-cell tensor mesh adds knots at \(1/2\) and \(3/2\) to the four-cell mesh with knots at \(5/6\) and \(7/6\). Earlier refinement split seam-adjacent cells outside the packet. The five-cell benchmark changes resolution inside the packet while keeping the same three-cell lapse and shift spaces.

At three and four cells, the primary-surface fits reproduce the weak momentum moments to about \(2\times10^{-11}\) and fit the sampled displacement to relative errors \(0.03503\) and \(0.01207\), respectively. The displacement-only perturbations still give multiplier-unresolved primary tangency norms \(2.76499\) and \(1.43036\). The signed contribution of the bulk spatial Hamiltonian along those obstructions is \(2.74568\) and \(1.42881\). At four cells the minimum-norm representation in the original ADM constraint rows assigns \(1.43027\) of the total to flux matching. The sign and size of an individual coefficient in this representation depend on the row basis. The reconstructed normal obstruction is invariant under equivalent primary row bases.

The five-cell average-frame fit lowers the displacement error only to \(0.01205\), while the tangency norm increases to \(1.71366\). The signed bulk spatial contribution is \(1.71192\) and the minimum-norm flux-matching attribution is \(1.71358\). The stage 0 joint fit uses relative state corrections \(0.309\) and \(0.694\). It approaches the measured jets, with relative velocity errors \(0.02516\) and \(0.000366\), but its pairing is \(5.94489\times10^{-3}\) against the continuum value \(4.85596\times10^{-4}\). The finer mesh therefore leaves both a measurable preservation obstruction for the initial fit and an incompatible pairing for the joint fit.

The component audit of the five-cell primary fit gives inside-minus-outside flux derivatives of \(50.61868\) radially and \(17.98355\) tangentially for the displacement-only data in both frames, in the production flux units. The momentum-only derivatives are below \(1.7\times10^{-14}\). Multipliers left free by the primary solve change the flux jump by at most \(2.5\times10^{-15}\) in operator Frobenius norm per unit multiplier coordinate. The raw derivatives use the flux amplitudes, while the tangency results above use orthonormal constraint rows.

The five-cell average and inner histories share the exported drift, observations, and targets at double precision, and their constraint spans agree through stage 8 to a Frobenius defect below \(2.0\times10^{-15}\). The difference of the pulled-back symplectic forms restricted to the common tangent is below \(1.7\times10^{-15}\) at stages 0, 1, 6, and 8. The ambient Poisson matrices and full multiplier images differ outside the physical restriction. The separate 35-digit comparison at stages 0 and 1 reproduces the agreement of the constraint spans, with a row defect below \(2.1\times10^{-34}\).

On the four-cell multiprecision history, the bulk master sample rank first drops from 48 to 47 at stage 50. With the bounded joint fit, the relative \(\dot\Psi\) error rises from \(0.23020\) at stage 49 to \(0.37010\) at stage 50, while the initial \(P\) error rises from \(0.08665\) to \(0.12597\). The joint fit at stage 49 already restricts velocities to be tangent there, which imposes the retained stage 50 conditions on its initial state. Each bounded fit still admits unobserved directions with nonzero symplectic coupling.

In the five-cell inner-frame multiprecision history, the master sample rank is 60 at both stages 0 and 55. The four-cell rank has fallen to 45 by stage 55. Independent double-precision replays in the average frame reproduce the corresponding rank results at multiplier cutoffs \(10^{-8},10^{-9},10^{-10}\). At stage 55 the bounded \(\dot\Psi\) error falls from \(0.44822\) on four cells to \(0.05693\) on five cells. The five-cell pairing at this stage is \(-2.27453\times10^{-3}\), which has the opposite sign to the continuum pairing. The stage-55 runs reach their prescribed stage limit, so terminal closure remains open. The stage-50 loss depends on the tensor refinement with the same lapse and shift spaces.

The signed Poisson block action is implemented as a row permutation, and the common-frame transformation uses its rank-three shear. The archived three-cell average-frame drift, multiplier flow, Poisson matrix, and stage 0 and 1 rows are unchanged at exported precision when these algebraic optimizations are used.

To reproduce the five-cell inner-frame history, run the following command from the repository root. For the four-cell average-frame history, use `--cells 4 --nested-four --audit-frame average` in place of the corresponding mesh and frame options. The compact phase audit can replay a saved archive without assembling the spherical integrals again. Add `--replay-through 55` to compare the exported recurrence in double precision.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_multiplier_precision.py \
  --cells 5 --nested-five --test-cells 3 --rational-mesh --full-lapse --common-chart \
  --compact-master-control --homogeneous-audit --packet-observable bulk-master \
  --radial-profiles --profile-weights 1 0 0 0 --audit-frame inner \
  --uniform-multiplier-cutoff 1e-8 --exact-products --digits 35 --quadrature-order 24 \
  --max-stage 55 --save-homogeneous-history /tmp/qieg-compact-phase.npz
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_phase_audit.py \
  /tmp/qieg-compact-phase.npz --stages 0 1 8 49 50 55
```

### Weak spatial force and the compact seam

🟢 [Done] Derive the ADM spatial force on the independent compact Regge–Wheeler lift by varying the same bulk Einstein spatial quadratic form. With $K=\Psi'+3\Psi/r$, the resulting momentum amplitudes are

$$
\dot\pi_{\rm spatial}=\left(\frac{3\Psi}{8r^3},\ \frac{\Psi'}{16r^2},\
-\frac{3\Psi}{16r^3},\ \frac{r^2\Psi''+r\Psi'-3\Psi}{32r^3}\right).
$$

Subtract the independent strong momentum lift of $\dot P=3(\Psi''-6\Psi/r^2)/8$. The difference is the flat lapse momentum deformation $(\nabla_i\nabla_j-\gamma_{ij}\Delta)N$ with lapse amplitude $N=K/32$ multiplying the quadrupole. Both the lapse and the two continuum momentum traces vanish at the seam for a packet supported strictly in the inner ball. Check the identity for a symbolic master function. Assemble the exact packet's weak load against the production tensor tests and check it independently by integrating the displayed strong force. [Force derivation](../../experiments/einstein_compact_master_momentum.py) · [Weak load and initial-jet audit](../../experiments/einstein_compact_phase_audit.py)

Use the same primary rows and allowed multiplier solve in each gauge. Compare the seam trace of the discrete spatial drift, the exact weak load after its finite lift, and the independently projected master momentum derivative. Fit a second displacement lift on the same primary surface using both the relative initial-observation error and the relative weak-force error. The two terms have equal weight and the seam derivative never enters the fit. Retain the independently fitted momentum-only state and check both master velocity observables and the canonical pairing.

Add a compact spline control supported on $0\le r\le2/3$, with $\Psi=r^3(1-9r^2/4)^4$ and $v=r^3(1-9r^2/4)^3$ there. The metric, momentum, and their first time derivatives have tensor-chart amplitudes of degree at most four in $r^2$, with continuous zero extension at the cutoff. The cutoff is a common knot of the tested radial meshes. The canonical pairing is exactly $131072/10606611015$. This control separates representation error on the original bump from error in the bulk equations and finite boundary maps when the initial data already belong to the approximation space.

Independently apply the continuum DeWitt velocity map to the strong momentum lift of $P=3v/8$. Its difference from the Regge–Wheeler metric lift of $v$ is a spatial shift with production smearing functions $f=v/r$ and $g=-(rv'+3v)/(2r^3)$. For the spline control these are polynomials of degree at most four in $r^2$ with a $C^1$ zero extension at $2/3$. They obey the wall and seam traces of the original proper shift space. The symbolic identities therefore control both Hamilton equations before testing the finite inverse kinetic map and the boundary charge completion.

Assemble with 35 working digits and the same three-cell lapse and shift spaces throughout. The 24-node strong and weak load assemblies agree to at least $4.2\times10^{-11}$ in relative norm for the smooth packet. On the five-cell ball, an independent check in the unnormalized tensor chart reduces that discrepancy from $2.50\times10^{-11}$ to $3.56\times10^{-15}$ by halving the compact quadrature panels. The corresponding weak load changes by $3.81\times10^{-11}$. The three- and five-cell spline controls agree between the strong and weak assemblies to $1.9\times10^{-35}$.

The spatial force and its seam trace are separate comparisons. On the four-cell smooth packet the original displacement fit has bulk spatial flux derivatives $(17.57,17.52)$ in radial and tangential order, while lifting the continuum weak load gives $(-0.02163,-0.00163)$. The strong momentum jet begins with compact support, and the finite lift can still give it a seam tail. Matching the exact weak force reduces the total flux derivative substantially even with the original boundary and multiplier treatment.

| Tensor cells per face | Resolved radial derivative, observation fit to weak-force fit | Resolved tangential derivative, observation fit to weak-force fit | Relative $\dot P$ error, observation fit to weak-force fit |
| ---: | ---: | ---: | ---: |
| 3 | $53.53\ \to\ 1.205$ | $21.27\ \to\ 0.4776$ | $954.9\ \to\ 21.26$ |
| 4 | $42.24\ \to\ 0.1431$ | $15.01\ \to\ 0.05112$ | $367.6\ \to\ 1.195$ |
| 5 | $50.62\ \to\ 0.1527$ | $17.98\ \to\ 0.05441$ | $455.7\ \to\ 1.338$ |

The entries are in the average frame. The inner frame gives the same seam derivatives to the digits shown. The smooth packet's independent $\dot\Psi$ errors stay at $0.441$, $0.575$, and $0.661$ because the force fit retains the original momentum state. The new displacement errors are $0.0585$, $0.0275$, and $0.0269$. Its canonical pairings are $4.302\times10^{-4}$, $4.902\times10^{-4}$, and $5.282\times10^{-4}$, compared with the continuum $4.856\times10^{-4}$. The smooth packet therefore needs a compatible bulk lift even when the seam derivative itself is small.

On five cells the weak-force fit reaches a relative force error of $0.01589$ in the tensor norm, but the reduced $\dot P$ error is still $1.338$. The independently assembled weak load alone gives a $\dot P$ error of $0.01941$ before the multiplier solve and $0.05726$ after it. Charge completion alone leaves a relative primary defect of $0.003398$ on the smooth projected momentum. These differences identify the weak master-momentum observation and the compatible bulk momentum lift as two independent controls for future refinement.

For the exactly represented packet, complete the constraint rows using only the conjugate boundary charges of the independent momentum. Accept this lift when the primary residual relative to the original momentum falls below $10^{-10}$. On three cells the correction gives a residual below $1.8\times10^{-16}$ in both gauges. The canonical pairing agrees with the rational prediction within $1.4\times10^{-20}$ in absolute units. The relative master jet errors are below $7.7\times10^{-13}$ for $\dot\Psi$ and $9.4\times10^{-12}$ for $\dot P$. Using the unconstrained bulk-momentum correction in the observation fit instead gives a $\dot\Psi$ error of $1.40\times10^{-3}$. For the smooth packet, the coarse projected momentum still has a bulk constraint defect after charge completion. This distinguishes the momentum-lift error from a failure of the continuum kinetic law. The check concerns the first time derivatives and does not establish terminal preservation.

On five cells, charge-only completion again gives a relative primary residual below $1.2\times10^{-16}$ and recovers the pairing within $5.8\times10^{-20}$ in both gauges. The relative errors are below $3.4\times10^{-12}$ for $\dot\Psi$ and $1.5\times10^{-12}$ for $\dot P$. The resolved radial and tangential seam derivatives are below $3.7\times10^{-15}$ in magnitude. The original momentum fit retains a $1.71\times10^{-3}$ error in $\dot\Psi$ on this mesh.

For the three-cell run, use the command below. For the nested runs, replace `--cells 3` with `--cells 4 --nested-four --test-cells 3` or `--cells 5 --nested-five --test-cells 3`. Use `--compact-packet spline --max-stage 2` for the spline control. The archive includes the spatial drift and the independently assembled force for repeatable stage-zero comparisons.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_multiplier_precision.py \
  --cells 3 --rational-mesh --full-lapse --common-chart --compact-master-control \
  --homogeneous-audit --packet-observable bulk-master --radial-profiles \
  --profile-weights 1 0 0 0 --uniform-multiplier-cutoff 1e-8 --exact-products \
  --digits 35 --quadrature-order 24 --max-stage 1 \
  --save-homogeneous-history /tmp/qieg-seam-force.npz
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_phase_audit.py \
  /tmp/qieg-seam-force.npz --stages 0
```

### Constraint-compatible lift of the smooth master momentum

Fit the original smooth packet on the nested four- and five-cell tensor meshes with the three-cell lapse and shift spaces, the source-free ADM equations, and the half-width $1/8$ held fixed. Set $s=r^2$ and expand $P_h=r^3 f_h(s)$ in quartic $C^1$ splines. Drop the two endpoint modes at the common penultimate knot $r=5/6$ for a $C^1$ zero extension. In the compact representative $a+2b=0$, the two exact momentum constraints give the continuous tensor field

$$
(a,b,c,d)=\left(\frac{s f_h}{6},-\frac{s f_h}{12},
\frac{s(2s f_h'+7 f_h)}{12},\frac{s f_h}{12}\right).
$$

Here the prime is differentiation in $s$. The fields are piecewise within the quartic tensor chart and have vanishing flux in a neighborhood of the seam. Determine the momentum coefficients by the scalar $L^2(dr)$ projection of the independent continuum $P=3v/8$. Apply the same tensor Gram and lapse pullback as in the original calculation. Attempt primary completion using only boundary charges. Retain the weak-force displacement fit as one comparison. For a second comparison restrict the displacement to a compact $C^3$ quartic master spline, dropping the four endpoint modes, and minimize the same weak-force and initial-displacement objective in that subspace. A $C^3$ displacement also allows a continuous strong tensor reconstruction of the first momentum derivative. Neither fit uses the measured master time derivatives, the seam residual, or the canonical pairing as targets. [Spline construction](../../experiments/einstein_compact_master_momentum.py) · [Common-chart audit](../../experiments/einstein_compact_phase_audit.py)

The scalar $L^2$ projection satisfies the strong continuum equations. Its relative approximation errors are $0.1041$ and $0.09016$ on four and five cells, while the finite primary residuals after charge completion are $1.481\times10^{-5}$ and $1.138\times10^{-6}$ in both gauges. In an $L^2$-orthonormal spline basis with canonical image $U$, let $C$ be the stage-zero primary rows and $E$ the frame-charge directions. Restrict coefficients to the kernel of $(I-\Pi_{CE})CU$, where $\Pi_{CE}$ projects onto the charge-resolvable row image. Project the scalar target onto this kernel and then complete the charges. All bulk corrections remain in the original compact divergence-free spline space. Compare the resulting state with the independently fitted displacement and hold out both Hamiltonian time derivatives, the flux derivatives, and the canonical pairing.

Run both mesh configurations from the preceding section with `--strong-compact-lift --max-stage 1`. The new archive stores the canonical trial modes, the unconstrained scalar target, and the pullback of its bulk momentum. The projection and the strong tensor reconstruction change with the tensor mesh. The physical target, support cutoff, gauge prescription, multiplier cutoff, and test spaces are the same on the two meshes.

For an independent comparison on the fitted spline state, write $\Psi_h=r^3g_h(s)$ and calculate $\dot\Psi_h=8P_h/3$, $\dot P_h=3r^3(14g_h'+4s g_h'')/8$, and the pairing $\tfrac45\int\Psi_hP_h\,dr$. Evaluate the first derivative at the 80 inner master sample points and test the second against the eight orthonormalized inner momentum test functions. Both exterior targets vanish. Compare these to the ADM velocity obtained by resolving the determined part of the primary multipliers. The measured error against the original smooth packet includes approximation of the initial data as well as any finite Hamiltonian error.

The charge quotient has rank two on both meshes, out of nine and twelve momentum modes. The relative scalar momentum errors after imposing that quotient are $0.1122$ and $0.1030$. The completed momenta satisfy the primary rows to a relative residual below $4.2\times10^{-16}$ in both gauges. With the original weak-force displacement, the relative $\dot\Psi$ errors against the smooth target drop from $0.5754$ to $0.1115$ and from $0.6614$ to $0.1022$ after allowing the free primary multipliers. The displacement in this comparison still fails the first preservation conditions, with row norms $1.417\times10^{-3}$ and $9.093\times10^{-4}$.

With the compact displacement, the first added preservation rows have norm below $5.5\times10^{-18}$ for both configuration and momentum. The resolved radial and tangential seam flux derivatives are below $6.6\times10^{-14}$ in magnitude. The table compares the maximum errors across the two gauges. The pairing target for the original smooth packet is $4.8560\times10^{-4}$.

| Tensor cells per face | Relative $\dot P$ error against smooth packet | Relative $\dot P$ error on fitted spline | Relative $\dot\Psi$ error on fitted spline | Pairing of fitted spline | Absolute pairing difference from the spline integral |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | $0.8463$ | $7.35\times10^{-13}$ | $2.423\times10^{-3}$ | $2.4432344\times10^{-4}$ | $3.80\times10^{-19}$ |
| 5 | $0.7673$ | $1.02\times10^{-12}$ | $3.180\times10^{-3}$ | $2.7602280\times10^{-4}$ | $2.50\times10^{-18}$ |

The small same-state $\dot P$ and pairing differences identify the compact displacement approximation as the main source of their errors against the smooth packet on these meshes. The same-state $\dot\Psi$ error increases at this refinement. The two meshes and first preservation step provide no continuum or terminal-closure result.

The continuum shift that brings the kinetic metric velocity to the master representative has tangential smearing proportional to $s f_h$ and radial smearing proportional to $-(3f_h+s f_h')$. For a generic $C^1$ quartic $f_h$, the tangential smearing can have degree five and the radial smearing can be only $C^0$ at the added knots. The production proper shift space is $C^1$ quartic on the coarser knot sequence. These distinct ranges motivate checking the kinetic velocity with the exact shift and with its discrete representation while keeping the initial momentum and the seam traces fixed.

### Local displacement refinement and the range of the shift

Keep the curvature collar half-width at $1/8$ and recover the charge-completed momentum $P_h$ independently from each gauge archive. Validate the recovered scalar coefficients against the archived projection and the finite primary rows. Keep $P_h$ fixed during displacement refinement. Insert successively finer knot sets only inside the original smooth support $[1/4,3/4]$, using a $C^3$ quartic displacement basis and the same zero extension at $r=5/6$. Fit the displacement in $L^2(dr)$ using field values alone. On a separate, doubled Gaussian rule, evaluate the force from the unreduced ADM spatial quadratic form against the eight compact master test metrics. Check those weak moments against the analytic master acceleration and compute the strong $L^2$ acceleration error independently. [Local refinement control](../../experiments/einstein_compact_local_refinement.py)

| Panels across the packet | Relative $L^2$ error in $\dot P$ | Relative weak ADM error in $\dot P$ | Absolute pairing error at fixed $P_h$, five-cell momentum |
| ---: | ---: | ---: | ---: |
| 16 | $0.7318$ | $8.574\times10^{-3}$ | $1.775\times10^{-7}$ |
| 32 | $0.2136$ | $1.086\times10^{-3}$ | $1.807\times10^{-8}$ |
| 64 | $9.490\times10^{-3}$ | $3.646\times10^{-6}$ | $5.636\times10^{-11}$ |
| 128 | $2.386\times10^{-3}$ | $1.060\times10^{-7}$ | $1.516\times10^{-12}$ |
| 256 | $1.627\times10^{-4}$ | $2.19\times10^{-11}$ | $3.03\times10^{-16}$ |

The same refined displacement space is obtained from the four- and five-cell knots once both include the midpoint. Both gauges recover the same force and pairing at the digits shown. The projected ADM and master moments agree to $3.4\times10^{-14}$ in relative norm with quadrature orders 24 and 32. The fixed-momentum pairing limits are $0.000482431757$ and $0.000482813295$, with signed differences of $-3.164\times10^{-6}$ and $-2.783\times10^{-6}$ from the original smooth phase-space pairing. This remaining error comes from the fixed momentum. The refinements test the spatial form with compact constraint solutions in the inner domain and leave the original ADM time-link matrices in the preservation comparison.

For the kinetic check, fit the exact shift gradient in the positive tensor norm with weights $(1,12,2,12)r^2\,dr$ on both faces and impose zero seam and outer-wall shift values. With the original proper shift basis the best relative tensor residual is $0.7289$ and $0.7642$ for the four- and five-cell momenta in both gauges. A tangential degree-five $C^1$ basis and a radial quartic $C^0$ basis on the momentum knots represent the same gradients to below $2.1\times10^{-15}$. This is a trial-space calculation. The original resolved ADM kinetic response still has relative errors $0.002423$ and $0.003180$ on those same states.

In the enriched shift space the gradient of the radial smearing can jump by a finite amount at a momentum knot. The radial metric velocity of the master representative has the opposite jump, since their jump terms are $\pm(32/3)s^3[f_h'']$. On the five-cell momentum the largest jump is $52.88$ before adding the shift and below $1.8\times10^{-15}$ afterward. Use this pair when building the updated time-link bilinear form. The local action should act on the combined continuous metric velocity and preserve the proper shift seam and wall traces.

As a separate diagnostic, replay the original finite-chart spline pair through stage 8 with the frozen $10^{-8}$ multiplier cutoff. The double-precision replay retains the archived stage-zero and stage-one ranks and row spaces to $1.7\times10^{-13}$. Both meshes pass stage 2 with cumulative defects below $2.4\times10^{-15}$. The first visible momentum defects at stage 3 are $6.14\times10^{-10}$ and $1.20\times10^{-10}$. The new momentum row norms at stage 5 are $2.94\times10^{-6}$ and $2.83\times10^{-6}$, and the new metric norms at stage 6 are $8.44\times10^{-6}$ and $8.01\times10^{-6}$. Both gauges agree, and changing the multiplier threshold to $10^{-9}$ or $10^{-7}$ reproduces these row norms. The higher-stage test of the enriched phase data requires the enriched shift and compact displacement to be assembled in one ADM time-link operator.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_local_refinement.py ARCHIVE \
  --inner-knots 0 1/3 1/2 2/3 5/6 1 --order 24 --panels 16 32 64 128 256
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_phase_audit.py ARCHIVE \
  --stages 0 --replay-through 8
```

Use the five-cell archive from the compact spline phase benchmark and omit the midpoint $1/2$ for the four-cell archive.

### Refined displacement and shift in one ADM time link

Retain the curvature collar of half-width $1/8$, the coarse three-cell lapse and shift tests, and the physical momentum recovered from each compact phase archive. Add the compact displacement and the matched proper shift gradients to the inner tensor chart. The existing outer basis and shared shift jets retain their original domains. Orthogonalize the added tensor functions in the positive tensor $L^2$ norm. The radial metric amplitude can have a finite jump in a shift column. The angular trace and shear are continuous, so their weak radial derivatives in the spatial ADM form contain no interface delta function. Build both faces, the embedding couplings, seam charges and the proper-distance curvature source in the same midpoint link. Keep the source amplitude zero for the homogeneous preservation test.

If $K$ is the velocity block, $B$ its mixing with the shift, $A$ the bare shift square, and $V$ the lapse tangent, use $I=(V^T K V)^+$ on its range. Include $B^TVIV^TB-A$ both in the Hamiltonian and in the shift variation. The bare velocity form is the Galerkin integral of $(1-\mathcal T)/32$, where $\mathcal T$ is trace insertion. Retain inversion of the projected momentum form $32(1-\mathcal T/2)$ as an independent numerical comparison. Include the DeWitt velocity of the compact momentum spline modes as tensor columns. Compute the first midpoint increment as $\Delta z/h=(1-hD/2)^{-1}Dz$, with $D$ the primary-resolved generator. Halving $h$ from $2^{-20}$ halves the difference from $Dz$ on the resolved charts. [Two-face time-link audit](../../experiments/einstein_compact_time_link.py)

Determining the Legendre-kernel multipliers first removes an ambiguity in the finite velocity representative. Solve their projection of the primary equations, then solve the remaining equations in the image of the other multipliers. The target master derivatives never enter either solve. The single unweighted multiplier solve gives a relative master velocity defect near $0.007$–$0.010$ in the direct velocity form. The Legendre-kernel prescription recovers $\dot\Psi=8P_h/3$ to about $10^{-11}$ in both gauges on the resolved refinements. In the five-cell momentum, the two radial velocity contributions jump by about $52.88$ with opposite signs. Their combination in the assembled link has no resolved jump at the tested moderate refinements.

The weak spatial ADM force agrees with the strong force through the resolved refinements. Its canonical momentum derivative admits the decomposition into the strong master momentum derivative and the proper lapse image of $N=K_{\rm RW}/32$, with $K_{\rm RW}$ the Regge–Wheeler angular metric amplitude. When only the displacement and shift spaces are enriched, the relative tensor projection error of the strong momentum derivative increases from $0.101$ at 4 panels to $0.908$ at 64 panels for the five-cell reference. This explains why convergence of the displacement alone need not carry over to its canonical evolution. Add both spatial force components as local tensor columns with `--spatial-lift`, keeping the initial momentum and the lapse and shift test spaces fixed. At 8 panels the strong momentum-jet projection error falls below $1.3\times10^{-13}$. The relative $\dot P$ errors of the assembled link against the smooth target are $0.13593$, $0.06176$, and $0.008574$ at 4, 8, and 16 panels. These weak errors agree with those of the corresponding master spline independently evaluated at the same knots.

For each refinement follow the same two initial phase directions through stages 2–8. Form the new-row residual by projecting the current orthonormal row space off the preceding one, and keep the cumulative residual separately. The following table uses the five-cell archive with the spatial lift, Gaussian order 32, and the average gauge. The inner gauge reproduces the indicated digits at 4 and 8 panels. The later rows become sensitive to the primary and preservation rank thresholds on the finest charts.

| Packet panels | Added stage-5 momentum residual | Added stage-6 displacement residual |
| ---: | ---: | ---: |
| 4 | $7.210\times10^{-7}$ | $1.339\times10^{-5}$ |
| 8 | $6.986\times10^{-7}$ | $8.771\times10^{-6}$ |

Both residuals decrease from 4 to 8 panels on the five-cell reference. On the four-cell reference the stage-5 momentum residual grows from $6.536\times10^{-7}$ to $9.086\times10^{-7}$ over the same refinement, while the stage-6 displacement residual decreases from $1.291\times10^{-5}$ to $3.439\times10^{-6}$. Both reference pairs pass stage 2 to numerical precision at 4 and 8 panels. At 16 panels in the five-cell run the stage-2 momentum residual changes from $1.12\times10^{-7}$ to $7.94\times10^{-8}$ when the Gaussian order rises from 24 to 32. The new row responsible for that residual is discarded if the new-row threshold changes from $10^{-6}$ to $10^{-5}$.

The smallest retained singular value in the normalized tensor enrichment drops from $3.00\times10^{-5}$ at 16 panels to $2.02\times10^{-8}$ at 64 panels. The tensor Gram orthogonality defect grows to $6.86\times10^{-8}$. Increasing the primary threshold from $10^{-10}$ to $10^{-8}$ restores the same physical primary rank of 139 at 16, 32 and 64 panels, with a retained singular-value floor of $3.57\times10^{-3}$. At that primary threshold, increasing the new-row threshold from $10^{-6}$ to $10^{-5}$ moves the average-frame stage-6 displacement residual from $1.75\times10^{-5}$ to $4.90\times10^{-6}$ at 32 panels and from $1.34\times10^{-6}$ to $2.65\times10^{-7}$ at 64 panels. The fine-mesh residuals are therefore suitable for diagnosing conditioning. A convergence claim requires independently stable preservation ranks. The phase directions are held fixed in each replay and are never fitted to the added preservation rows.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_time_link.py ARCHIVE \
  --cells 5 --panels 4 8 16 32 64 --order 32 --spatial-lift
```

Use the corresponding four-cell archive with `--cells 4`. Change `--order` to 24 to compare the integration rules. For the fine-chart cutoff control use `--chart-cutoff 1e-8 --primary-cutoff 1e-8` with both `--row-cutoff 1e-6` and `--row-cutoff 1e-5`. The controls `--projected-mass`, `--coarse-shift`, and `--no-kinetic-lift` recover the archived discretization on the original mesh when the spatial lift is omitted.

### Multiprecision assembly and preservation of the refined link

Use the same spatial, kinetic and shift lifts in the homogeneous two-face ADM link. Construct the grid and the repeated spline knots as exact rational numbers, with the compact lift ending at $5/6$ and the curvature collar retaining half-width $1/8$. Reevaluate the spline jets through fourth order, the Gauss rule, the smooth displacement projection, and the entire tensor Gram and weak spatial forms at the requested working precision. Freeze the original physical momentum by preserving the dyadic spline coefficients recovered from the archive. Only the boundary charges are completed. The affine source amplitude is zero for this audit.

Split the action quadrature at the union of the tensor, momentum, displacement and coarse multiplier knots. On each panel, the bulk Gram and weak spatial integrands have radial polynomial degree at most 26. Both 20- and 28-point Gauss rules integrate these polynomials exactly in arithmetic without rounding. The independent quadrature variation also tests the nonpolynomial smooth displacement target, whose radial projection uses additional cuts through the packet support.

Check both the retained and discarded parts of each rank decision at working precision. Binary64 decompositions seed candidate spaces. The code recomputes the orthogonal projection, the Gram normalization, and the discarded norm at working precision, and uses a multiprecision SVD if the row-rank bounds do not resolve the threshold. The matrix products accumulate dyadic entries exactly before rounding to working precision. The optional `python-flint` accelerator evaluates the same integer products. The lapse restriction, inverse on the kinetic range, the bare quadratic shift block, the common-frame pullback and both preservation chains use the rebuilt matrices. Keep the chart and primary cutoffs at $10^{-10}$, the multiplier cutoff at $10^{-8}$, and the new-row cutoff at $10^{-6}$. [Multiprecision time-link experiment](../../experiments/einstein_compact_link_precision.py)

Normalize the enriched basis on the weighted Gauss samples before forming the physical tensor Gram and action matrices. At 64 panels, subtracting raw Gram matrices amplified the nearly dependent velocity and spatial-force columns enough to fail the normalization check at 35 digits. Projecting the sampled columns first keeps the same finite trial space and avoids that squared conditioning loss.

The physical primary ranks are 123 and 139 on the four- and five-cell reference charts. At stages 2 through 8, both gauges retain one new row per stage and have multiplier rank 13. The total constraint ranks run from 131 through 137 on the four-cell chart and from 147 through 153 on the five-cell chart. In the rebuilt link the stage-2 residual falls to arithmetic precision on the tested refinements, including cases that acquired extra rows in the binary64 assembly.

| Packet panels | Stage-5 momentum residual, five-cell reference | Stage-6 displacement residual, five-cell reference |
| ---: | ---: | ---: |
| 4 | $7.2099\times10^{-7}$ | $1.3387\times10^{-5}$ |
| 8 | $6.9861\times10^{-7}$ | $8.7708\times10^{-6}$ |
| 16 | $1.3090\times10^{-7}$ | $6.1574\times10^{-5}$ |
| 32 | $5.0480\times10^{-8}$ | $3.4523\times10^{-6}$ |
| 64 | $1.1765\times10^{-8}$ | $6.6313\times10^{-8}$ |

The stage-5 residual decreases along this five-cell sequence. The stage-6 residual peaks at 16 panels and then drops by a factor of about 52 from 32 to 64 panels. On the four-cell reference the 4-, 8- and 16-panel stage-5 residuals are $6.5362\times10^{-7}$, $9.0865\times10^{-7}$ and $2.2026\times10^{-7}$. The corresponding stage-6 residuals are $1.2912\times10^{-5}$, $3.4386\times10^{-6}$ and $5.3005\times10^{-5}$. These values describe normalized new rows in the common chart. The direct unnormalized measurements below use the same finite constraint chains.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 4 8 16 32 64 --orders 20 --digits 35 50 --output PRECISION.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 4 8 16 32 64 --orders 20 28 --digits 50 --output QUADRATURE.json
```

Use the four-cell archive with `--cells 4`. The JSON report gives the ranks, retained and discarded row bounds, the new and cumulative state residuals, and the gauge-span differences. The report records the physical momentum coefficients in hexadecimal so the two sweeps can be checked against each other.

### ADM terms in the stage-5 and stage-6 preservation equations

Use the same homogeneous link, $1/8$ collar half-width, fixed spline momentum and boundary-charge completion. Write $D$ for the canonical Hamiltonian drift, $F$ for the allowed multiplier flow and $C$ for the orthonormal rows inherited at the start of a stage. With $Y$ spanning the image of $CF$ in the row-index space, the unnormalized preservation equation is

$$Rz=(1-Y^\mathsf{T}Y)CD(1-C^\mathsf{T}C)z.$$

Measure $\|Rz\|$ directly on the momentum-only lift at stage 5 and the displacement-only lift at stage 6. For each retained rank-one row with unit right vector $n$, choose the sign so $nz\geq0$ and set $u=Rn^\mathsf{T}/\|Rn^\mathsf{T}\|$. This gives the unnormalized retained covector $u^\mathsf{T}R$ and its parent $L=u^\mathsf{T}(1-Y^\mathsf{T}Y)C$. Verify $LF=0$ at working precision and reconstruct $u^\mathsf{T}R$ from the projected contractions $LD_j(1-C^\mathsf{T}C)$. Grouping the coefficients of $L$ by the stage that added each inherited row gives a second reconstruction of the signed residual.

Keep the same lapse tangent map $V$ and the same inverse $I$ on the range of the restricted kinetic matrix for all six terms. Split the spatial Hessian into the face integrals and the explicit embedding terms, pulled back through $V$. Split the zero-shift kinetic Hessian into face and corner pieces $W^\mathsf{T}K_jW$ with $W=VI$. Their sum is $I$ because $I(V^\mathsf{T}KV)I=I$. Split the projected shift cross block $M=M_{\rm bulk}+M_{\rm boundary}$ using the metric and embedding rows before the lapse pullback. Use $M_{\rm bulk}^\mathsf{T}IM_{\rm bulk}$ minus the original bare shift square for the bulk shift term. Assign the quadratic terms containing at least one $M_{\rm boundary}$ to the boundary shift contribution. Compare each drift contribution in the common canonical chart and evaluate its signed contraction on the corresponding state. These contributions depend on the specified action split and parent normalization.

Report the norm of the raw residual vector on the packet in each gauge. A nonorthogonal frame change can alter this norm even on the same physical packet. For an additional covector comparison, transport both inherited row sets to the same canonical chart and restrict each term to the intersection of their tangent spaces. Compare the contributions there in units of the corresponding total restricted row norm. This leaves the direct $\|Rz\|$ measurements in their original gauge metrics.

| Reference cells | Packet panels | Stage 5, average | Stage 5, inner | Stage 6, average | Stage 6, inner |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 4 | $6.55364\times10^{-6}$ | $6.55364\times10^{-6}$ | $4.82308\times10^{-4}$ | $4.82325\times10^{-4}$ |
| 4 | 8 | $1.33776\times10^{-5}$ | $1.33776\times10^{-5}$ | $1.42089\times10^{-4}$ | $1.42092\times10^{-4}$ |
| 4 | 16 | $5.07735\times10^{-6}$ | $5.07735\times10^{-6}$ | $4.03956\times10^{-3}$ | $4.03961\times10^{-3}$ |
| 4 | 32 | $3.66461\times10^{-6}$ | $3.66461\times10^{-6}$ | $6.09314\times10^{-4}$ | $6.09315\times10^{-4}$ |
| 5 | 4 | $7.00590\times10^{-6}$ | $7.00590\times10^{-6}$ | $5.41938\times10^{-4}$ | $5.41959\times10^{-4}$ |
| 5 | 8 | $1.10999\times10^{-5}$ | $1.10999\times10^{-5}$ | $2.68598\times10^{-4}$ | $2.68603\times10^{-4}$ |
| 5 | 16 | $5.00960\times10^{-6}$ | $5.00960\times10^{-6}$ | $3.12517\times10^{-3}$ | $3.12520\times10^{-3}$ |
| 5 | 32 | $4.08045\times10^{-6}$ | $4.08045\times10^{-6}$ | $7.11335\times10^{-4}$ | $7.11336\times10^{-4}$ |
| 5 | 64 | $2.97981\times10^{-6}$ | $2.97981\times10^{-6}$ | $1.43031976\times10^{-4}$ | $1.43031984\times10^{-4}$ |

Both gauge-local raw residuals drop on the five-cell 32-to-64 comparison. The reduction factors are 1.37 for momentum and 4.97 for displacement. The unnormalized sequences are nonmonotone. In particular, the raw stage-6 residual is larger at 32 panels than at 4 panels, although the unit-row residual is smaller. The average-gauge stage-6 row norm grows from $206.046$ to $2156.916$ between 32 and 64 panels, accounting for the difference between the raw reduction factor and the normalized factor of about 52. At 32 panels, increasing precision from 35 to 50 digits and then increasing the Gauss order from 20 to 28 changes the reported raw residuals by at most $1.5\times10^{-16}$ in relative terms. Terminal closure and a zero continuum residual remain open.

The six Hamiltonian terms reconstruct the full drift with relative error below $7.4\times10^{-34}$. The reconstructed preservation covectors differ from the direct ones by at most $1.6\times10^{-31}$ in norm. The stage-5 momentum contraction comes from the bulk kinetic action. The stage-6 displacement contraction comes from the bulk spatial action applied to the stage-5 parent component. In the average gauge at 32 panels on the five-cell reference, the stage-5 boundary kinetic covector has norm $1.06$, while its contraction on the compact momentum packet is below $2\times10^{-50}$ at 50 working digits. The corresponding stage-6 boundary spatial covector has norm $0.0111$ and a contraction below $3\times10^{-50}$ on the compact displacement. The boundary equations and shift constraints remain in the lapse and multiplier projections that determine both parents.

At 32 panels in the common tangent space, the total unit covectors agree within $1.2\times10^{-32}$ at stage 5 and $3.6\times10^{-33}$ at stage 6. At 64 panels these differences are $6.65\times10^{-31}$ and $1.47\times10^{-30}$. At stage 6 the bulk and boundary spatial covectors differ between gauges by opposing terms of norm $9.44\times10^{-9}$ at 32 panels and $3.24\times10^{-10}$ at 64 panels, in units of the total row norm. Their differences cancel in the spatial sum to working precision.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 4 8 16 32 64 --orders 20 --digits 35 --trace-rows --output TERM_TRACE.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 32 --orders 20 28 --digits 50 --trace-rows --output TERM_TRACE_CONTROL.json
```

For the independent four-cell reference, use its archive with `--cells 4 --panels 4 8 16 32`. Each packet-panel sweep keeps the physical momentum spline on that reference mesh fixed.

### Independent master evolution at stages 5 and 6

Use the original source-free link, fixed half-width $1/8$, and fixed physical momentum spline on each reference mesh. Evaluate the continuum master evolution

$$\dot\Psi=\frac83P,\qquad \dot P=\frac38\left(\partial_r^2-\frac6{r^2}\right)\Psi$$

on the fitted initial splines and independently on the analytic smooth packet. On the fitted data, use piecewise derivatives of the same $P_h$ and $\Psi_h$ that initialize the link. The $C^1$ and $C^3$ zero extensions make these derivative formulas valid as distributions without delta terms. Reconstruct the four tensor components of the metric velocity and momentum derivative. Compute their weighted least-squares projections in the existing inner-face tensor chart with the outer targets zero. Report the relative projection errors before applying the lapse restriction. Use the same lapse pullback and complete only the boundary charges. Evaluate the remaining primary defect independently of the preservation test.

Write $T$ for a lifted continuum derivative evaluated on the indicated state, $L$ for the recovered multiplier-annihilating parent, and $C$ for the inherited orthonormal rows. The direct signed preservation residual is

$$L D(1-C^\mathsf{T}C)z = LT + L(Dz-T) - L D C^\mathsf{T}Cz.$$

Use the momentum-only lift for stage 5 and the displacement-only lift for stage 6. The first term measures the independent reference on the parent, the second is the ADM difference against that same reference, and the third keeps the effect of the inherited state projection explicit. Test the reference on the parent before any projection onto the inherited constraint surface. Also report the difference of the derivative vectors modulo the allowed primary multiplier flow. The fitted-spline comparison keeps the input data fixed. The analytic packet comparison additionally contains the change in the initial data.

The matched ADM reference adds the analytic shift gradient to the master metric velocity using $u=\dot\Psi/r$ and $v=-(r\dot\Psi'+3\dot\Psi)/(2r^3)$. The unreduced spatial Euler derivative adds the Hessian-minus-Laplacian tensor of $n=(\Psi'+3\Psi/r)/32$ to the master momentum derivative. Here primes mean derivatives in $r$. Evaluate both companions from the same initial splines before applying the tensor projection and the existing lapse restriction. Their contribution to $LT$ is the difference of the two matched-reference contractions. No new constraints enter this comparison.

The stage-5 parent gives the same residual on the independently evaluated velocity of the fixed momentum spline. At 32 panels on the five-cell mesh, both contractions are $4.08044544\times10^{-6}$. The vector difference modulo the primary multiplier flow is $2.94\times10^{-27}$ relative to the reference in the average gauge. The inherited equations can therefore test the exact master velocity of the chosen finite packet. Changing the approximation to the smooth initial state is a separate test.

At stage 6 on that mesh, the pure master acceleration gives a parent contraction of $0.4231598253$. Its difference from the raw ADM term is $-0.4224484907$. The analytic lapse tensor contributes the same difference and brings the reference contraction to $7.11334567\times10^{-4}$. With this contribution the primary defect falls from $0.1220$ to $1.78\times10^{-28}$ and the relative vector difference modulo the primary multipliers falls from $0.9982$ to $1.33\times10^{-22}$. These values are in the average gauge. The analytic lapse contribution survives the present lapse restriction. This identifies the term in the finite link responsible for the large cancellation.

| Packet panels on five cells | Stage-5 continuum velocity and raw ADM residual | Stage-6 continuum acceleration | Stage-6 lapse contribution | Stage-6 sum and raw ADM residual |
| ---: | ---: | ---: | ---: | ---: |
| 32 | $4.08044544\times10^{-6}$ | $0.4231598253$ | $-0.4224484907$ | $7.11334567\times10^{-4}$ |
| 64 | $2.97981251\times10^{-6}$ | $0.01959898003$ | $-0.01945594805$ | $1.43031976\times10^{-4}$ |

The table uses the average gauge and the fixed initial splines. The inner gauge shows the same reproduction of its raw residuals. The inherited-state subtraction is at most $2.2\times10^{-22}$ in the finest case. At 32 panels the matched master tensor rates have weighted relative projection errors below $2.4\times10^{-35}$ before lapse reduction. In the same 32-panel calculation, changing from 35 digits and 20 Gauss points to 50 digits and 28 Gauss points preserves the displayed contractions. For the lapse-completed stage-6 derivative the relative vector difference drops to $3.95\times10^{-43}$ in the higher-precision comparison. At 64 panels it is $4.38\times10^{-21}$ at 35 digits. These tests leave the terminal closure and continuum limit of the finite constraint chain open.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 4 8 16 32 64 --orders 20 --digits 35 --compare-master --output MASTER_RATES.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 32 --orders 28 --digits 50 --compare-master --output MASTER_RATES_CONTROL.json
```

### Compact lapse completion in the ADM link

Keep half-width $1/8$, the same packet displacement fit, and the original physical momentum spline. For every displacement spline $\Psi_j=r^3 g_j(s)$ with $s=r^2$, add the lapse

$$n_j=\frac{\Psi_j'+3\Psi_j/r}{32}=\frac{s}{16}(3g_j+s\,\partial_s g_j).$$

The $C^3$ zero extension of $g_j$ gives a $C^2$ lapse at the support cutoff $r=5/6$. Each lapse is regular at the center and its seam value and derivative vanish. Integrate its Hessian-minus-Laplacian tensor against the existing inner tensor basis. Its outer block and seam embedding coefficient are zero. Orthonormalize the previous shared lapse row space first. Remove that projection from each new row, resolve only the independent quotient at the original lapse threshold, and take the orthogonal complement of the combined rows. Apply it to the configuration and its canonical momentum before rebuilding the kinetic inverse and the preservation chain.

Measure three types of effect before comparing the new preservation rows. First, test the Hessian family and the independently evaluated lapse derivative after the revised projection. Second, test the displacement loss, the canonical pairing and the weak master momentum after lifting the projected covectors back to the common tensor chart. The weak probes have $g(s)=s^k(1-s)^3$ for $k=0,\ldots,7$. The tensor pairing with their master metric variation integrates the distributional master momentum by parts. The probes are regular at the center and their metric variations vanish at the seam. Third, reconstruct the oriented seam energy, flux and area together with the completed charges in both calculations. Insert the original charges in the revised phase data and measure the primary residual separately from the free charge completion.

Recompute the two gauge histories. Record both the norm of the newly added orthonormal rows on the state and $\|Rz\|$ from the original projected preservation equations before normalizing them. The raw norms use the inherited-row metric of each calculation. Compare the pure master time derivatives on the revised link independently of the preservation rows.

The continuous lapse family contributes 10, 18, 34 and 66 independent rows on the five-cell 8-, 16-, 32- and 64-panel links. The original lapse rank is 13. At 32 panels the normalized projection defect drops from $0.999683$ to $1.66\times10^{-37}$ at 35 working digits and to $2.46\times10^{-52}$ at 50 digits. At 64 panels it is $7.52\times10^{-38}$. The 32-panel pure master acceleration matches the revised ADM drift modulo primary multipliers to relative $1.34\times10^{-22}$ at 35 digits and $3.95\times10^{-43}$ at 50 digits. At 64 panels that relative error is $4.38\times10^{-21}$. The displacement projection error and change of the canonical pairing are at working precision. The projected momentum representative changes by about $96\%$ in tensor norm along the lapse normal space. Independent weak master moments agree within $1.73\times10^{-29}$ in relative norm on the three paired meshes.

At 64 panels a binary64 seed initially counted duplicate compact rows as independent and produced a singular Gram matrix. Guard the initial SVD rank against the scale of the seed error. Certify retained and discarded components at the original multiprecision cutoff and use the multiprecision SVD when those checks do not certify a seed. The repaired 64-panel compact quotient retains 66 rows with a lower retained bound of $7.26\times10^{-4}$ and discarded norm below $6.53\times10^{-28}$ at the same $10^{-12}$ cutoff.

The two free charge completions give different boundary data. On the five-cell reference, at 8, 32 and 64 panels the reconstructed seam vector and charge vector change by $2.15350\times10^{-5}$ and $1.83531\times10^{-4}$, respectively, for the momentum lift. Reusing the earlier charges leaves primary residuals $4.51373\times10^{-7}$, $5.31899\times10^{-8}$ and $2.50201\times10^{-8}$ for those meshes. Both gauges give these values. Each exterior grid uses the tangent of its archived native preparation. The norm identity depends on that tangent and the Hamiltonian derivative. Compact support of the new lapse tensors supplies a direct test of their geometric seam traces. The charge difference enters when the finite kinetic inverse reconstructs the seam data.

Restrict the kernel of the kinetic matrix to velocities which leave the shift equations invariant. Apply the seam traces to this kernel and solve for the original seam data in its image. At 8, 32 and 64 panels the seam map has rank one. The momentum-lift seam residuals after this solve are $4.55\times10^{-31}$, $3.91\times10^{-31}$ and $1.64\times10^{-41}$. The 64-panel boundary test uses 42 digits. Reusing the original charges and substituting the velocity into the unnormalized primary equations reduces the momentum-lift residual from $1.83531\times10^{-4}$ to $1.99\times10^{-29}$, $2.30\times10^{-30}$ and $6.48\times10^{-39}$, respectively, in both gauges. This is a recovery of the same initial seam data. The preservation histories in the table use the range representative with free charge completion.

| Reference cells | Packet panels | Raw stage 5 before | Raw stage 5 after | Raw stage 6 before | Raw stage 6 after |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 16 | $5.07735\times10^{-6}$ | $7.38425\times10^{-6}$ | $4.03956\times10^{-3}$ | $8.84078\times10^{-4}$ |
| 4 | 32 | $3.66461\times10^{-6}$ | $1.21222\times10^{-5}$ | $6.09314\times10^{-4}$ | $6.82452\times10^{-4}$ |
| 5 | 8 | $1.10999\times10^{-5}$ | $1.26498\times10^{-5}$ | $2.68598\times10^{-4}$ | $1.40289\times10^{-4}$ |
| 5 | 16 | $5.00960\times10^{-6}$ | $7.89541\times10^{-6}$ | $3.12517\times10^{-3}$ | $4.45497\times10^{-4}$ |
| 5 | 32 | $4.08045\times10^{-6}$ | $1.50504\times10^{-5}$ | $7.11335\times10^{-4}$ | $7.40969\times10^{-4}$ |
| 5 | 64 | $2.97981\times10^{-6}$ | $1.22256\times10^{-5}$ | $1.43032\times10^{-4}$ | $1.88845\times10^{-3}$ |

These average-gauge results use free charge completion in each link. Through 32 panels the stage-6 row still contracts with the independent master acceleration after the lapse leakage is removed. Enlargement improves the direct Hamiltonian comparison with the master equations. The preservation residual decreases at some resolutions and increases at others. A fixed-charge comparison needs the seam transport to be resolved first.

Through 32 panels both gauges retain one new row per stage from stage 2 through stage 8. With 64 panels both gauges retain two per stage at the original multiplier cutoff $10^{-8}$, at both 35 and 42 working digits. At stage 2 the discarded multiplier direction has scale $9.27508\times10^{-9}$. The common-chart row-span defect reaches $5.27\times10^{-12}$ at 42 digits. On the identical 42-digit action, reducing the multiplier cutoff to $10^{-9}$ retains the weak direction, keeps 13 multiplier directions from stage 2, and recovers one new row per stage through stage 8 in both gauges. The span defect is $4.84\times10^{-31}$. The raw stage-6 displacement residual changes from $1.88845\times10^{-3}$ to $1.48846\times10^{-4}$ in the average gauge. The late rows depend on the multiplier cutoff. The geometric classification of the weak direction and fixed-charge propagation remain open.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 8 16 32 64 --orders 20 --digits 35 --compact-lapse --compare-master --output LAPSE.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 8 32 --orders 20 --digits 35 --compact-lapse --compare-master \
  --compare-boundary --output LAPSE_BOUNDARY.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 64 --orders 20 --digits 42 --compact-lapse --compare-master \
  --compare-boundary --multiplier-cutoff 1e-9 --output LAPSE_CUTOFF_CONTROL.json
```

### ADM preservation at the original boundary charges

Keep the source-free link, half-width $1/8$, and the frozen five-cell momentum spline. Write $Cz+S\nu=0$ for the original primary equations, with $z$ the canonical state and $\nu$ the velocities in the shift-compatible kinetic kernel. Let $N$ inject those velocities into the canonical configuration rates. Resolve the seam-active part against the original equations at every state:

$$\nu_*(z)=-S^+Cz,\qquad
 C_*=(I-SS^+)C,\qquad D_*=D-NS^+C.$$

Here $S^+$ is the inverse on the retained range. Both the oriented flux equations and the boundary charge equations enter $S$ with their original signs. The null velocities in $\ker S$ remain free. Remove the active $N\,\mathrm{im}\,S^\mathsf T$ component from the generator range $JC_*^\mathsf T$ so that its value comes from the seam equations. Verify the original seam observables with $\nu_*(z)$ on the canonical packet that carries the boundary charges of the original lapse space.

Prescribe the original six charge values by adding $Ez=Q_{\mathrm{old}}$ to the inherited equations in both gauges. The prescribed levels supply affine right sides. The matrix of allowed multipliers comes from the reduced physical primary equations and the remaining null velocities. The fixed charge levels therefore constrain the multipliers through preservation. At each stage write the inherited orthonormal equations as $C_jz=h_j$ and put $A_j=(I-Y_j^\mathsf TY_j)C_jD_*$. Here $Y_j$ spans the resolved multiplier image in the row-index space. The next equations are

$$ A_j(I-C_j^\mathsf TC_j)z=-A_j C_j^\mathsf T h_j.$$

Transport the right side to the new orthonormal rows using the same induced row map. Report its component outside the retained image as an affine inconsistency. This separates loss of affine consistency from a residual of the chosen initial packet. Check the first tangent derivative of the charge independently by solving the allowed multiplier equations at the original packet.

At stage 2 of the 64-panel run, form the subspace retained at $10^{-9}$ and subtract the subspace retained at $10^{-8}$ from the same multiplier map. Transport this direction to the common canonical coordinates and measure its metric, frame, momentum, charge and shift components, its overlap with the seam-active kinetic velocity, and its action on the geometric seam data.

The corrected link has primary rank 138 with 137 free multiplier directions on the five-cell reference. At 8, 16 and 32 panels it reproduces the original momentum-lift seam vector within $2.38\times10^{-30}$, $1.15\times10^{-30}$ and $4.60\times10^{-31}$, respectively. The first derivative can satisfy the charge conditions. The selected initial momentum first gives a resolved preservation discrepancy at stage 2. The affine right sides themselves remain consistent to the numerical accuracy of the reduction through the eight recorded stages.

| Packet panels | Stage-2 raw momentum residual | Stage-6 raw displacement residual | New rows per stage, stages 2–8 |
| ---: | ---: | ---: | ---: |
| 8 | $2.10152\times10^{-5}$ | $5.12522\times10^{-3}$ | 3 |
| 16 | $1.43172\times10^{-5}$ | $7.49695\times10^{-3}$ | 3 |
| 32 | $1.41383\times10^{-5}$ | $7.22693\times10^{-4}$ | 3 |
| 64 | $8.89279\times10^{-6}$ | $3.03785\times10^{-3}$ | 3 |

The 64-panel calculation uses 42 working digits. The momentum-lift seam error is $6.57\times10^{-40}$ and its unnormalized initial primary residual is $3.27\times10^{-39}$. The weak direction in the charge-completed control has a native metric component of norm $0.99463$ and a charge component of norm $0.10351$ for unit multiplier flow. Its overlap with the seam-active kinetic velocity is $0.17849$, and the norm of its geometric seam response is $0.10351$ in both gauges. The fixed-charge reduction has no stage-2 multiplier in the same cutoff band. Its ranks and displayed residuals are the same through stage 8 at both cutoffs. This identifies the seam coupling within the declared canonical metric.

The table uses the average gauge and the original multiplier cutoff $10^{-8}$. Transport gauge covectors back to the underlying native chart and compare them on the tangent to both sets of initial affine equations. Subtract the common initial state before comparing the transported right sides so that the test uses the same charge levels.

At 8 and 32 panels the recovered initial master velocity agrees with the independent continuum lift to relative $9.51\times10^{-29}$ and $7.51\times10^{-28}$, respectively, in both gauges. On the common initial tangent, the stage-2, stage-6 and stage-8 row ranks are 7, 19 and 25 on both meshes in both gauges. The row spans differ by at most $1.25\times10^{-28}$ and the affine offsets by at most $9.60\times10^{-33}$. The original lapse link with the same prescribed charges also rejects the momentum at stage 2 at both resolutions. Its raw residuals are $8.05346\times10^{-6}$ and $4.09751\times10^{-6}$, respectively. The result leaves open which combinations of the original charges can stay fixed under evolution.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 8 32 --orders 20 --digits 35 --compact-lapse --compare-boundary \
  --compare-master --fixed-charge --compare-fixed-baseline --output FIXED_CHARGES.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 64 --orders 20 --digits 42 --compact-lapse --compare-boundary \
  --compare-master --fixed-charge --multiplier-cutoff 1e-9 --output FIXED_CHARGES_CONTROL.json
```

### Which ADM boundary charges can remain fixed

Use the same frozen momentum, half-width $1/8$, and original initial charges. Label the time, tangential and boost charges on face $f$ by $(Q_T,Q_X,Q_B)_f$, with orientation signs $s_{\rm in}=+1$ and $s_{\rm out}=-1$. The original boundary equations give

$$Q_{T,f}=-s_f E_f,\qquad
Q_{X,f}=96\kappa s_f J_{\parallel,f},\qquad
Q_{B,f}=\mathcal A_f.$$

Here $\mathcal A_f=\kappa s_f(\mathrm{tr}_{\partial}h_f/2+2\rho_f)$ already includes the face orientation. The symbol $\rho_f$ denotes the radial embedding, $\mathrm{tr}_{\partial}h_f$ is the metric trace at the face, and $\kappa=1/10$. The radial flux equation enters the same solve for the seam-active velocity. Differentiating the three charge equations gives the rate matrix $W$ on the eight seam observables $\mathcal S$, consisting of the two energies, the radial and tangential fluxes on each face, and the two signed corner area charges. The time and tangential charge sums vanish on the primary surface by energy and flux matching. The generator of the sum of the common time and common boost charges translates the time and boost frame variables equally. This leaves the tangential correction $(-t+\eta)/16$ invariant and cancels in the radial flux difference. It also preserves the reduced drift and primary generator equations. The common boost charge therefore supplies a conserved combination.

At stage 2 let $C_1$ be the inherited rows for a link that carries the original initial charges and permits their rates to evolve. Write the canonical velocity as $Dz+F\lambda$, where $D$ is the Hamiltonian drift, $F$ is the multiplier flow and $z$ is the canonical state. Resolve $C_1F\lambda=-C_1Dz$ using the same cutoff as the preservation chain. For a tangent derivative $v$ and residual multiplier space $K=\ker(C_1F)$, the six rates are $Ev$ with remaining freedom $\mathrm{im}(EFK)$, where $E$ extracts the six charges. Compare $Ev$ with $W\dot{\mathcal S}$ from the dressed seam observables. The part of $Ev$ orthogonal to $\mathrm{im}(EFK)$ is the required rate that cannot be canceled at this stage. Test freezing each charge pair by restricting the rate and its multiplier freedom to that pair. Also compare the inherited fully frozen row space with the augmentation of the evolving-charge row space by the six value constraints. This checks that the trace addresses the same preservation condition.

Determine charge combinations whose rates vanish for all states tangent to the resolved constraints and for all remaining multipliers in both gauges. Retain the confirmed common charge sums as affine equations in the time link. The individual charges evolve through the differentiated geometric seam equations. Compare both gauge histories in the common initial tangent and repeat the charge selection on the original lapse space to check that the result survives the lapse enlargement.

In the tested stage-2 system the charge-rate image has rank three in both gauges. It is spanned by the three inner-minus-outer differences. The time, tangential and boost sums can be held fixed. Only the boost sum adds an independent level condition to the inherited rows. At 8 panels the fixed-momentum lift requires boost rates $(-0.04234075057,+0.04234075057)$ in the order inner, outer. The obstruction from freezing the boost pair has norm $0.05987886369$. Freezing the time or tangential pair gives a residual below $6\times10^{-28}$ on this packet. Those pairs can have nonzero difference rates on other admissible initial data. At 16 panels the inferred fully frozen inherited row space differs from the directly assembled fully frozen rows by at most $3.21\times10^{-27}$ in either gauge.

The geometric equalities implement $Q_{j+1}-Q_j=W(\mathcal S_{j+1}-\mathcal S_j)$ at the endpoints of a linear time link. The preservation check differentiates this equality, including the seam-active null solve. The table reports the average gauge in the enlarged lapse space. The inner gauge reproduces the displayed values. The boost rate is the magnitude on one face in the declared ADM time units.

| Panels | Multiplier cutoff | Absolute boost rate | Stage-2 momentum, all charges fixed | Stage-2 momentum, sums fixed | Stage-5 momentum, sums fixed | Stage-6 displacement, sums fixed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | $10^{-8}$ | $0.04234075$ | $2.10\times10^{-5}$ | $1.06\times10^{-28}$ | $4.83\times10^{-5}$ | $1.40\times10^{-4}$ |
| 16 | $10^{-8}$ | $0.03901426$ | $1.43\times10^{-5}$ | $1.71\times10^{-28}$ | $3.17\times10^{-5}$ | $4.45\times10^{-4}$ |
| 32 | $10^{-8}$ | $0.01719365$ | $1.41\times10^{-5}$ | $4.02\times10^{-29}$ | $2.53\times10^{-5}$ | $7.41\times10^{-4}$ |
| 64 | $10^{-9}$ | $0.39654713$ | $8.89\times10^{-6}$ | $4.56\times10^{-33}$ | $9.78\times10^{-6}$ | $1.49\times10^{-4}$ |

The table shows raw preservation residuals. On the meshes in the table, the common affine row spaces agree with ranks $5,9,11$ at stages 2, 6 and 8 and a maximum span defect of $3.86\times10^{-30}$. At 64 panels the charge-rate classification and the required boost rate agree at the $10^{-8}$ and $10^{-9}$ multiplier cutoffs in both gauges. The increase from 32 to 64 panels leaves the boost rate unresolved under radial refinement. The surviving later rows leave terminal closure and finite-time propagation of the packet open.

The original lapse space also permits the three charge sums to remain fixed. With the seam-active velocity accounted for in both lapse spaces, the original 8-panel link has a stage-2 raw momentum residual of $9.87\times10^{-29}$ in both gauges at the same initial charge vector. Its required boost rate has magnitude $0.03175728$ on each face. The conserved combinations and removal of the stage-2 obstruction survive the comparison of lapse spaces. The boost rates themselves depend on the lapse discretization.

```bash
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 8 16 32 --orders 20 --digits 35 --compact-lapse --compare-boundary \
  --compare-master --fixed-charge --charge-transport --output CHARGE_TRANSPORT.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 8 32 --orders 20 --digits 35 --compact-lapse --compare-boundary \
  --compare-master --fixed-charge --charge-transport --compare-fixed-baseline --output CHARGE_COMPARISON.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py ARCHIVE \
  --cells 5 --panels 64 --orders 20 --digits 42 --compact-lapse --compare-boundary \
  --compare-master --fixed-charge --charge-transport --multiplier-cutoff 1e-9 --output CHARGE_REFINEMENT.json
```

### Boost charge rates and ADM terms with conserved charge sums

Use the source-free linear ADM link with proper half-width $1/8$, the five-cell reference, and the same frozen momentum spline and initial face charges. Refine the radial panels of the compact packet at fixed reference mesh. At each selected panel count, change the multiplier singular-value cutoff with the same assembled matrices. Keep the Gauss order, working precision, chart cutoff, primary cutoff and row cutoff fixed in the main comparison. Check the two gauges in the common canonical coordinates. Record the individual oriented charge rates, the initial six charge values and the undetermined boost rate from the remaining multiplier directions.

Let $C$ be the orthonormal inherited rows and $b$ their affine right side at the selected packet. The state projected to the inherited affine surface is $z_b=z-C^{\mathsf T}(Cz-b)$. Let $Y$ span the multiplier image of $CF$ in row-index space. The raw residual is

$$r=(1-Y^{\mathsf T}Y)CDz_b.$$

Project $r$ onto the left image of the retained new rows and use its unit direction $u$ to compare terms without rescaling by a preservation singular value. Each contraction is $u^{\mathsf T}(1-Y^{\mathsf T}Y)CD_jz_b$. For the linear ADM drift, reuse the bulk and boundary split into spatial, kinetic and shift terms. Include the correction from solving for the seam-active Legendre-null velocity as its own term. Verify both the homogeneous covector reconstruction and the signed affine sum. Use the common tangent to the two inherited systems to compare covectors across gauges. The raw norms are evaluated in the original gauge metrics.

Measure the conditioning of the stage-2 boost rate independently of the stage-5 and stage-6 traces. For $q=(Q_{B,\mathrm{out}}-Q_{B,\mathrm{in}})/2$ viewed as a canonical row, the resolved multiplier contribution is $-qF(CF)^+CDz$. Record $\|qF(CF)^+\|$ and the leftover response $qF\ker(CF)$. A stable classification of the charge sums can coexist with a mesh-sensitive rate when the multiplier solve amplifies small changes in the stage-1 tangency equations.

The initial displacement column has zero face charges. In the initial momentum column the tangential charges are $+0.0005396976345501952$ and $-0.0005396976345501952$, with the time and boost charges zero to working precision. The reported boost rate comes from the resolved multiplier term. At cutoff $10^{-9}$, the measured dual norm grows from $6.1200\times10^3$ at 32 panels to $2.0104\times10^6$ at 64 panels. The free multiplier response in this observable is below $7\times10^{-26}$ on these two grids.

#### Radial and multiplier comparisons

The table uses cutoff $10^{-8}$, Gauss order 20 and 42 working digits. It gives the signed inner-face boost rate and the gauge-local norms of the unnormalized stage residuals. The outer-face boost rate is opposite. Both gauges give the displayed boost rate.

| Compact radial panels | Inner boost rate | Stage 5, average | Stage 5, inner | Stage 6, average | Stage 6, inner |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | $-0.04234075$ | $4.83066\times10^{-5}$ | $4.83066\times10^{-5}$ | $1.40289\times10^{-4}$ | $1.40291\times10^{-4}$ |
| 16 | $-0.03901426$ | $3.16889\times10^{-5}$ | $3.16889\times10^{-5}$ | $4.45497\times10^{-4}$ | $4.45499\times10^{-4}$ |
| 32 | $-0.01719365$ | $2.53190\times10^{-5}$ | $2.53190\times10^{-5}$ | $7.40969\times10^{-4}$ | $7.40976\times10^{-4}$ |
| 64 | $-0.39654713$ | $9.78154\times10^{-6}$ | $9.78154\times10^{-6}$ | $1.488459\times10^{-4}$ | $1.488463\times10^{-4}$ |
| 96 | $+0.31794832$ | $9.56492\times10^{-6}$ | $9.56492\times10^{-6}$ | $8.85951\times10^{-7}$ | $8.85951\times10^{-7}$ |
| 128 | $+0.13462117$ | $1.29095\times10^{-5}$ | $1.29095\times10^{-5}$ | $2.50029\times10^{-6}$ | $2.50030\times10^{-6}$ |

On each of the 32- and 64-panel matrices, cutoffs $10^{-8}$, $10^{-9}$ and $10^{-10}$ give the same boost rates and the displayed stage-5 and stage-6 residuals in both gauges. The stage-2 probe at 80 panels has rate $-0.38423113$ and dual norm $1.7730\times10^6$ at both cutoffs $10^{-8}$ and $10^{-10}$. At fixed multiplier cutoff the rate changes sign between 80 and 96 panels and changes again in magnitude at 128 panels. These comparisons leave the radial limit unresolved.

#### ADM term attribution

The resolved stage-5 momentum contraction comes from the bulk kinetic term. The corresponding stage-6 displacement contraction comes from the bulk spatial term. The explicit boundary and shift terms and the seam null velocity enter the reconstructed action and the constraints that determine the parent. Their direct contractions on these packets are small. At 64 panels the magnitude of the seam correction in the stage-5 contraction is $1.04\times10^{-37}$ and that of the boundary spatial contribution at stage 6 is $6.92\times10^{-36}$. Restricting both gauges to their common inherited tangent gives unit-covector differences of $8.83\times10^{-39}$ and $3.02\times10^{-39}$ for stages 5 and 6, respectively, at that resolution.

Both raw residuals decrease from 32 through 96 panels. Both increase from 96 to 128 panels. The increase factors are about $1.35$ at stage 5 and $2.82$ at stage 6 in each gauge. The stage-6 residual is also larger at 32 than at 8 panels. The data establish the ADM term attribution on these grids and leave convergence to zero unresolved.

The commands in this section can use the same phase archive as the preceding comparison. If the archive is unavailable, use the recorded binary64 coefficients with `--momentum-hex`. The runs used the optional `python-flint` backend for exact dyadic matrix products.

```sh
momentum=-0x1.8891137ec292cp-3,0x1.94d9a26f80f21p-4,0x1.89f4640260b9ep-5,\
-0x1.5d83e9c92b756p-5,-0x1.77782d3393d6fp-3,-0x1.d4dac7f9a0137p-4,\
-0x1.1699b3b9f66d4p-5,0x1.a714ec2043f45p-5,0x1.1c85da46a97d9p-3,\
0x1.7a0d61792a79bp-3,0x1.bd076053ed91cp-11,-0x1.12c585b31d096p-6
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 8 16 32 64 96 128 --orders 20 --digits 42 \
  --compact-lapse --compare-boundary --compare-master --fixed-charge --charge-transport \
  --trace-rows --output CHARGE_TRACE_RADIAL.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 32 64 80 --orders 20 --digits 42 \
  --compact-lapse --compare-boundary --compare-master --fixed-charge --charge-transport \
  --trace-rows --multiplier-cutoff 1e-8 --multiplier-cutoff 1e-9 --multiplier-cutoff 1e-10 \
  --output CHARGE_TRACE_CUTOFF.json
```

### Multiplier directions carrying the boost response

Use the same source-free ADM link, proper half-width $1/8$, initial momentum spline and initial face charges. Impose the three oriented charge sums, whose conservation follows from the boundary equations. Let $C_1$ contain the inherited constraints at the start of stage 2. Keep the primary and stage-1 row blocks orthonormal in the same order as the preservation chain. With $M=C_1F$ and $b=-C_1Dz$, resolve the retained singular triplets $(\sigma_i,u_i,v_i)$ in working precision. For $q=(Q_{B,\mathrm{out}}-Q_{B,\mathrm{in}})/2$, the mode contribution to the outgoing boost rate and the corresponding derivative of the seam observables are

$$\dot q_i=\frac{qFv_i}{\sigma_i}\,(u_i^{\mathsf T}b),\qquad
\dot{\mathcal S}_i=\frac{S Fv_i}{\sigma_i}\,(u_i^{\mathsf T}b),$$

where $S$ is the dressed seam map and the multiplier directions are transported back to the native ADM chart before applying $S$. Choose each right-vector orientation so $qFv_i\geq0$. Report the sensitivity $|qFv_i|/\sigma_i$, the signed forcing $u_i^{\mathsf T}b$, and the primary and stage-1 weights of $u_i$. Evaluate the original ADM equation blocks on each native multiplier direction after solving the seam-active velocity. Norms of individual raw blocks retain their own equation units. A small singular value can amplify a small forcing even when the normalized multiplier itself acts weakly on those equations.

For the independent radial trial space, translate the interior compact packet knots by half a panel and keep both packet endpoints fixed. Keep all reference knots, momentum splines, shift tests, outer-wall data and face-charge equations unchanged. Assemble the metric and compact lapse Hessians on the shifted chart and check the proper-shift Ward residual. Compare both the unit-multiplier seam vector and the packet-weighted seam rate at the same initial charge vector. Run the later preservation rows with the independent continuum master velocity and acceleration lifts. Subtract the inherited affine residual before contracting each ADM row, including the terms from the solved seam velocity.

At 32 panels the least retained singular direction carries over $99.99\%$ of the boost sensitivity norm in both spaces. Its weight in the rows added at stage 1 is $0.99677$ on the regular knots and $0.99497$ on the shifted knots. The largest responses among the original equation blocks are face charges and energy matching. The shift, kinetic-null and momentum-flux matching responses are at working precision. The single multiplier direction has a small nonzero inherited-row residual. The summed solution obeys the differentiated boundary charge equations, and the oriented areas give the same total boost rate as the canonical charges.

| Radial trial space | Least retained singular value | Signed forcing on its left direction | Inner boost rate from that direction | Total inner boost rate |
| --- | ---: | ---: | ---: | ---: |
| 32, regular | $1.17367\times10^{-5}$ | $+2.77340\times10^{-6}$ | $-0.01697321$ | $-0.01719365$ |
| 32, half-panel shift | $5.10254\times10^{-6}$ | $-1.52170\times10^{-6}$ | $+0.02143787$ | $+0.02121957$ |
| 32, half-panel shift with coincident knots fixed | $4.88436\times10^{-6}$ | $-1.47125\times10^{-6}$ | $+0.02165282$ | $+0.02143457$ |
| 64, regular | $3.57443\times10^{-8}$ | $+1.97143\times10^{-7}$ | $-0.39632013$ | $-0.39654713$ |
| 64, half-panel shift | $1.36235\times10^{-6}$ | $+1.17369\times10^{-6}$ | $-0.06189600$ | $-0.06212182$ |
| 96, regular | $5.90759\times10^{-8}$ | $-2.61558\times10^{-7}$ | $+0.31817548$ | $+0.31794832$ |

The direct area derivative per unit multiplier has magnitude about $0.0718$ on each trial space. At 64 panels its magnitude changes by about $0.017\%$ when the interior knots are shifted. The total boost rate changes by a factor of about $6.38$. Changing the knot locations changes the signed forcing and the inverse singular value while leaving the main geometric response of the unit multiplier close. Moving a reference-coincident packet knot raises the inner tensor enrichment from 104 to 107 at 32 panels. Holding the coincident knots fixed retains enrichment 104 and the same compact lapse rank as the regular trial space. The sign reversal persists in this dimension control.

At 64 and 96 regular panels the oriented area derivative per unit multiplier is $0.07185745$ and $0.07186345$, respectively. The forcing reverses sign between those refinements. Across all rows in the table, the other ten resolved singular directions contribute an inner boost rate between $-2.272\times10^{-4}$ and $-2.182\times10^{-4}$. The rate variation therefore comes almost entirely from the one direction with the small singular value. Dropping it from the solve for a fixed $C_1$ would leave its measured tangency forcing unresolved.

#### Continuum master derivatives on the later preservation rows

At 32 panels, differentiate the fixed momentum spline and the displacement spline of each chart with the independent master equation. Use the same smooth displacement reference in both charts before projection. The average-frame stage-5 contractions are $2.53190\times10^{-5}$ and $1.61594\times10^{-5}$ on the regular and shifted knots, respectively. The stage-6 contractions are $7.40969\times10^{-4}$ and $2.92071\times10^{-4}$. In both gauges the projected continuum spline derivative recovers the ADM contraction within $4\times10^{-30}$ after the inherited affine contribution is included. The full stage-5 derivative differs by about $1.34\%$ from the projected spline reference after removing the primary multiplier image. Evolving the analytic smooth packet before projection gives different contractions and leaves the smooth-state limit open.

To reproduce the multiplier comparisons, set `momentum` to the hexadecimal coefficients in the preceding section and use the same 42 working digits and Gauss order 20.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 32 64 96 --orders 20 --digits 42 \
  --compact-lapse --compare-boundary --fixed-charge --charge-transport --boost-spectrum \
  --output BOOST_REGULAR.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 32 64 --orders 20 --digits 42 \
  --compact-lapse --compare-boundary --fixed-charge --charge-transport --boost-spectrum \
  --radial-knot-shift 1/2 --output BOOST_SHIFTED.json
```

Repeat the shifted command at 32 panels with `--keep-coincident-knots` for the dimension control. To compare the later master rows, run each 32-panel case with `--compare-master --trace-rows`.

### Joint collar refinement of the energy and area tests

Keep the interface at $r=1$ and the collar half-width equal to $1/8$. For $n$ collar panels add the mirrored rational metric knots $1\pm j/(8n)$ for $j=1,\ldots,n$. Preserve the original reference and packet knots and the wall locations. Use the same degree-four metric space for the one-sided energy and area tests. At the interface the metric trace, radial trace derivative and energy are obtained from the same evaluation of $(H,B,K,D,rK')$,

$$\mathrm{tr}_{\partial}h=2K,\qquad
E=\frac{K+3D+3B-(H-rK')/2}{5}.$$

Use this trace in the corner kinetic term and in the signed area charge $Q_{B,f}=\kappa s_f(K+2\rho_f)$. Use the same derivative in the embedding Hessian. The momentum and compact lapse test spaces retain their prescribed bulk radii. This experiment refines the near-interface radial space with the harmonic sector, geometric charge laws, and cutoff held fixed. The charge anchor is computed once in the original unrefined ADM chart with the archived momentum spline and then imposed in each case.

Resolve the boost-sensitive singular direction with its physical orientation as in the preceding section. Record $\sigma$, the signed forcing $\beta=u^{\mathsf T}b$, and the coefficient $\beta/\sigma$ directly. Check that the two gauges reconstruct the oriented area rates and the prescribed six initial charges. Vary the compact interior packet resolution independently of the collar panel count.

For the smooth-packet comparison, evaluate both analytic initial master data before projecting their tensor amplitudes into the ADM chart. Project the seed to the affine primary surface at the six fixed initial charge values and the same flat initial frame data on both faces. This choice puts the state on both gauge sections for the initial comparison. Project the independently evaluated analytic time derivatives through the same tensor and lapse charts. Compare the actual stage-5 and stage-6 residuals with the master contractions and record the inherited affine correction and the size of the initial state projection. The difference probes the approximation of the smooth initial data and their evolution in this discrete ADM system.

Also include the exact smooth compact mode in the metric and derivative trial spaces. Evaluate the ordinary $s=r^2$ jets of $g=\Psi/r^3$ and $f=3\dot\Psi/(8r^3)$ analytically. The same radial formulas used for the splines then give the smooth displacement, the spatial momentum derivative, the lapse Hessian and the DeWitt velocity. Include the compact shift generated by $\dot\Psi$ and the compact lapse generated by $\Psi$ in their corresponding test spaces. All of these profiles vanish outside the analytic packet support. Keep the exact initial charge anchor in this enlarged calculation. This compares a projection into the ordinary spline chart with a chart that contains the smooth metric mode and its continuum constraint partners by construction.

Use quadrature panels near both zero-extension points whose sizes decrease geometrically. A pilot with Gauss order 20 and smooth packet cuts at spacing $1/32$ left a spatial proper-shift Ward defect of about $4.9\times10^{-6}$ at 16 interior panels, even though the analytic shift has compact support. With the graded panels, the defect is about $9.1\times10^{-26}$ at the same order. This refines the quadrature independently of the metric basis and the collar width. Values of individual evaluated smooth profiles and jets below the square of the working machine epsilon are rounded to zero before making exact dyadic products. Keep the flat frame condition in the smooth-packet preparation, since the primary projection on the average section alone can shift the initial coordinates away from the inner gauge section.

#### Fixed momentum and collar refinement

The table reports the dominant boost direction oriented toward positive outgoing boost rate. The two gauges agree in the shown digits. The original tangential charges remain $\pm0.0005396976345501952$ and the other initial charges vanish to working precision.

| Interior panels | Collar panels per side | Multiplier cutoff | $\sigma$ | Signed $\beta$ | $\beta/\sigma$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 1 | $10^{-8}$ | $5.88618\times10^{-7}$ | $4.61485\times10^{-8}$ | $0.0784015$ |
| 16 | 2 | $10^{-8}$ | $7.05010\times10^{-8}$ | $1.59249\times10^{-9}$ | $0.0225883$ |
| 16 | 4 | $10^{-9}$ | $6.16776\times10^{-9}$ | $-1.36028\times10^{-11}$ | $-0.00220547$ |
| 32 | 1 | $10^{-8}$ | $6.56236\times10^{-7}$ | $4.70635\times10^{-8}$ | $0.0717173$ |
| 32 | 2 | $10^{-8}$ | $7.08780\times10^{-8}$ | $1.52715\times10^{-9}$ | $0.0215461$ |
| 32 | 4 | $10^{-9}$ | $6.16777\times10^{-9}$ | $-1.37791\times10^{-11}$ | $-0.00223405$ |

At four collar panels the $10^{-8}$ threshold drops the weak direction at both interior resolutions, adds a second stage-2 row and gives a total inner boost rate of order $10^{-15}$. Keeping the direction restores the eleven resolved multipliers and gives total inner boost rates of $-5.38769\times10^{-5}$ and $-5.18230\times10^{-5}$ at 16 and 32 interior panels. The 16-panel result is identical at cutoffs $10^{-9}$ and $10^{-10}$. The oriented area response per unit weak multiplier remains about $0.07186$. The magnitude of $\beta/\sigma$ decreases on both collar sequences, with a sign change at four panels. At that resolution the two interior grids differ by about $1.3\%$ in the ratio. These results give evidence toward suppression of the fixed-momentum response as the collar mesh is refined. The limit of the ratio with the weak mode retained remains open.

#### Smooth master packet

At 16 interior panels and one collar panel, including the analytic mode and matching constraint directions leaves a negligible displacement correction in the flat-frame preparation. The relative momentum correction is $3.09\times10^{-5}$. In the average gauge the unnormalized stage-5 momentum residual is $6.43888\times10^{-7}$. Its expansion in the smooth master contraction, remaining derivative difference and inherited affine correction is $-6.45373\times10^{-7}-1.45332\times10^{-5}+1.58225\times10^{-5}$. The stage-6 displacement residual is $8.05661\times10^{-4}$, which agrees with the independent smooth master acceleration at the displayed precision. This agreement measures the action of the preservation row on the master derivative. The row still has a nonzero residual.

| Interior panels | Collar panels | Relative momentum preparation correction | $\beta/\sigma$ on the prepared smooth momentum | Stage-5 ADM residual | Stage-5 smooth master contraction | Stage-6 ADM and master |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 1 | $2.18635\times10^{-4}$ | $+4.47766$ | $1.05680\times10^{-5}$ | $+7.13760\times10^{-8}$ | $4.74174\times10^{-4}$ |
| 16 | 1 | $3.09343\times10^{-5}$ | $-7.83438$ | $6.43888\times10^{-7}$ | $-6.45373\times10^{-7}$ | $8.05661\times10^{-4}$ |
| 16 | 2 | $4.04618\times10^{-6}$ | $+0.370946$ | $1.01466\times10^{-6}$ | $-6.06566\times10^{-8}$ | $1.01708\times10^{-4}$ |
| 16 | 4 | $4.19270\times10^{-8}$ | $+0.0600211$ | $2.37587\times10^{-8}$ | $-3.04321\times10^{-10}$ | $3.47437\times10^{-7}$ |
| 32 | 2 | $3.68405\times10^{-7}$ | $+56.8949$ | $1.70680\times10^{-6}$ | $-2.32032\times10^{-6}$ | $1.30771\times10^{-4}$ |

The table uses average-frame raw normalization. The inner-frame comparisons agree on the boost ratio and reproduce their own stage-6 residuals with the independent master derivative. The 8-interior-panel comparison uses Gauss order 24. The 16- and 32-interior-panel comparisons use order 20. The four-panel collar uses multiplier cutoff $10^{-9}$. At 16 interior panels the stage-6 residual decreases along the collar sequence and remains resolved at four panels. The stage-5 residual grows at the intermediate collar and falls at four panels. The stage-5 comparison requires the affine inherited correction and a remaining derivative difference. The prepared smooth momentum has a much larger interior-grid dependence in its weak-mode forcing than the archived momentum. At the two-panel collar its ratio changes from $0.371$ to $56.9$ when the interior mesh goes from 16 to 32 panels. Its weak-mode limit remains open.

To reproduce the collar sequence, use the same `momentum` value from the preceding sections.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 16 32 --boundary-panels 1 2 4 \
  --orders 20 --digits 42 --compact-lapse --compare-boundary --fixed-charge \
  --charge-transport --boost-spectrum --output COLLAR_FIXED.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 16 32 --boundary-panels 4 \
  --orders 20 --digits 42 --compact-lapse --compare-boundary --fixed-charge \
  --charge-transport --boost-spectrum --multiplier-cutoff 1e-9 --output COLLAR_FOUR.json
```

Add `--smooth-initial --exact-smooth-lift --compare-master --trace-rows` to use the analytic packet and evaluate the later rows. Use the lower multiplier cutoff on the finest collar.

### Initial charge preparation in the preservation chain

Keep the same analytic compact packet, flat initial frames, charge anchor, and collar half-width $1/8$. Denote the bare analytic packet in the discrete ADM chart by $z_0$. Let $a$ insert the original initial charge vector and let $d$ be the subsequent affine primary projection correction. The prepared state is $z=z_0+a+d$. The two differences can be evaluated on the same time link without modifying its Hamiltonian or constraint rows.

Let $L$ be the retained multiplier-annihilating preservation parent, $D$ the ADM drift, $C$ the orthonormal inherited rows, and $b$ their affine right side. Write $w$ for the independent smooth master derivative in the same chart. The oriented raw residual is

$$
r=Lw+L(Dz_0-w)+LDa+LDd-LDC^{\mathsf T}(Cz-b).
$$

This measures the contribution from the evolution of the initial projection separately from the imposed charge vector and from the remaining analytic-packet comparison. The parent annihilates the covered multiplier image to working precision. The last term is the subsequent inherited-row subtraction. With $R=LD(1-C^{\mathsf T}C)$ the three state contributions after that subtraction are $Rz_0+LDC^{\mathsf T}b$, $Ra$, and $Rd$. All quantities use the same oriented parent, including when the individual diagnostic states do not lie on the inherited affine surface.

For the boost comparison, split the signed forcing of each retained mode using the same state vectors. For the oriented left singular direction $u$ of $C_1 F$, the terms are $-u^{\mathsf T}C_1Dz_0$, $-u^{\mathsf T}C_1Da$, and $-u^{\mathsf T}C_1Dd$. Test the reconstruction in both gauges, record the spectral gap at the multiplier cutoff, and compare the same mode as the radial grids change. Extend the collar sweep from four to eight panels with the weak mode retained.

#### Stage-5 preparation and inherited-row contributions

The independent smooth master velocity agrees with the bare ADM derivative on the stage-5 parent. The difference between the prepared ADM derivative and that master velocity comes from $LDd$ to the measured precision. The imposed charge term $LDa$ is negligible on this parent. The subsequent inherited-row subtraction removes most of the response to the preparation correction. For example, at 16 interior and two collar panels the unprojected response $LDd=1.07168\times10^{-6}$ becomes $Rd=5.35113\times10^{-9}$, about $0.53\%$ of the final residual. The bare packet evaluated with the inherited affine rows gives the remaining $1.00931\times10^{-6}$ at that resolution. The four-panel refinement at each interior resolution also reduces the raw residual compared with two panels. The finite-grid comparison does not establish a continuum rate.

| Interior panels | Collar panels | Raw stage-5 residual | Preparation $LDd$ before inherited rows | Preparation $Rd$ after inherited rows | Bare packet after inherited rows |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 2 | $1.01466\times10^{-6}$ | $1.07168\times10^{-6}$ | $5.35113\times10^{-9}$ | $1.00931\times10^{-6}$ |
| 16 | 4 | $2.37587\times10^{-8}$ | $2.39155\times10^{-8}$ | $5.95163\times10^{-11}$ | $2.36992\times10^{-8}$ |
| 16 | 8 | $4.51131\times10^{-12}$ | $4.51138\times10^{-12}$ | $5.60059\times10^{-15}$ | $4.50571\times10^{-12}$ |
| 32 | 2 | $1.70680\times10^{-6}$ | $9.49736\times10^{-5}$ | $1.81765\times10^{-9}$ | $1.70499\times10^{-6}$ |
| 32 | 4 | $4.61799\times10^{-9}$ | $-2.15230\times10^{-8}$ | $-2.07828\times10^{-11}$ | $4.63877\times10^{-9}$ |

The table uses the average-frame raw parent. The master acceleration reproduces the stage-6 residual on each gauge's parent. These contractions carry the local normalization of the parent and yield slightly different displayed magnitudes under changes of gauge. On the common inherited tangent the normalized total rows at both stages agree within $2.86\times10^{-35}$ on these links. The initial momentum preparation has no resolved contribution to the stage-6 displacement test. At 16 interior panels, the average-frame stage-6 residual decreases from $1.01708\times10^{-4}$ to $3.47437\times10^{-7}$ and then to $9.58248\times10^{-12}$ along the two-, four-, and eight-panel collar sequence. At a fixed four-panel collar, increasing from 16 to 32 interior panels gives a larger stage-6 residual, $2.11565\times10^{-6}$. The two refinements must be kept independent. The preservation chains still add a row at stage 8 on these grids.

Resolve the inherited subtraction in the orthonormal row blocks added at each stage. At 32 interior and two collar panels the primary block contributes $-9.49322\times10^{-5}$ to the subtraction on $d$, cancelling most of its direct $LDd=9.49736\times10^{-5}$. The stage-3 block adds $-3.95447\times10^{-8}$ to that subtraction. On the bare packet the primary block contributes $+9.49322\times10^{-5}$ and stage 3 contributes $-9.09092\times10^{-5}$. Together with the bare derivative $-2.32032\times10^{-6}$ and the smaller stage-1 contribution, these terms give the bare packet's residual in the table. Both gauges reproduce these contributions. This identifies the first inherited block after the primary treatment that materially changes the stage-5 response on this grid.

#### Weak boost multiplier on the refined collar

The directly archived momentum has $\beta/\sigma=-0.00295500$ at 16 interior and eight collar panels, from $-0.00220547$ at four collar panels. The eight-panel weak singular value is $5.42853\times10^{-10}$, with oriented area response $0.0718600346$ per unit multiplier. The contribution to the inner boost rate is $+2.12346545\times10^{-4}$ and the sum of the other retained directions is $-2.12360852\times10^{-4}$. The total $-1.43076\times10^{-8}$ therefore measures a cancellation across retained directions. Both frame gauges reproduce this result at cutoffs $10^{-11}$ and $10^{-12}$, with discarded singular values below $10^{-30}$ at the boost extraction step. At 32 interior panels the eight-panel ratio is $-0.00295501$ and the total rate is $-1.37698\times10^{-8}$ at cutoff $10^{-11}$ in both gauges. The increase in the magnitude of the weak-mode ratio from four to eight collar panels occurs on both interior grids.

The prepared smooth momentum contains a different weak forcing at the same initial charge vector. At 32 interior and two collar panels, its weak forcing splits into $-2.01571\times10^{-8}$ from the bare packet, $-6.93393\times10^{-11}$ from the imposed charge, and $+1.35516\times10^{-6}$ from the primary projection. It gives $\beta/\sigma=56.8949$. At 16 interior panels the smooth ratio along the two-, four-, and eight-panel collar sequence is $0.370946$, $0.0600211$, and $-0.00288738$. The final inner boost rate there is $-4.87362\times10^{-6}$ in both gauges. The smallest retained multiplier singular value through stage 8 on that grid exceeds $5.42\times10^{-10}$ and the largest discarded value is below $1.37\times10^{-29}$. The ratios and residuals measure different contractions of the prepared packet. The weak-mode limit remains open.

#### Test of an independent preparation

For an alternate initial state $z+\delta z$ at fixed $L,D,C,b$, the change in the stage-5 residual is $R\delta z$. A correction supported on the normal space of $C$ makes no change. If the alternate state preserves the inherited affine data, $C\delta z=0$ and the change is $LD\delta z$. This gives a check on the construction of alternate packets. Preserve the original charge vector and flat frames, fit the independent master momentum and its canonical pairing, and audit the master time derivative and weak-mode drive without using them as fit targets. Use both gauges with the same physical data and test the same retained ranks. Assess the stage-5 row on the resulting data before inferring a continuum obstruction.

#### Reproduction

Use the five-cell momentum archive value above, Gauss order 20 and 42 working digits. For the two- and four-panel collar set `--panels 16 32 --boundary-panels 2 4 --multiplier-cutoff 1e-10`.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 16 --boundary-panels 8 \
  --orders 20 --digits 42 --compact-lapse --compare-boundary --fixed-charge \
  --charge-transport --boost-spectrum --smooth-initial --exact-smooth-lift \
  --compare-master --trace-rows --multiplier-cutoff 1e-11 --multiplier-cutoff 1e-12 \
  --output COLLAR_EIGHT_SMOOTH.json
```

Omit the four smooth-packet and tracing flags for the archived momentum. The JSON includes `master_comparison.preparation` on the stage-5 and stage-6 rows. Within it, `inherited_by_stage` resolves the orthogonal inherited-row blocks in preservation order, starting with the primary block. The signed forcing components are reported in `drive_parts` for each singular direction.

### Origin of the stage-3 condition and an independent smooth packet

Keep the proper collar half-width $1/8$, the original six initial face charges, flat frames, and the three conserved oriented charge sums. The two smooth packets use the same support and operator normalization. Write $x=4r-2$ and $f=r^3\exp[1-1/(1-x^2)]$ on $1/4<r<3/4$, extended by zero. The original pair is $(\Psi,\dot\Psi)=(f,xf)$. The independent pair is $((1-x^2/2)f,(1-x^2)f)$. The two velocities are linearly independent since the original velocity vanishes at $r=1/2$ and the independent one does not. The metric and canonical momentum lifts, the analytic lapse and shift directions, and the master derivatives are all evaluated from the selected pair. Prepare each packet by inserting the same initial face-charge vector followed by the affine primary projection. The stage-3, stage-5 and stage-6 residuals and the boost forcing are held out of the preparation.

Let $C_{j-1}$ be the orthonormal rows inherited before stage $j$, with affine data $b_{j-1}$. Let $Q_j$ project onto the unresolved left directions of $C_{j-1}F$, with $F$ the multiplier flow. The raw ADM preservation block is

$$
Z_j=Q_j C_{j-1}D(I-C_{j-1}^{\mathsf T}C_{j-1}).
$$

Denote its new orthonormal rows by $E_j$ and put $W_j=(Z_j E_j^{\mathsf T})^+ Q_j$. The original affine preservation equation yields

$$
E_j z-e_j=W_j C_{j-1}D P_{j-1}(z),\qquad
P_{j-1}(z)=z-C_{j-1}^{\mathsf T}(C_{j-1}z-b_{j-1}),
$$

up to the measured defect from discarding numerical directions. The stage-3 term in the stage-5 subtraction is $-L_5 D E_3^{\mathsf T}(E_3z-e_3)$. Compute the norm of the difference from this expression and split the right side over each ADM drift term. The split uses the lapse projection of the original bulk and boundary Hessians, the shift cross terms, and the restored velocity in the kernel of the Legendre map. To resolve the lineage in the equations, substitute the corresponding homogeneous identities for $E_1$ and $E_2$, then express $C_0$ in the original charge, shift, kinetic-null, seam, frame and conserved-sum equations. The primary basis is reconstructed with the left inverse of the map from orthonormal to original rows. Individual group weights depend on this representation when the original equations are redundant. The total contribution is checked against the stage-5 trace in both gauges.

In the lapse tangent, let $K$ be the restricted ADM kinetic matrix, $M$ the metric–shift cross matrix and $S_0$ the bare shift-square coefficient in the Legendre transform. The shift equation before seam completion is

$$
-M^{\mathsf T}K^+p+\big(M^{\mathsf T}K^+M-S_0\big)N_{\rm shift}=0.
$$

Its seam completion adds the shift response of the allowed kinetic-null velocity. The `shift` rows in the ancestry trace denote this equation. The `bulk_shift` column instead denotes the shift-dependent term of the ADM Hamiltonian in the final derivative. This distinction allows bulk kinetic evolution of an inherited shift equation to be measured separately from explicit shift-dependent evolution.

#### ADM origin on the control grid

At 32 interior and two collar panels, the original packet's bare stage-3 contribution to stage 5 is $-9.0909230\times10^{-5}$. The final derivative producing it is the bulk kinetic term. In the original primary equations its largest contraction is the shift equation, $-1.0838745\times10^{-4}$. The face-charge equations contribute $+1.5113704\times10^{-5}$, the kinetic-null equations $+3.3969622\times10^{-6}$, the seam energy equation $-1.0127680\times10^{-6}$, and the seam flux equations $-1.9682407\times10^{-8}$. For the independent packet on the same grid, the bare stage-3 contribution is $+7.1671353\times10^{-10}$. Its shift, face-charge, kinetic-null and seam energy terms are individually larger than the sum. The packet changes the size of this contraction and uses the same ADM kinetic mechanism. The raw stage-5 residual decreases from $1.70680\times10^{-6}$ to $5.72542\times10^{-8}$ across these two packet-adapted spaces. The normalized stage-5 residual rises from $2.96885\times10^{-10}$ to $5.21087\times10^{-10}$. The cross-packet comparison is sensitive to row normalization.

#### Independent interior and collar refinements

| Interior panels | Collar panels | Raw stage 5 | Normalized stage 5 | Raw stage 6 | Normalized stage 6 | Weak forcing $\beta/\sigma$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 2 | $1.25018\times10^{-6}$ | $1.98302\times10^{-8}$ | $2.13322\times10^{-6}$ | $2.95134\times10^{-8}$ | $-0.538187$ |
| 16 | 4 | $2.72129\times10^{-8}$ | $8.64261\times10^{-10}$ | $6.23420\times10^{-9}$ | $4.51039\times10^{-11}$ | $-0.0746215$ |
| 16 | 8 | $5.13396\times10^{-12}$ | $1.55413\times10^{-13}$ | $1.64782\times10^{-13}$ | $5.05375\times10^{-16}$ | $-0.00303222$ |
| 32 | 2 | $5.72542\times10^{-8}$ | $5.21087\times10^{-10}$ | $6.27842\times10^{-6}$ | $1.00658\times10^{-7}$ | $-0.00671684$ |
| 32 | 4 | $1.24612\times10^{-9}$ | $3.94859\times10^{-11}$ | $2.27626\times10^{-8}$ | $1.64688\times10^{-10}$ | $-0.00610524$ |
| 32 | 8 | $2.25304\times10^{-13}$ | $6.82028\times10^{-15}$ | $6.23555\times10^{-13}$ | $1.91240\times10^{-15}$ | $-0.00295852$ |

The raw columns use the average-frame normalization. Collar refinement decreases the raw and normalized residuals at stages 5 and 6 on both interior grids. Doubling the interior panels at a fixed collar reduces stage 5 and increases the normalized stage-6 residual by factors from 3.41 to 3.78. In both gauges the independent master acceleration reproduces the raw stage-6 contraction in that gauge. At 16 interior and eight collar panels, increasing the Gauss order from 20 to 24 changes the reported stage-5 and stage-6 residuals and boost observables by less than $7\times10^{-16}$ in relative value in both frames. The chains add one row at stage 8. Closure and a common continuum limit remain open.

The initial momentum-sector tangential charges have opposite orientations and magnitude $5.396976345501952\times10^{-4}$. The time and boost charges vanish at the initial data. The primary projection preserves those six levels. The later test permits opposite signed face rates at fixed sums. At eight collar panels the weak singular value is about $5.42863\times10^{-10}$ and the oriented area response per unit multiplier is about $0.0718613$. The weak-mode contribution to the inner boost rate is $2.17899\times10^{-4}$ at 16 interior panels and $2.12603\times10^{-4}$ at 32. The total rates are $5.53567\times10^{-6}$ and $2.39996\times10^{-7}$. This fine-grid suppression of the total measures cancellation between the retained directions. The weak direction remains resolved and its limiting response remains open.

#### Reproduction

Use the same momentum archive, five cells, Gauss order 20 and 42 working digits. Reproduce the independent packet by adding `--smooth-profile even` to the smooth command above. Use `--panels 16 32 --boundary-panels 2 4 8 --multiplier-cutoff 1e-11` for the crossed refinements. The packet and its exact lift are held fixed across each independent refinement. The original-packet control uses its own adapted analytic lift. Read the original-equation trace under `master_comparison.stage3_origin` on the stage-5 row. Its three columns track the analytic packet, inserted charges and primary projection separately. The primary row blocks and the ADM action terms are checked independently against the reconstructed contribution. Compare the oriented raw preservation residual with the residual on the normalized new row. For the weak multiplier report its signed forcing divided by its singular value and compare the total inner boost-charge rate separately.

### Two smooth packets on one ADM trial space

Keep the preceding two analytic profiles and their compact support. Add the displacement, spatial force, lapse Hessian, kinetic velocity and proper shift columns for both profiles before normalizing the tensor chart. Project the compact spline lapses together with both analytic lapses against the original lapse equations. Retain both analytic shifts alongside the original shift tests. Assemble a single ADM drift and multiplier flow per grid. Evaluate the two packets by substituting their independently projected canonical data and master derivatives into that same link. The paired baseline calculation uses the same unenriched lapse prescription for both packets. Set the proper collar half-width to \(1/8\). Fix the initial time and boost charges to zero and the oriented tangential charges to \(\pm 5.396976345501952\times10^{-4}\), as computed from the original reference link.

For each frame let \(C_1\) contain the rows from the first preservation stage and let \(D,F\) denote the shared ADM drift and multiplier flow. A singular direction \(u\) of \(C_1 F\) has the same singular value \(\sigma\) and the same oriented boost overlap for both packets. Its forcing on packet \(z\) is \(\beta(z)=-u^{\mathsf T}C_1Dz\). The preparation uses the same initial affine primary constraints in both cases. At fixed grid, a change in \(\beta/\sigma\) therefore measures a change in prepared state data. The total boost rate also includes the other resolved multiplier contributions and the free drift. Compare it separately from the weak-direction contribution.

Use the original five-cell momentum archive with `--shared-smooth-lifts --smooth-initial --exact-smooth-lift`. Keep Gauss order 20, 42 working digits, a common multiplier cutoff \(10^{-12}\), and a common row cutoff \(10^{-6}\). Compare \((16,8),(32,8),(48,8)\) in the interior sequence and \((32,4),(32,8),(32,16)\) in the collar sequence, with each pair listing interior and collar panels. The interior spacings decrease without requiring every knot to be nested. The \((48,16)\) grid checks the joint refinement. Repeat \((16,8)\) at Gauss order 24 to control quadrature. Report the raw and normalized stage-5 momentum and stage-6 displacement residuals, the oriented \(\beta/\sigma\) and the total boost rate for both packets. Compare the average- and inner-frame row operators on their common inherited tangent. Measure the initial canonical momentum projection error independently of the displacement and master-derivative projections.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 32 --boundary-panels 16 \
  --orders 20 --digits 42 --compact-lapse --compare-boundary --fixed-charge \
  --charge-transport --boost-spectrum --smooth-initial --exact-smooth-lift \
  --shared-smooth-lifts --compare-master --trace-rows --multiplier-cutoff 1e-12 \
  --output SHARED_ADM_32_16.json
```

At \((32,4)\) the shared weak singular value is \(6.16791\times10^{-9}\). The two packets give \(\beta/\sigma=-0.00420126\) and \(-0.00380343\), respectively. At those panel counts the preceding packet-adapted links gave \(+0.0318509\) and \(-0.00610524\). The sign reversal for the original packet and the smaller cross-packet difference in the shared link quantify sensitivity to the trial space. The analytic profiles and target charges are common to both discretizations.

At \((32,8)\) the difference between the two packets' \(\beta/\sigma\) values is \(3.45\times10^{-7}\), from \(3.98\times10^{-4}\) at \((32,4)\). The row and multiplier ranks, rank gap reports, and oriented weak-mode overlap agree across packets in each gauge. The contraction of the prepared state sets the different forcings on the shared weak direction.

At \((32,16)\) the individual contributions to \(\beta/\sigma\) explain the agreement on the finest collar. Inserting the common initial charges gives \(-0.002955180006417\) for both packets. The subsequent primary projection contributes \(-1.29\times10^{-13}\) and \(-9.63\times10^{-14}\), respectively. The bare-packet terms are \(1.70\times10^{-17}\) and \(4.86\times10^{-21}\). Thus the two reported ratios differ by \(3.27\times10^{-14}\). The near equality arises from the response to the common charge vector, with corrections from each packet's preparation. The smallest retained singular value at stage 2 is about \(4.79\times10^{-11}\), above the common cutoff. The weak contribution to the inner boost rate remains about \(2.12\times10^{-4}\). The other retained multiplier directions nearly cancel this contribution, and the initial free-drift contribution to the boost rate vanishes.

The trial-space projection of the original packet's canonical momentum has relative errors of \(7.12\%\), \(1.36\%\), and \(0.546\%\) along the eight-panel collar sequence as the interior count increases from 16 to 32 to 48. The independent packet gives \(1.43\%\), \(0.383\%\), and \(0.230\%\). The direct master derivative lifts and the initial metric have substantially smaller projection errors. The finite-grid preservation residuals describe the prepared states in the shared trial space, with the remaining error in the evaluation of the initial continuum momentum measured separately.

#### Shared-space grid comparisons

The table uses the average-frame raw normalization. The `smooth` row is the original packet and `even` is the independent packet. The boost rate is the inner face rate with the unresolved free multiplier directions quotiented out.

| Interior panels | Collar panels | Packet | Raw stage 5 | Normalized stage 5 | Raw stage 6 | Normalized stage 6 | Weak forcing $\beta/\sigma$ | Total boost rate |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 8 | even | $5.59738\times10^{-12}$ | $1.69441\times10^{-13}$ | $5.53351\times10^{-12}$ | $1.69709\times10^{-14}$ | $-0.003039088$ | $6.02960\times10^{-6}$ |
| 16 | 8 | smooth | $7.72528\times10^{-12}$ | $2.33856\times10^{-13}$ | $9.72802\times10^{-12}$ | $2.98352\times10^{-14}$ | $-0.002839220$ | $-8.33335\times10^{-6}$ |
| 32 | 4 | even | $3.34360\times10^{-10}$ | $9.83982\times10^{-12}$ | $1.59269\times10^{-7}$ | $1.15369\times10^{-9}$ | $-0.003803435$ | $6.09586\times10^{-5}$ |
| 32 | 4 | smooth | $4.55764\times10^{-10}$ | $1.34126\times10^{-11}$ | $2.53726\times10^{-7}$ | $1.83790\times10^{-9}$ | $-0.004201256$ | $8.95473\times10^{-5}$ |
| 32 | 8 | even | $6.38608\times10^{-14}$ | $1.93316\times10^{-15}$ | $4.38360\times10^{-12}$ | $1.34442\times10^{-14}$ | $-0.002956128$ | $6.79320\times10^{-8}$ |
| 32 | 8 | smooth | $8.46704\times10^{-14}$ | $2.56310\times10^{-15}$ | $6.98305\times10^{-12}$ | $2.14166\times10^{-14}$ | $-0.002956474$ | $9.27426\times10^{-8}$ |
| 32 | 16 | even | $1.13841\times10^{-21}$ | $3.16513\times10^{-23}$ | $1.15767\times10^{-20}$ | $1.48993\times10^{-23}$ | $-0.002955180$ | $6.91736\times10^{-15}$ |
| 32 | 16 | smooth | $1.50336\times10^{-21}$ | $4.17979\times10^{-23}$ | $1.84413\times10^{-20}$ | $2.37340\times10^{-23}$ | $-0.002955180$ | $9.26506\times10^{-15}$ |
| 48 | 8 | even | $5.44658\times10^{-13}$ | $1.64876\times10^{-14}$ | $1.09288\times10^{-11}$ | $3.35179\times10^{-14}$ | $-0.002947000$ | $-5.88017\times10^{-7}$ |
| 48 | 8 | smooth | $9.64363\times10^{-14}$ | $2.91927\times10^{-15}$ | $1.85058\times10^{-11}$ | $5.67562\times10^{-14}$ | $-0.002953906$ | $-9.17710\times10^{-8}$ |
| 48 | 16 | even | $9.68626\times10^{-21}$ | $2.69307\times10^{-22}$ | $2.89153\times10^{-20}$ | $3.72141\times10^{-23}$ | $-0.002955180$ | $-5.92816\times10^{-14}$ |
| 48 | 16 | smooth | $1.43953\times10^{-21}$ | $4.00231\times10^{-23}$ | $4.89625\times10^{-20}$ | $6.30151\times10^{-23}$ | $-0.002955180$ | $-8.49651\times10^{-15}$ |

Across both gauges and all grids, the initial-charge preparation error is at most \(2.44\times10^{-35}\). The largest norm of the difference between the normalized stage-5 or stage-6 rows, transported onto the common inherited tangent, is \(3.59\times10^{-34}\). For each grid the two packets have the same row and multiplier ranks through stage 8 in each gauge.

At fixed eight-panel collar resolution, both normalized residuals decrease from 16 to 32 interior panels and increase from 32 to 48. For the original packet the last increase is a factor of 1.14 at stage 5 and 2.65 at stage 6. For the independent packet these factors are 8.53 and 2.49. The initial momentum projection errors decrease across the same refinements. The weak forcing is much more stable across those interior grids than the total boost rate. The total changes sign between 32 and 48 panels for both packets.

At 32 interior panels, collar refinement decreases both residuals from four through 16 panels. The joint \((48,16)\) checks put both normalized residuals below \(3\times10^{-22}\). Increasing the interior resolution at fixed 16-panel collar still increases the stage-6 residual for both packets and the stage-5 residual for the independent packet. The weak forcing ratio is close to \(-0.00295518\) on both finest-collar grids. The total inner boost rate there has magnitude below \(6\times10^{-14}\) and changes sign under interior refinement. The small net rate and the resolved weak contribution therefore have different sensitivities at these resolutions. The chains still add one row at stage 8. Closure and the continuum limits remain open.

At 16 interior and eight collar panels, Gauss orders 20 and 24 agree within relative $2\times10^{-16}$ in the reported raw and normalized residuals, weak singular value, weak forcing ratio, and total boost rate for both packets and frames. This check keeps the spatial grid and packet definitions fixed.

### Analytic canonical momenta in the shared tensor chart

Use the same two packets, half-width \(1/8\), and reference charge vector. The metric-velocity lift is already in the shared space. Add the lowered canonical momentum as another tensor column for each profile before constructing the common tensor Gram matrix. For \(s=r^2\) let \(r^3 f(s)=3\dot\Psi(r)/8\) and denote derivatives with respect to \(s\) by primes. The momentum amplitudes and the radial derivatives required by the tensor action are

\[
(a,b,c,d)=\left(\frac{sf}{6},-\frac{sf}{12},\frac{s(2s f'+7f)}{12},\frac{sf}{12}\right),\qquad
(r\partial_r c,r\partial_r d)=\left(\frac{s(7f+11s f'+2s^2 f'')}{6},\frac{s(f+s f')}{6}\right).
\]

The two strong momentum equations, \(\partial_r a+(2a-2c-6b)/r=0\) and \(\partial_r b+(3b+c-2d)/r=0\), hold identically for this form. The master coupling is \(r^3f\). Both columns have compact support in the inner ball and vanish throughout the collar. This lift changes the shared variational chart and can change the physical Hamiltonian matrices that it induces. Keep the preceding metric columns, lapse and shift prescriptions, rank cutoffs and initial charge reference. Compare with the original shared-space control at matching grid parameters.

Compute eight weak master-momentum moments and the continuum bulk pairing by quadrature on the analytic fields. The pairing uses the ADM radial weight \((4/5)r^2\) and angular weights \((1,12,2,12)\). Compare these references with the tensor projection, the lapse-restricted phase space, and the charge-constrained primary data in each frame transported to native coordinates. For the displacement and momentum initial-data columns \(z_1,z_2\), the bulk pairing is \(q_1^{\mathsf T}p_2-p_1^{\mathsf T}q_2\). Normalize its absolute error by the product of the continuum field and momentum norms. Normalize the moment error by the norm of the continuum moment vector. Check the affine primary residual and initial charges independently of these errors.

For an independent normalization check, integrate \((3/10)\Psi\dot\Psi\) directly in the master description. Use \((3/10)r^{3+2k}(1-r^2)^3\dot\Psi\) for the eight probe moments with \(k=0,\ldots,7\). The two continuum pairings are approximately \(4.855959530781529\times10^{-4}\) and \(1.314398145361280\times10^{-3}\) for `smooth` and `even` respectively.

Add `--analytic-momentum-lifts` to the shared-space reproduction command. In the JSON, `analytic_momentum` compares the tensor and lapse stages with the analytic reference. The two `*_phase_audit` objects report the corresponding test on the primary data. Follow the stage-5 momentum and stage-6 displacement residuals and the weak and total boost rates with the same rank thresholds as above.

For the original packet with eight collar panels, adding the analytic momenta reduces the relative tensor momentum error from \(7.12\%\) and \(1.36\%\) at 16 and 32 interior panels to about \(2\times10^{-43}\) on both grids. The physical moment and pairing tests remain small after imposing the lapse and primary equations. The normalized stage-5 residual decreases from \(4.22\times10^{-18}\) to \(9.00\times10^{-19}\) along this interior refinement, while stage 6 increases from \(1.10\times10^{-15}\) to \(2.67\times10^{-15}\). Both gauges reproduce these values. At \((16,8)\) the independent master rates recover the raw residuals to absolute differences of about \(4\times10^{-31}\) and \(6\times10^{-27}\) at stages 5 and 6. The remaining residuals occur with the analytic initial momentum represented and are consistent with the action of the finite-grid preservation rows on the master derivatives.

For the independent packet, increasing the interior resolution from 16 to 32 at fixed eight-panel collar lowers the normalized stage-5 residual from \(3.84\times10^{-37}\) to \(2.33\times10^{-38}\). The stage-6 residual grows from \(2.30\times10^{-16}\) to \(1.63\times10^{-15}\) in both gauges.

At fixed 16-panel collar resolution, the original packet's weak boost forcing ratio is \(-0.002955180006417\) to the displayed digits on both interior grids. The projected total inner boost rate changes from \(-3.65\times10^{-19}\) at 32 interior panels to \(+9.48\times10^{-20}\) at 48 in both gauges. In the original shared chart these totals were \(+9.27\times10^{-15}\) and \(-8.50\times10^{-15}\). The new totals have smaller magnitude and retain the sign sensitivity to interior resolution.

#### Momentum-enriched grid comparisons

Use Gauss order 20, 42 working digits, multiplier cutoff \(10^{-12}\), and row cutoff \(10^{-6}\). The raw columns use the average-frame row normalization. The total boost column projects out the charge-rate image of the unresolved multipliers at the stated cutoff.

| Interior panels | Collar panels | Packet | Raw stage 5 | Normalized stage 5 | Raw stage 6 | Normalized stage 6 | Projected total boost rate |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 16 | 8 | even | $1.26890\times10^{-35}$ | $3.84115\times10^{-37}$ | $7.48671\times10^{-14}$ | $2.29613\times10^{-16}$ | $1.44834\times10^{-26}$ |
| 16 | 8 | smooth | $1.39276\times10^{-16}$ | $4.21608\times10^{-18}$ | $3.58121\times10^{-13}$ | $1.09834\times10^{-15}$ | $-6.84651\times10^{-11}$ |
| 32 | 8 | even | $7.70232\times10^{-37}$ | $2.33161\times10^{-38}$ | $5.31813\times10^{-13}$ | $1.63104\times10^{-15}$ | $6.52207\times10^{-27}$ |
| 32 | 8 | smooth | $2.97439\times10^{-17}$ | $9.00393\times10^{-19}$ | $8.70035\times10^{-13}$ | $2.66834\times10^{-15}$ | $-1.46184\times10^{-11}$ |
| 32 | 16 | even | $8.27628\times10^{-35}$ | $2.30105\times10^{-36}$ | $1.40774\times10^{-21}$ | $1.81178\times10^{-24}$ | $8.16518\times10^{-26}$ |
| 32 | 16 | smooth | $1.31119\times10^{-25}$ | $3.64551\times10^{-27}$ | $2.30330\times10^{-21}$ | $2.96437\times10^{-24}$ | $-3.64738\times10^{-19}$ |
| 48 | 16 | even | $2.69430\times10^{-38}$ | $7.49094\times10^{-40}$ | $3.15932\times10^{-21}$ | $4.06607\times10^{-24}$ | $8.80313\times10^{-27}$ |
| 48 | 16 | smooth | $3.40831\times10^{-26}$ | $9.47612\times10^{-28}$ | $6.84898\times10^{-21}$ | $8.81469\times10^{-24}$ | $9.48090\times10^{-20}$ |

Across all four grids the relative tensor momentum projection error stays below \(2.18\times10^{-43}\). After primary preparation the normalized pairing and relative probe errors stay below \(4.74\times10^{-29}\) and \(4.60\times10^{-29}\), respectively. The fixed initial-charge error is below \(2.48\times10^{-35}\). The normalized row differences between gauges on the common inherited tangent are below \(9.30\times10^{-35}\) at stages 5 and 6. The ranks and multiplier gaps match between packets and the two gauges reproduce the refinement trends.

At 32 interior panels, increasing the collar resolution from eight to 16 decreases the normalized stage-6 residual by about nine orders of magnitude for each packet. The smaller stage-5 residual of the original packet follows this collar suppression. The independent packet's stage-5 residual rises from \(2.33\times10^{-38}\) to \(2.30\times10^{-36}\). Increasing the interior resolution from 32 to 48 at fixed 16-panel collar decreases stage 5 in both packets and increases stage 6 by factors of 2.97 and 2.24 for the original and independent packets respectively. The large suppression under collar refinement and the subsequent growth under interior refinement leave a common continuum limit open.

The weak multiplier contributes about \(+2.12\times10^{-4}\) to the inner boost rate on the finest collar for both packets. The independent packet's projected total there has magnitude at most \(8.2\times10^{-26}\) on the tested interiors. Its small magnitude is within the scale of the unresolved unit-multiplier response. The two preservation chains still add one row at stage 8 on each grid. Terminal closure remains open.

#### Working-precision control

Repeat the `even` packet at \((16,8)\) with 52 decimal digits, Gauss order 20, and the same rank cutoffs. Use the same shared tensor chart and propagate both gauges through stage 6. The normalized stage-5 residual changes from \(3.84115\times10^{-37}\) to \(3.84256\times10^{-37}\). The stage-6 residual stays at \(2.29613\times10^{-16}\) to the displayed digits. The 52-digit stage-5 raw residual has a contribution of \(-7.43\times10^{-35}\) from the bare packet and \(+8.70\times10^{-35}\) from the common charges after the inherited-row subtraction. This cancellation is visible at both precisions. The shift Ward defects also stay near \(7.84\times10^{-29}\) for the lapse and \(4.06\times10^{-25}\) for the spatial form across the precision change. An independent quadrature refinement at fixed grid is needed to interpret the remaining response at these scales.

The projected total boost rate changes from \(1.45\times10^{-26}\) to \(1.78\times10^{-26}\) in the precision control. The norm of the boost response to unit motion in the unresolved multiplier space is about \(7.3\times10^{-24}\). A physical statement about a boost drift at the scale of the projected total requires control of those multiplier directions in addition to the retained weak mode.

#### Sensitivity of the projected boost rate

🟢 [Done] Check the same signed difference on the charge and area rows. Let $F$ denote the multiplier flow, $C$ the inherited tangency rows and $N$ an orthonormal basis for the discarded right subspace of $CF$ at the declared cutoff. Write $Q$ for the charge rows and $A$ for the eight seam observables. With zero-based indices, $b=(Q_5-Q_2)/2$ and $a=(A_7-A_6)/2$. The seam equations require $b=a$ on allowed motions. The sign of $b$ is opposite to the inner rate when the oriented sum is fixed. For the particular velocity $v$ and unresolved coefficients $z$,

$$
b(v+FNz)=bv+(bFN)z,\qquad
\min_{z:\,b(v+FNz)=0}\|z\|_2=\frac{|bv|}{\|bFN\|_2}.
$$

For nonzero gain, equality in Cauchy–Schwarz gives the minimum along $(bFN)^T$. A zero gain leaves a nonzero rate unchanged. If the projected rate already vanishes, the required norm is zero. This is a sensitivity diagnostic in the chosen multiplier coordinates. Additional equations may restrict $z$, and a discarded singular direction may still have nonzero tangency error.

The archived order-20, 42-digit runs give the following minimum norms from the saved charge rates and unit responses. Both gauges agree to the precision shown.

| Interior | Collar | smooth | even |
|---:|---:|---:|---:|
| 16 | 8 | $9.43\times10^{12}$ | $1.99\times10^{-3}$ |
| 32 | 8 | $1.06\times10^{12}$ | $4.72\times10^{-4}$ |
| 32 | 16 | $3.29\times10^{3}$ | $7.36\times10^{-4}$ |
| 48 | 16 | $1.64\times10^{6}$ | $1.52\times10^{-1}$ |

To reproduce the table from each frame's `*_transported_rates`, divide the absolute half-difference of `charge_rate[5]` and `charge_rate[2]` by `boost_rate_balance.free_response`. The corresponding half-difference of `seam_rate[7]` and `seam_rate[6]` agrees on the packet at the saved precision for `smooth` and to within $9\times10^{-37}$ for `even`. Values calculated from rounded output cannot resolve smaller defects. The small `even` thresholds motivate checking allowed multiplier amplitudes. No bound on those amplitudes follows from this table.

🟢 [Done] Add `--charge-reference 20 52` to freeze the charge preparation at Gauss order 20 and 52 digits during an independent sweep. Without that option the original link regenerates the six targets at each run's quadrature and precision. All published order-20, 42-digit comparisons above used a common reference within that series. The optional control removes a potential confound when varying those inputs. The report records the reference order, digits and both target columns under `charge_reference`.

#### Fixed-charge quadrature sweep

Use the same two packets, the same half-width $1/8$, and the same five-cell base mesh. Prepare all six initial face charges at Gauss order 20 and 52 decimal digits. During preservation keep the three oriented sums fixed and evolve the face differences. For each link assembly change only its Gauss order within a fixed pair of interior and collar panel counts. Keep the chart and primary cutoffs at $10^{-10}$, the multiplier cutoff at $10^{-12}$, and the new-row cutoff at $10^{-6}$. Use the archived frozen momentum coefficients in the definition of `momentum` above.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3.10 -B experiments/einstein_compact_link_precision.py \
  --momentum-hex="$momentum" --cells 5 --panels 16 --boundary-panels 8 \
  --orders 20 24 28 --digits 52 --charge-reference 20 52 \
  --compact-lapse --compare-boundary --fixed-charge --charge-transport \
  --boost-spectrum --smooth-initial --exact-smooth-lift --shared-smooth-lifts \
  --analytic-momentum-lifts --compare-master --max-stage 6 \
  --multiplier-cutoff 1e-12 --output ADM_QUADRATURE_16_8.json
```

For the second grid use `--panels 32 --boundary-panels 16 --output ADM_QUADRATURE_32_16.json`. The stage limit runs the same preservation equations without tracing every action term. Compare the absolute changes from orders 20 to 24 and 24 to 28 in each gauge. The `packet_ward_defect` and `free_ward_defect` in `boost_rate_balance` evaluate $|(b-a)v|$ and $\|(b-a)FN\|_2$ at stage 2 before rounding the report values.

🟢 [Done] Evaluate both wave packets in the average and inner frames at all three orders on both grids. The prepared initial charge error is below $1.80\times10^{-52}$ in all cases. The stage-1 to stage-6 cumulative ranks are $(150,151,152,153,154,155)$ in every run. The retained multiplier ranks are $(9,11,11,11,11,11)$. The maximum discarded multiplier value or bound is $3.81\times10^{-29}$ and the smallest retained value or bound is $4.79\times10^{-11}$. One new row still enters at stage 6. The numerical checkpoint stores the common charge target, both frames' raw and normalized residuals, rank gaps, and both boost Ward defects. [Numerical data](../../experiments/checkpoints/adm-fixed-charge-quadrature-52.json)

The table reports the average-frame results for the momentum component at stage 5 and the displacement component at stage 6, using unit-normalized preservation rows. The two frames agree for stage 6 at the recorded precision. For stage 5 their largest relative difference is $1.55\times10^{-5}$, on the smallest signal. The raw stage-6 norms use frame-local equations and differ by at most $1.06\times10^{-6}$ relative.

| Interior and collar panels | Packet | Stage | Order 20 | Order 24 | Order 28 |
| --- | --- | ---: | ---: | ---: | ---: |
| $(16,8)$ | smooth | 5 | $4.21608\times10^{-18}$ | $4.21608\times10^{-18}$ | $4.21608\times10^{-18}$ |
| $(16,8)$ | smooth | 6 | $1.09834\times10^{-15}$ | $1.09834\times10^{-15}$ | $1.09834\times10^{-15}$ |
| $(16,8)$ | even | 5 | $3.84256\times10^{-37}$ | $6.35073\times10^{-42}$ | $1.67849\times10^{-47}$ |
| $(16,8)$ | even | 6 | $2.29613\times10^{-16}$ | $2.29613\times10^{-16}$ | $2.29613\times10^{-16}$ |
| $(32,16)$ | smooth | 5 | $3.64551\times10^{-27}$ | $3.64551\times10^{-27}$ | $3.64551\times10^{-27}$ |
| $(32,16)$ | smooth | 6 | $2.96437\times10^{-24}$ | $2.96437\times10^{-24}$ | $2.96437\times10^{-24}$ |
| $(32,16)$ | even | 5 | $2.30092\times10^{-36}$ | $1.72537\times10^{-42}$ | $5.23136\times10^{-49}$ |
| $(32,16)$ | even | 6 | $1.81178\times10^{-24}$ | $1.81178\times10^{-24}$ | $1.81178\times10^{-24}$ |

The original packet's stage-5 residual and both stage-6 residuals stabilize at nonzero values on each fixed grid. On $(32,16)$ the last quadrature change of the normalized stage-6 residual is $5.20\times10^{-38}$ for `smooth` and $1.03\times10^{-37}$ for `even`. The independent packet's stage-5 residual shrinks by about ten orders on $(16,8)$ and twelve orders on $(32,16)$. The raw stage-5 residual shrinks as well. The spatial shift Ward residual falls from $4.06\times10^{-25}$ to $2.32\times10^{-37}$ on $(16,8)$ and from $5.33\times10^{-25}$ to $9.86\times10^{-37}$ on $(32,16)$. The smaller stage-5 residual seen in the precision-only comparison was sensitive to quadrature.

Write $B=bv$ for the outer-minus-inner half-difference of the projected boost charge rates. Write $G=\|bFN\|_2$ for the gain of the discarded multiplier subspace at stage 2. The table gives the average-frame values. The two packets share the same gain on each link. Between frames the projected rates agree within $2.66\times10^{-9}$ relative and the gains within $4.84\times10^{-6}$ relative.

| Interior and collar panels | Packet | Quantity | Order 20 | Order 24 | Order 28 |
| --- | --- | --- | ---: | ---: | ---: |
| $(16,8)$ | smooth | Projected rate | $+6.84651\times10^{-11}$ | $+6.84651\times10^{-11}$ | $+6.84651\times10^{-11}$ |
| $(16,8)$ | even | Projected rate | $-1.77869\times10^{-26}$ | $-1.25063\times10^{-32}$ | $+5.65980\times10^{-39}$ |
| $(16,8)$ | both | Unresolved gain | $7.26285\times10^{-24}$ | $1.40150\times10^{-30}$ | $1.75289\times10^{-35}$ |
| $(32,16)$ | smooth | Projected rate | $+3.64738\times10^{-19}$ | $+3.64749\times10^{-19}$ | $+3.64749\times10^{-19}$ |
| $(32,16)$ | even | Projected rate | $-4.65359\times10^{-26}$ | $+3.93545\times10^{-32}$ | $-3.22323\times10^{-38}$ |
| $(32,16)$ | both | Unresolved gain | $1.10871\times10^{-22}$ | $9.55177\times10^{-29}$ | $5.10108\times10^{-35}$ |

The weakest retained multiplier is stable at $\sigma=5.42864\times10^{-10}$ on $(16,8)$ and $4.79319\times10^{-11}$ on $(32,16)$. Its signed contribution to $B$ is about $-2.12364\times10^{-4}$ on both meshes. The projected sum for `smooth` is much smaller and stabilizes at each fixed grid. Its last absolute quadrature change is about $10^{-26}$ on $(16,8)$ and $1.03\times10^{-29}$ on $(32,16)$. The `even` rate decreases in magnitude and changes sign on each grid. The gain decreases by more than eleven orders on $(16,8)$ and twelve orders on $(32,16)$. The charge and area response rows approach agreement on the discarded subspace. The defect $\|(b-a)FN\|_2$ falls from $2.17\times10^{-32}$ to $3.99\times10^{-44}$ on $(16,8)$, and from $2.69\times10^{-32}$ to $1.21\times10^{-44}$ on $(32,16)$.

The projected `even` values at order 28 have magnitude below $G$ and would require coefficient norms of about $3.23\times10^{-4}$ and $6.32\times10^{-4}$, respectively, to cancel in the stage-2 discarded space. The physical multiplier amplitudes require the remaining preservation conditions. These finite-grid gains therefore cannot fix the boost sign. The two-grid decrease of the resolved stage-6 residual exceeds the measured quadrature variation. Independent interior and collar changes are required to assign that decrease to either refinement.

#### Boost tangency along the preservation chain

🟢 [Done] Add `--track-boost` to the fixed-charge transport calculation. At stage $j$ use the inherited row set $C_j$, before appending the next relations. Write $D$ for the Hamiltonian drift and $F$ for the multiplier flow with orthonormal columns in the frame coordinates. The solve uses the retained left span of $M_j=C_jF$ from the preservation step. It gives the least-norm multiplier correction for the retained equations and the velocity $v_j=Dz+F\lambda_j$ at the prepared phase point $z$. With $N_j$ an orthonormal frame for the discarded right space, the report evaluates

$$
\|C_j v_j\|_2,\quad \|C_j FN_j\|_F,\quad b v_j,\quad
\|bFN_j\|_2,\quad |(b-a)v_j|,\quad \|(b-a)FN_j\|_2 .
$$

The two component entries in `boost_tangency.packets` refer to the displacement and momentum columns of the selected initial phase, in that order. The Frobenius norm measures how closely the discarded subspace is tangent to the stored rows. The packet tangency defect measures how closely the particular velocity is tangent. The gain and the cancellation norm use the orthonormal multiplier coordinates of each frame and depend on the declared cutoff and inherited rows. These diagnostics do not give a bound on physical multiplier amplitudes. In particular, a sign obtained before the chain closes remains conditional on the remaining preservation equations.

If a correction $FN_j w$ could remove the packet tangency defect at stage $j$, it would require $\|w\|_2\geq \|C_jv_j\|_2/\|C_jFN_j\|_F$. This follows from the operator norm bound by the Frobenius norm and is a necessary condition in the chosen coordinates. It is independent of the separate minimum norm needed to alter the boost rate. When a prepared packet fails tangency, the projected charge rate may also disagree with the rate calculated from the corner area, even with a small response on the discarded space. Report both defects before assigning a physical interpretation to the projected rate.

Use the fixed-charge command above with `--track-boost --max-stage 8`. Compare $(16,8)$ with $(32,8)$ for the first interior change, $(32,8)$ with $(32,16)$ for the collar, and $(32,16)$ with $(48,16)$ for a second interior change. Compare Gauss orders 24 and 28 at 52 digits on the new meshes, and repeat order 28 at 62 digits on $(48,16)$. Keep `--charge-reference 20 52` when changing the working precision.

##### First crossed refinement at fixed collar

At 52 digits, increasing the interior panels from 16 to 32 at fixed collar count 8 increases the normalized stage-6 displacement residual for both packets. At fixed 32 interior panels, increasing the collar count from 8 to 16 lowers it for both packets. Gauss orders 24 and 28 and both gauges reproduce the stable values shown. The raw stage-6 residuals have the same direction of change.

| Interior and collar panels | Smooth, stage 5 | Smooth, stage 6 | Even, stage 6 |
| --- | ---: | ---: | ---: |
| $(16,8)$ | $4.21608\times10^{-18}$ | $1.09834\times10^{-15}$ | $2.29613\times10^{-16}$ |
| $(32,8)$ | $9.00393\times10^{-19}$ | $2.66834\times10^{-15}$ | $1.63104\times10^{-15}$ |
| $(32,16)$ | $3.64551\times10^{-27}$ | $2.96437\times10^{-24}$ | $1.81178\times10^{-24}$ |
| $(48,16)$ | $9.47612\times10^{-28}$ | $8.81469\times10^{-24}$ | $4.06607\times10^{-24}$ |

For the even packet on $(32,8)$, the stage-5 residual decreases from $1.44611\times10^{-44}$ to $5.65605\times10^{-49}$ at orders 24 and 28. The raw stage-5 residual also decreases. The signed stage-2 projected boost changes from $+4.81237\times10^{-33}$ to $-3.94606\times10^{-39}$. The stage-8 projected boost stabilizes near $-1.60764\times10^{-15}$, where the magnitude of the tangency defect is $5.80\times10^{-16}$ and the charge versus corner-area defect is $8.56\times10^{-17}$.

On $(32,8)$ the smooth momentum has projected boost rates $+1.46184\times10^{-11}$ at stage 2, $-1.23410\times10^{-15}$ at stage 5 and $-6.62640\times10^{-15}$ at stage 8, at both orders. The retained multiplier rank stays at 11 from stage 2 through stage 8. At stage 8 the unresolved boost gain falls from $6.69\times10^{-35}$ to $3.48\times10^{-41}$ between orders 24 and 28. This gain applies to both packets. At both orders the smooth packet tangency defect is $1.95\times10^{-15}$ and its charge versus corner-area defect is $2.52\times10^{-16}$. Its common-coordinate stage-8 spans differ by at most $6.03\times10^{-41}$, and the affine offsets by at most $9.24\times10^{-50}$. Stage 8 adds a further row in both gauges for both packets. The common partial constraint chain therefore has yet to validate a physical boost rate. [Numerical data](../../experiments/checkpoints/adm-fixed-charge-crossed-refinement.json)

##### Interior refinement with sixteen collar panels

For the smooth packet, increasing the interior count from 32 to 48 at fixed collar count 16 reduces stage 5 from $3.64551\times10^{-27}$ to $9.47612\times10^{-28}$ and increases stage 6 from $2.96437\times10^{-24}$ to $8.81469\times10^{-24}$. Both gauges reproduce these values. At $(48,16)$ the absolute stage-5 difference between Gauss orders 24 and 28 is within the precision of the recorded values, and the stage-6 result agrees at all displayed digits. Increasing the working precision from 52 to 62 digits at order 28 reproduces both values. The raw stage-6 residual for the smooth packet is approximately $6.84898\times10^{-21}$. Contracting the independently projected smooth master acceleration with the same preservation row reproduces it to roughly $2.74\times10^{-44}$ in the average frame at order 28. This localizes the discrepancy to the action of the discrete preservation equations on the independently evolved data.

For the smooth momentum at $(48,16)$, the signed boost changes from $-9.48088\times10^{-20}$ at stage 2 to $+6.11978\times10^{-24}$ at stage 5 and $-3.05496\times10^{-23}$ at stage 8. Increasing the working precision reproduces these rates. At stage 8 the boost gain of unresolved multipliers changes from $1.15\times10^{-37}$ at order 24 to $8.34\times10^{-44}$ at order 28. The 62-digit value at order 28 agrees within $4.0\times10^{-4}$ relative in the average frame. The normalized packet tangency defect and charge versus corner-area defect remain $9.42\times10^{-24}$ and $2.11\times10^{-24}$ respectively. These finite-grid values leave the continuum boost open.

For the even packet, stage 6 grows by a factor of $2.24$ when raising the interior count from 32 to 48 at fixed collar resolution and agrees across the quadrature and precision checks at the displayed digits. At $(48,16)$, its stage-5 residual is sensitive to both numerical controls. The average-frame values are $1.99\times10^{-45}$ at order 24 and 52 digits, $6.96\times10^{-50}$ at order 28 and 52 digits, and $2.69\times10^{-51}$ at order 28 and 62 digits. Its projected stage-8 rate changes sign from $-2.49\times10^{-24}$ on $(32,16)$ to $+2.58\times10^{-24}$ on $(48,16)$. On the finer mesh the tangency defect is $6.63\times10^{-25}$ and the charge versus corner-area defect is $1.45\times10^{-25}$.

The full checkpoint contains 12 packet preparations and 24 eight-stage sequences. All use the same six charge targets, with preparation error at most $1.43\times10^{-51}$. The cumulative row ranks are $(150,151,152,153,154,155,156,157)$, and the multiplier ranks are $(9,11,11,11,11,11,11,11)$. Across the runs the discarded multiplier bound or value is at most $2.38\times10^{-35}$ and the smallest retained bound or value is at least $4.79\times10^{-11}$. At stage 8 the common-coordinate span and affine offset differences are at most $6.03\times10^{-41}$ and $9.24\times10^{-50}$ respectively. The additional stage-8 row persists despite this agreement. [Full checkpoint](../../experiments/checkpoints/adm-fixed-charge-crossed-refinement.json)

🟢 [Done] Trace the inherited combination that produces stage 6 to the lapse, shift and junction tests in the ADM action. Compare independently refined trial and test spaces on the two fixed smooth packets. [Stage-six tests](#stage-six-origin-and-independent-collar-multiplier-tests)

##### Stage-six origin and independent collar multiplier tests

Use the five-cell base mesh with 16 packet panels and eight tensor panels on each half of the collar. Keep the proper half-width $1/8$, the two analytic packets, the six initial charge targets at order 20 and 52 digits, and the existing rank cutoffs. Assemble the comparison at Gauss order 28 and 52 digits. Hold the bulk and seam action, tensor chart, and original multiplier rows fixed when adding test functions. The enlarged lapse space changes the pullback used to impose the scalar constraint. The enlarged shift space adds momentum tests with both face fluxes and junction equations retained.

Recover the multiplier-annihilating parent of the added stage-six row. For each earlier stage let $C_j$ contain the inherited orthonormal rows and let $A_j$ be the recorded left lift from the preservation construction. The new block has the form $A_j C_j D(I-C_j^\mathsf{T}C_j)$ for Hamiltonian drift $D$. Traverse these identities back to the original primary rows. The initial span uses a least-squares lift to the declared raw rows, including the oriented face charges, shift equations, kinetic kernel, flux and energy matching, relative frame, shift momenta, frame gauge, and conserved charge sums. Use the same lift on the affine-projected ADM velocity and on the independent master acceleration. As the raw rows are redundant, the group contractions describe this particular lift. Their sum reconstructs the signed contraction in each frame.

For the original joined primary rows $P$ and the response $R$ to the allowed Legendre-null velocity, the rows used in this lift are $P+RS$ with $S=-R^+P$ on the retained seam-active direction. The implementation preserves the original row indices through this dressing. Each recorded primary group thus refers to its stated ADM equation evaluated with the same reconstructed seam velocity. The shift group denotes the shift constraint from varying the Hamiltonian in the explicit shift coordinate. Flux matching includes both radial and tangential momentum; energy matching and the six charge equations also contain the signed geometrical corner terms. The frame gauge and the fixed charge sums are kept separate from these groups.

The lapse rows enter through the tangent embedding $T$ of the configuration space. Measure the coarse and compact lapse equations on the independent master velocity and record the component of the master force discarded by the lapse pullback, along with its contraction by $T^\mathsf{T}$. This locates the lapse projection separately from the primary-row decomposition. The sphere's induced-metric and charge equations use exact traces at $r=1$ and stay fixed while the collar tests change.

Use $s=r^2$. On each side of the sphere, clamp lapse tests through two derivatives and shift tests through one derivative at both ends of the support. In the quartic spline control, use $C^2$ lapse splines and $C^1$ shift splines, with nodes on the fixed collar tensor mesh. The count for the lapse denotes two or four subpanels. The count for each shift denotes one or two subpanels. In the tensor chart of the link, for lapse smearing $u$ the four coefficient functions are

$$
(-12u'-4su'',\,2u,\,4u',\,4u''),
$$

and for tangential and radial shift smearings $f$ and $g$ the functions are

$$
(2g,\,2f,\,2f'+2g,\,4g').
$$

All primes are $s$ derivatives. This gives polynomial degree at most four and the required continuity for the fixed tensor trial space. The degree-six single lapse bubble is a separate control whose Hessian may require projection. The degree-four shift bubble spans the same one-panel proper space as the quartic spline control.

For a separate junction comparison, bisect only the collar cell adjacent to the sphere on each side. In these two cells, enrich either the radial tensor component $h$ or the mixed component $b$, the respective traces used in the two momentum fluxes. Write $s_*$ for the midpoint in $r$ expressed in the $s$ coordinate. Append the four powers of the oriented distance from $s_*$ on the sphere side of the midpoint, rescaled to unit value at the sphere and extended by zero towards the bulk. Keep the other tensor components, ADM multipliers, and exact induced-metric and charge equations unchanged. The enriched component also enters the other action terms that depend on it. The primary ancestry audit in these runs separates the radial and tangential matching rows and the individual face charges.

Run the [fixed-charge command](#fixed-charge-quadrature-sweep) with `--orders 28 --stage6-origin`. Add `--collar-multiplier lapse 1` or `--collar-multiplier lapse 2` for the nested lapse spaces. Use `--collar-multiplier radial 2` and `--collar-multiplier tangential 2` in separate runs. To reproduce a single polynomial bubble on either half use `--collar-test-basis polynomial` with count 1. Record the rank and common-coordinate affine comparison at the end of the chain before evaluating changes of the residual.

Run the separate junction cases with `--junction-flux-trial radial` and `--junction-flux-trial tangential`, keeping the original multiplier spaces.

On the baseline smooth packet, the average-frame raw residual is $3.58121\times10^{-13}$. The original flux-matching rows contribute $+4.95979\times10^{-13}$ and the six oriented face-charge rows contribute $-1.37840\times10^{-13}$. The shift equations contribute $-2.66287\times10^{-17}$, the energy-matching equation contributes $+8.16928\times10^{-18}$, and the kinetic kernel contributes $+3.74853\times10^{-19}$. The ancestry sum reconstructs the direct contraction within $6.51\times10^{-52}$. The inner gauge reproduces the attribution to the precision of its local raw normalization. Contracting the independent smooth master acceleration with the same parent differs from the ADM contraction by about $1.01\times10^{-39}$.

The baseline even packet gives a raw residual of $7.48671\times10^{-14}$ in the average gauge, with $+1.81934\times10^{-13}$ from flux matching and $-1.07040\times10^{-13}$ from the face-charge rows. In the explicit junction refinements, the radial flux-matching term dominates the tangential one in the smooth packet. For radial trial enrichment the terms are $+1.53954\times10^{-13}$ and $+1.57590\times10^{-15}$ respectively. For tangential trial enrichment they are $+8.97769\times10^{-13}$ and $-2.13612\times10^{-16}$. The two area charge rows largely cancel in this coefficient convention. Their contributions in the tangential trial are about $-6.70483\times10^{-10}$ and $+6.70526\times10^{-10}$. Keeping both terms is important for reconstructing the much smaller total.

The degree-six lapse bubble makes the norm of the shift-square cancellation defect $8.23\times10^{-16}$, compared with $5.34\times10^{-42}$ on the baseline. Its projected Hessian therefore changes the gauge test well beyond the roundoff and quadrature scale seen in the matched calculation. Stop this optional control at assembly. Use the quartic lapse spline sequences for the preservation comparison.

For the quartic lapse sequence, the coarse lapse rank grows from 13 to 15 to 23. The normalized residual grows by about $1.16\times10^{-5}$ and $9.56\times10^{-5}$ relative to the baseline at the two levels, for both packets. The raw residual also increases. The smooth baseline master force has a component of norm $38.28$ normal to the lapse tangent. Its pullback by $T^\mathsf{T}$ is about $10^{-52}$, and the independently evaluated master velocity obeys the coarse lapse equations within $1.55\times10^{-40}$. These tests distinguish the scalar constraint projection from the contribution of the reconstructed primary equations to the stage-six contraction.

The separate radial and tangential shift sequences leave the normalized residual unchanged to the reported digits for each packet in both gauges. For the two-subpanel shift tests, the added tensor image error is below $8\times10^{-53}$ on either face, and the norm of its contraction with the spatial action is below $2.10\times10^{-47}$. Both normalized residuals are therefore insensitive to these tested proper shift additions at fixed tensor space. The raw contraction changes with row normalization.

| Multiplier test space | Smooth stage six | Even stage six |
| --- | ---: | ---: |
| Baseline | $1.09833514\times10^{-15}$ | $2.29612578\times10^{-16}$ |
| Lapse, two subpanels | $1.09834790\times10^{-15}$ | $2.29615246\times10^{-16}$ |
| Lapse, four subpanels | $1.09844010\times10^{-15}$ | $2.29634522\times10^{-16}$ |
| Radial shift, one or two subpanels | $1.09833514\times10^{-15}$ | $2.29612578\times10^{-16}$ |
| Tangential shift, one or two subpanels | $1.09833514\times10^{-15}$ | $2.29612578\times10^{-16}$ |
| Junction trial, radial component | $8.59713841\times10^{-15}$ | $5.37512341\times10^{-15}$ |
| Junction trial, mixed component | $3.32211864\times10^{-15}$ | $1.69250812\times10^{-15}$ |

The radial junction trial raises the normalized residuals by factors of 7.83 and 23.41. The raw smooth residual decreases from $3.58121\times10^{-13}$ to $1.91823\times10^{-13}$, while the raw even residual increases from $7.48671\times10^{-14}$ to $1.19932\times10^{-13}$. The stage-six row norm for the average-frame smooth contraction drops from about 326 to 22.3, and the retained multiplier rank increases from 11 to 15 at stages 2 through 6. In the mixed trial the retained rank stays at 11 and the normalized residuals increase by factors of 3.02 and 7.37. The raw residuals increase too. In both trials the radial flux-matching contribution remains the larger of the two flux contributions for both packets.

All nine compatible spaces were evaluated for both packets in both gauges. The initial charge preparation error is at most $4.48\times10^{-53}$. In the common coordinates, the stage-six row-space defect is at most $2.85\times10^{-43}$ and the affine offset difference is at most $3.42\times10^{-52}$. A further row is added at stage 6 in every compatible case. The two gauges reproduce the displayed normalized residuals, and the independent master acceleration reproduces the ADM contraction within $1.01\times10^{-39}$ throughout. The comparison keeps the base tensor mesh and physical collar fixed, with local enrichment in the two junction trials. The continuum behavior remains open. [Numerical checkpoint](../../experiments/checkpoints/adm-stage-six-multiplier-refinements.json)

🟢 [Done] Classify the four extra retained multiplier directions at stage 2 in the original lapse, momentum and charge equations. Check the independent master displacement and momentum probes and the sensitivity of the preservation chain. [Multiplier classification](#classifying-the-stage-two-multiplier-increment)

##### Classifying the stage-two multiplier increment

Reassemble the baseline and radial junction trials at 16 interior panels, eight collar panels, Gauss order 28, and a proper half-width of $1/8$. Use the saved six charge targets for both packets. Put the extra radial knot in both quadrature rules. The weighted tensor samples define the embedding of the original trial space in the refined space. Pull this map back through both lapse tangents and use the same isometry on metric and canonical momentum coordinates. Carry the frame, charge and explicit shift coordinates unchanged. Check the isometry, the two lapse maps and the full tangent embedding before comparing the multiplier spaces.

Let $C_0$ be the primary row basis, $C_1$ the basis after stage 1, and $F$ the orthonormal multiplier flow in each gauge. Use the stage-two right space of $C_1F$ restricted to $\ker(C_0F)$. This isolates the directions fixed at stage 2. Compare the embedded baseline increment with the refined increment in a common native phase chart. Within the refined increment, take the coefficient directions whose native velocities are orthogonal to the embedded baseline increment. Measure their overlap and diagonalize the Gram matrix of their stage-two response. This defines four labelled directions when the increments have dimensions two and six and their overlap has rank two. The order of the four directions is by increasing response singular value.

For a direction $w$ in that quotient, trace the direct response $F w$ to the original lapse pullbacks, raw and null-velocity-corrected momentum equations, signed face charges and geometric fluxes. Resolve its canonical generator in the original dressed rows with the same seam-active Legendre velocity removed. Report the minimum-norm coefficients of each family and their reconstruction error. Also differentiate the primary equations in the direction $F w$. The lift from stage 1 maps those rates to the stage-two tangency condition. Decompose this lift into the original primary groups and verify that their sum reproduces the response. The original rows are redundant, so the grouped decompositions refer to these specified lifts. This is a test of a direction on the partially constrained system through stage 6. Its relation to a gauge generator of the terminal system requires the remaining preservation equations.

Test the two independent master displacement profiles and two canonical momentum profiles at the same flat endpoints. Use the sampled master field and the eight weak momentum moments. Measure how much each prepared packet changes when projected to the affine constraints with the individual initial charges and frame data held fixed. Test the rank of the four master amplitudes on the remaining tangent and solve with those amplitudes fixed as a separate check. Compare the independent master acceleration with the stage-six contraction.

As a sensitivity control, withhold one extra coefficient direction at a time and then all four, rebuilding the preservation chain on the same refined action each time. Also start with the four withheld and restore one direction at a time. Record the added row count and both cumulative and new-row residuals. Withholding changes the preservation equations themselves. The change at stage 6 measures the sensitivity of the whole chain and can move incompatibilities to earlier stages.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_junction_multiplier_modes.py --output ADM_JUNCTION_MODES.json
```

The common phase embedding has isometry defect $7.72\times10^{-49}$, and the coarse and compact lapse intertwiners have defects $2.24\times10^{-49}$ and $1.28\times10^{-46}$. The baseline and refined primary multiplier ranks are both nine. Their stage-two increments have dimensions two and six. The overlap has rank two, with singular values $0.05603$ and $0.99954$. One baseline direction therefore rotates substantially in the refined space. The four labelled directions give an orthogonal complement to the projected baseline increment in the declared phase metric. They describe a quotient at this mesh and gauge prescription.

The four response singular values are $0.07874$, $0.83641$, $0.99999676$ and $0.99999688$. Both gauges resolve the same values. All four directions satisfy the primary tangency equations to within $1.19\times10^{-43}$ and the original coarse and compact lapse conditions to within $2.09\times10^{-52}$. In the differentiated-primary lift, the kinetic-null momentum equations give the dominant response for each direction. Their norms are $0.07903$, $0.83432$, $0.99999676$ and $0.99999687$. Direction 2 also has a visible shift contribution of norm $0.02757$ and a flux-matching contribution of norm $0.00182$. Directions 1 and 2 carry the larger relative energy and boost charge rates, with zero oriented common charges at the working accuracy. The energies and boost rates of the two faces occur with opposite signs.

The canonical-generator decomposition gives a separate classification. The entries below are norms of the generated velocity contributions for a unit direction. Group contributions can overlap, so the norms need not sum to one. The six face-charge rows give generator contributions below $7.1\times10^{-45}$, while the time and boost charges respond to the generated motion. The minimum-norm lift reconstructs the velocities within $4.64\times10^{-53}$. In the common native coordinates the two four-dimensional spans differ by $2.60\times10^{-43}$, with the individual axes agreeing up to signs.

| Direction | Shift generator | Kinetic-null momentum generator | Flux-matching generator |
| ---: | ---: | ---: | ---: |
| 1 | $0.99645$ | $0.07898$ | $0.00875$ |
| 2 | $0.36370$ | $0.87702$ | $0.33958$ |
| 3 | $1.73\times10^{-4}$ | $1.00000$ | $3.55\times10^{-5}$ |
| 4 | $4.80\times10^{-4}$ | $1.00000$ | $4.61\times10^{-4}$ |

Each direction moves the sampled master displacement, with norms between $0.0148$ and $0.1983$ for unit multiplier velocity. The eight master momentum moment rates have norms below $4.2\times10^{-57}$ before the Hamiltonian drift. They can change after applying that drift, by up to $4.64\times10^{-8}$ for unit multiplier velocity. The full refined chain with fixed endpoints still admits four independent master amplitudes after stage 6. On projection onto the affine equations, the two displacement profiles change by at most $2.27\times10^{-12}$ relative and the momentum moments by at most $5.1\times10^{-21}$ relative. Fixing all four amplitudes in addition to the six individual charges and flat frames gives a constraint residual below $4.34\times10^{-54}$. These statements concern the two tested profiles and their weak momentum moments through the six recorded stages.

The full refined stage-six row contracts with each extra direction through its parent with magnitude below $2.1\times10^{-59}$. With all multipliers retained, the two normalized displacement residuals are $8.59714\times10^{-15}$ and $5.37512\times10^{-15}$. The independently projected master accelerations reproduce the normalized ADM contractions within $2.17\times10^{-43}$. Withholding one direction adds a second row at stage 2 and exposes a momentum residual already at that stage. By stage 6, the momentum residuals range from $4.54\times10^{-9}$ to $1.37\times10^{-8}$, with the largest response when withholding direction 1. Each single removal raises both displacement residuals. Withholding all four gives five new rows at stage 2, a momentum residual of about $4.97\times10^{-9}$ there, and smaller stage-six displacement residuals of $2.28\times10^{-15}$ and $4.04\times10^{-15}$. The extra earlier equations remain incompatible with the original packets. The displacement-only decrease in this last comparison comes with a different chain and a momentum defect.

Restoring each extra direction alone gives four new rows at stage 2, with momentum residuals from $6.04\times10^{-12}$ to $2.20\times10^{-10}$. The stage-six momentum residuals are $4.90\times10^{-9}$, $2.56\times10^{-8}$, $1.27\times10^{-8}$ and $2.04\times10^{-8}$ for directions 1 through 4, respectively, to the precision shown for both packets. Both gauges reproduce the ranks and these residuals. The controls show that the four directions act through the inherited preservation equations. The larger refined displacement residual cannot be assigned to a single independently added term on the full stage-six row. [Numerical checkpoint](../../experiments/checkpoints/adm-junction-multiplier-directions.json)

##### Coupled radial junction refinement

Keep the proper half-width $1/8$, the two analytic master packets, their six initial face charges and their flat endpoint frames. Keep 16 interior panels and eight coarse collar panels. Subdivide only the cell adjacent to the seam on each face into two or four pieces. Use the same four-piece Gauss partition for every trial, including the baseline and the earlier radial-only enrichment. The split in the tensor space applies to the radial coefficient and the companion tensor components. Use the resulting configuration tangent and its cotangent for the ADM kinetic form and Legendre map, so the canonical momentum has the corresponding radial resolution. The two-piece tensor-only control retains the old lapse and shift tests.

In $s=r^2$, write the four tensor components in terms of regular spline coefficients $A,B,C,D$ as
$$
(h,b,c,d)=(sA+B+2sC+s^2D,\,(B+sC)/2,\,sA-B/2,\,B/2).
$$
The lapse Hessian maps a smearing $u$ into coefficient functions
$$
(-12u'-4su'',\,2u,\,4u',\,4u'').
$$
The shift gradient for tangential and radial smearings $f,g$ maps into
$$
(2g,\,2f,\,2f'+2g,\,4g').
$$
Here the primes denote $s$-derivatives. On each split cell use quartic $C^2$ lapse tests and quartic $C^1$ shift tests. Clamping $u,u',u''$ and $f,f',g,g'$ at the ends makes their tensor images proper local variations with vanishing seam jets for the smearing. All four coefficient functions of each image are representable in the piecewise quartic tensor space. Check this with the weighted tensor samples and verify the contractions of each added shift against the lapse and spatial forms. The compact master profiles and their analytic lifts vanish on the subdivided cells. There the raw metric and shift components have degree at most 12 in $r$. The largest degree in the local quadratic integrands is 26, from the $r^2$ kinetic weight. Gauss order 14 already integrates these local polynomial terms in exact arithmetic. The comparison uses order 28 on the full domain to retain the earlier control of the compact interior profiles.

The weighted tensor embedding $J$ gives the common configuration coordinates before lapse restriction. If $T_0,T_f$ are the orthonormal lapse tangents, the native tensor map is $T_f^T J T_0$ on both canonical slots. A new lapse test can remove coarse directions. Restrict to the kernel of $(1-T_fT_f^T)JT_0$ to compare the inherited data and verify the canonical pairing there. Keep old explicit shifts and their conjugate momenta in order and append zero to the new slots in the embedding.

In each gauge, fix the baseline stage-two direction as the left singular vector of minimum overlap from the original radial-only control. Project that same native direction onto each new stage-two increment. Report the norm surviving the lapse projection separately from the norm in the refined multiplier span. Compare the displacement and the eight weak momentum moments on the two prepared states. Also solve the inherited affine equations through stage 5 for a common state at fixed endpoints and fixed master amplitudes. On the resulting tangent, solve for all eight weak momentum moments simultaneously in both charts. Record the affine defect and evaluate both stage-six rows on the common states in addition to evaluating them on their separately prepared packets. Follow the independently reconstructed master acceleration in each chain.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_coupled_junction.py --variant paired4 --output ADM_COUPLED.json
```

The two-piece matched trial adds two lapse tests and 16 shift tests across the two faces. The four-piece trial adds ten and 40. The relative tensor image errors stay below $9\times10^{-53}$. The added shift contractions with the lapse and spatial forms stay below $3.2\times10^{-47}$ and $4.4\times10^{-45}$ in absolute norm. The kinetic-null dimension changes from 14 in the baseline and tensor-only control to 16 and 24 in the two matched trials. The resolved stage-two multiplier rank of both matched trials is 11 in both gauges, as in the baseline. The radial-only control gives 15.

The table records the displacement residuals at stage 6 for the average-frame calculation at 52 digits. The inner frame reproduces the normalized values shown. The raw residual is the norm before the new preservation row is normalized and depends on the frame's row parametrization.

| Junction trial | Smooth packet, raw | Even packet, raw | Smooth packet, normalized | Even packet, normalized |
| --- | ---: | ---: | ---: | ---: |
| Baseline | $3.58\times10^{-13}$ | $7.49\times10^{-14}$ | $1.10\times10^{-15}$ | $2.30\times10^{-16}$ |
| Radial component only | $1.92\times10^{-13}$ | $1.20\times10^{-13}$ | $8.60\times10^{-15}$ | $5.38\times10^{-15}$ |
| Two-piece tensor | $1.03\times10^{-14}$ | $2.17\times10^{-15}$ | $1.50\times10^{-17}$ | $3.14\times10^{-18}$ |
| Two-piece matched | $1.03\times10^{-14}$ | $2.17\times10^{-15}$ | $1.51\times10^{-17}$ | $3.16\times10^{-18}$ |
| Four-piece matched | $2.61\times10^{-17}$ | $5.50\times10^{-18}$ | $1.45\times10^{-20}$ | $3.06\times10^{-21}$ |

The two-piece tensor-only and matched results differ by less than one percent in the normalized displacement residuals. Both raw residuals decrease by about 35 from the baseline to the two-piece matched trial and by about 395 on the next split. Both normalized residuals decrease by about 73 and then by about $10^3$. The smooth packet's normalized stage-five momentum residual decreases from $4.22\times10^{-18}$ in the baseline to $1.86\times10^{-19}$ and $6.97\times10^{-22}$ on the paired meshes. These comparisons are on one fixed interior grid and collar width.

The selected baseline direction has overlap $0.05603$ in the radial-only control. The two-piece tensor-only and matched trials give $0.70750$ and $0.70753$. The four-piece matched trial gives $0.50079$ while its stage-six residual continues to decrease. The norm surviving the lapse projection exceeds $0.9999993$ on both matched trials. The resolved multiplier subspace rotates farther from the baseline anchor between the two matched trials.

The minimum-norm canonical lift identifies a shift contribution of norm $0.930$ in the radial-only projection and a flux-matching contribution of approximately one in the two matched projections. This calculation resolves the projected generator in the original dressed primary equations after removing the seam-active null velocity. Each matched generator couples to the stage-six parent by less than $5\times10^{-59}$ in the average gauge. The change appears in the inherited constraint chain. All four master amplitudes remain independently accessible at fixed endpoints through stage 6. At four pieces, projection to the affine constraints changes the sampled displacement profiles by at most $8.7\times10^{-17}$ relative and the eight momentum moments by at most $1.2\times10^{-21}$ relative. The bulk canonical pairing changes by $1.41\times10^{-26}$ in absolute value. The independent master acceleration reproduces both normalized stage-six displacement contractions within $4.3\times10^{-42}$ at four pieces.

Matching all eight weak momentum moments on the common inherited tangent adds six independent conditions beyond the four fixed master amplitudes. In both gauges of the four-piece trial it restores the moments to within $7.6\times10^{-36}$ while leaving the normalized stage-six displacement contractions at the values in the table. The combined inherited equations on the momentum columns retain defects of $6.85\times10^{-21}$ and $3.88\times10^{-21}$, respectively, compared with less than $1.0\times10^{-49}$ on those columns at two pieces. The displacement columns satisfy the combined equations to within $1.4\times10^{-44}$. The momentum defect concerns the common inherited comparison. The separately prepared four-piece chart still admits the four fixed master amplitudes through stage 6 at its own flat endpoints.

The common inherited momentum defect is investigated below. [Numerical checkpoint](../../experiments/checkpoints/adm-coupled-junction-refinement.json)

##### Rank and source of the common momentum defect

Map the coarse and refined preservation rows to the same native phase coordinates in each frame. Include the common lapse normals, both endpoint equations, the two sampled master displacement amplitudes and all eight weak master momentum moments in both charts. Use the previous analytic packets and the same six initial charges. Denote the stacked equations through stage 5 by $A x=b$ and use the prepared packet $x_0$ as the reference. Fit $A\delta x=b-Ax_0$ so the compatibility check uses the original affine equations before any rescaling of their right sides.

Keep the multiplier and preservation thresholds fixed in the separate ADM replays. Sweep only the rank threshold of the joint affine solve. For an active orthonormal right basis $V$, determine its left image from $AV$. Project off both the active right basis and the left image before testing rank at a lower threshold. This determines weak independent directions on the quotient after elimination of the resolved columns. An orthogonal residual $r=A\delta x-(b-Ax_0)$ gives a candidate left witness $r/\|r\|$. Check its contraction with the full $A$ and with each group of the original affine sources. A defect that can be reduced by retaining weak directions requires a rank explanation. A source contraction in a certified left null direction gives an incompatibility on the declared common chart.

The common-state fit first imposes the lapse normals, endpoint data, master displacement amplitudes and weak momentum moments. It then fits the inherited equations on their tangent, starting at $10^{-10}$ and resolving the weak quotient at $10^{-18}$ subject to a working-precision floor. The retained rows are projected back to the static tangent before applying the correction. The output records the joint ranks and the residual before and after the additional directions are resolved.

As a separate check, hold the endpoint and master rows fixed first and add the two sets of preservation rows in order. This locates the first newly imposed block with a defect without trading it against the endpoint or moment rows. Cross the fixed-width four-piece tensor and paired tests at 16 and 32 interior panels. The four-piece local support is the same proper interval of width $1/64$ per face throughout the comparison.

At 16 interior panels the four-piece joint rank changes from 211 to 212 between $10^{-14}$ and $10^{-16}$ in both frames. The additional singular scale after eliminating the strong directions is $7.2637\times10^{-16}$. The motion of the two prepared momentum columns required by the corrected endpoint-fixed fit has norms $9.43\times10^{-6}$ and $5.34\times10^{-6}$ in the phase chart. The inherited momentum residuals drop from $6.85\times10^{-21}$ and $3.88\times10^{-21}$ to $1.37\times10^{-48}$ and $6.99\times10^{-49}$. The stage-six displacement residuals retain the values in the paired-refinement table with all eight weak master momentum moments held fixed.

At the original cutoff the residual covector is supported chiefly on the coarse and refined primary blocks. In the smooth momentum column their residual norms are $3.06\times10^{-21}$ and $6.12\times10^{-21}$. The common lapse normals supply essentially the full signed source contraction in both momentum columns. This identifies the common-lapse condition as the source driving the weak combination of primary rows. With the fixed data imposed first, the ordered solve reaches rank 212 at $10^{-10}$ on its projected blocks and resolves both momentum columns with all preservation rows through stage 5.

Lift this residual covector to the original dressed primary equations using the minimum-norm coefficient map for each face pair. In both frames its coarse primary covector receives face-charge and flux-matching contributions of norm $0.938$ and $0.519$. The refined contributions are $0.938$ and $0.519$ to the same precision. The two groups partly cancel in the signed momentum contraction. For the smooth column on the refined side, the contributions are $1.10\times10^{-20}$ and $-5.55\times10^{-21}$. The shift covector is smaller, with norm $0.0410$. The group norms refer to this specified lift of the common residual covector.

The prepared packet also supplies a separate check of the original stage-five ADM equation. Its signed normalized contraction in the smooth momentum column has magnitude $4.2161\times10^{-18}$ for the baseline and $6.9692\times10^{-22}$ for the paired four-piece trial. The independently projected master derivative reproduces the smooth values in both frames. The pullback through the earlier preservation rows has its largest terms in the oriented corner-area charges, followed by radial flux matching. These terms nearly cancel. The even packet's small stage-five signal is sensitive to the cancellation in this decomposition.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_momentum.py --variant paired4 \
  --trace-primary --trace-stage 5 --output ADM_COMMON_MOMENTUM.json
```

##### Fixed-width comparison at 16 and 32 interior panels

The four-piece tensor-only and matched trials use identical tensor knots. The tensor-only trial retains the inherited lapse and shift spaces. The table gives normalized stage-six displacement residuals from the prepared packets at Gauss order 28 and 52 decimal digits. Both frames reproduce the values shown.

| Interior panels | Junction trial | Smooth packet | Even packet |
| ---: | --- | ---: | ---: |
| 16 | Baseline | $1.10\times10^{-15}$ | $2.30\times10^{-16}$ |
| 16 | Four-piece tensor | $1.44\times10^{-20}$ | $3.03\times10^{-21}$ |
| 16 | Four-piece matched | $1.45\times10^{-20}$ | $3.06\times10^{-21}$ |
| 32 | Baseline | $2.67\times10^{-15}$ | $1.63\times10^{-15}$ |
| 32 | Four-piece tensor | $3.48\times10^{-20}$ | $2.13\times10^{-20}$ |
| 32 | Four-piece matched | $3.52\times10^{-20}$ | $2.15\times10^{-20}$ |

On the 32-panel interior, the matched junction reduces each normalized displacement residual by about $7.6\times10^4$ relative to that grid's baseline. The raw residuals before row normalization also decrease by about $1.4\times10^4$. At either interior resolution, the tensor-only trial reproduces the matched stage-six result within one percent. Going from 16 to 32 interior panels raises the matched residuals by factors of 2.42 and 7.02, with almost the same factors in the tensor-only trials. The local four-piece tensor space reduces the residual on both grids, while the residual still changes with interior resolution.

The 32-panel paired trial repeats the joint rank change from 211 to 212 in both frames, with an additional singular scale of $6.934\times10^{-16}$. The two momentum defects decrease from $1.80\times10^{-21}$ and $4.07\times10^{-21}$ to $3.41\times10^{-50}$ and $8.81\times10^{-51}$ in the average frame, with the same scale of decrease in the inner frame. The ordered solve with the fixed data imposed first reaches the same rank at $10^{-10}$. The tensor-only controls at both resolutions have stable joint rank 174 and momentum residuals below $1.2\times10^{-50}$ over the same threshold sweep. The common rank issue accompanies the matched lapse restriction, and the reduction of the stage-six displacement residual is already present in the tensor trial.

At 32 panels the paired trial retains rank four for the master displacement and momentum amplitudes at fixed endpoints through stage 6. Projecting the separate prepared packets to the affine constraints changes the displacement profiles and weak momentum moments by at most $2.10\times10^{-16}$ and $2.44\times10^{-22}$ relative. The bulk canonical pairing changes by $4.31\times10^{-26}$ in absolute norm. The independent master acceleration reproduces the 32-panel paired stage-six contractions in both frames to within $6.1\times10^{-43}$.

The separate 32-panel replays add a row at each of stages 7 and 8. On the paired prepared packets the normalized momentum residuals at stage 7 are $1.83\times10^{-21}$ and $3.16\times10^{-22}$. The stage-eight displacement residuals are $6.60\times10^{-20}$ and $4.01\times10^{-20}$. These are finite-prefix results on the separately prepared packets. A common endpoint-locked evolution through the later stages and terminal closure remain open.

The [checkpoint summary](../../experiments/checkpoints/adm-common-junction-momentum-summary.json) records the original run settings and principal measurements. The [regenerated checkpoint](../../experiments/checkpoints/adm-common-junction-momentum.json) contains the rank sweeps and preservation replays for five comparisons in both frames, along with the source traces for the paired 16-panel trial. For a new report, set the output path in a persistent directory. The driver saves the results after each frame and supports the 32-panel check through stage 8 with `--panels 32 --preservation-stages 8`.


##### Stage-seven test on the endpoint-locked common state

Use the four-piece matched junction with proper half-width $1/8$, the same six initial boundary charges, and the smooth and even master packets. Pull the refined constraint rows back to the baseline canonical chart. First solve through stage 5 while holding the endpoints, the two displacement amplitudes and all eight weak momentum moments in each chart. Then add the stage-six rows of both charts on the orthogonal complement of the locked span. Test stage 7 on this state before attempting to impose it on the same locked data. Keep the added rank, the unfulfilled affine right sides and any change in the earlier locks as separate measurements.

For inherited orthonormal rows $R x=d$, let $D$ be the Hamiltonian drift, $F$ the multiplier flow and $P$ the projector on the range of $RF$. The next preservation residual before row normalization is

$$
(I-P)RD\bigl[x-R^\top(Rx-d)\bigr].
$$

The lift of the normalized stage-seven row projects this expression onto its parent equation. Recursively substituting the preceding parent rows expresses that contraction in terms of the original dressed ADM equations, with separate inner and outer corner areas and radial and tangential fluxes. The independent analytic master rates apply to the prepared packets. The rate comparison with the corrected packets records the full sampled displacement and weak momentum errors and the remaining multiplier flow. It also measures the antisymmetrized bulk canonical pairing before and after the added conditions.

Choose the determined multipliers in $(\ker RF)^\perp$. For a master observable with linear map $M$, the Frobenius norm of $MF\Pi_{\ker RF}$ bounds the change in its rate per unit norm of the remaining multiplier coefficients. Record this norm for the displacement profile and the weak momentum moments separately. The parent decomposition uses a minimum-norm lift to the dressed primary equations, so the signed total is the reconstruction check for the individual group contributions.

At Gauss order 28 and 52 decimal digits, stages 6 and 7 each add two independent rows in the joint chart. The table gives the normalized stage-seven momentum residuals on the stage-six common state, before imposing stage 7. Both frames reproduce the values shown at the recorded precision. The two frames also give the same displacement-rate errors and canonical pairing changes at each interior resolution.

| Interior panels | Tensor chart | Smooth packet | Even packet |
| ---: | --- | ---: | ---: |
| 16 | Baseline | $1.94\times10^{-7}$ | $2.95\times10^{-8}$ |
| 16 | Four-piece matched | $5.53\times10^{-11}$ | $6.74\times10^{-11}$ |
| 32 | Baseline | $1.58\times10^{-8}$ | $2.57\times10^{-8}$ |
| 32 | Four-piece matched | $1.95\times10^{-11}$ | $4.16\times10^{-11}$ |

The oriented corner-area terms give the largest individual contractions in the ADM parent reconstruction and partly cancel. Energy matching and radial flux matching contribute to the remaining contraction. The stage-seven correction reduces the normalized defects below $1.4\times10^{-57}$ on both grids in both frames. The weak momentum moments and the endpoints differ from their locked values by less than $10^{-48}$ through stage 6.

On the 16- and 32-panel grids, the bulk pairing changes by $3.75\times10^{-21}$ and $1.38\times10^{-21}$ when stage 6 is added. The pairing differences from the originally prepared packets are $1.65\times10^{-8}$ and $9.91\times10^{-8}$, respectively. Adding stage 7 changes the pairing by a further $4.28\times10^{-10}$ and $1.88\times10^{-9}$. These changes test the effect of using the static constraint fit as an initial-state map.

The corrected smooth and even momentum packets have sampled displacement-rate errors of $(0.636,0.360)$ at 16 panels and $(0.00948,0.0214)$ at 32 panels. The reference rates have norms $0.0302$ and $0.0638$ on both grids. Even at 32 panels the differences are about $31\%$ and $34\%$ of the respective reference rates. The prepared baseline packets have errors below $6.24\times10^{-14}$ and the prepared matched packets have errors below $4.10\times10^{-18}$ with the same determined-multiplier prescription. The stage-six update changes the rate by at most $4.38\times10^{-5}$ in these comparisons. The corrected rate defect therefore already occurs through stage 5. The free-multiplier displacement-rate norm is below $3\times10^{-37}$ per unit coefficient in the average frame.

At 16 panels, independent reassemblies at Gauss order 24 and 52 digits and at order 28 and 60 digits reproduce the joint ranks, the stage-seven momentum residuals, the displacement-rate errors of the momentum packets and the pairing changes at the recorded precision in both frames. The two interior resolutions establish a grid dependence of the corrected state. A continuum scaling requires further interior refinement.

The rate-lock control pulls the two independent displacement-rate amplitudes and the eight weak momentum rates back to linear functions of the initial state using the determined multiplier solution. Add them in the stage-six tangent, then test stage 7 on the resulting tangent. Record any incompatible right sides, the needed state correction and the error in the entire sampled displacement rate. This last measurement tests components orthogonal to the two locked amplitudes.

On the 16-panel average-frame trial, the rate probes from the two charts add 16 independent rows. The two stage-seven rows are still independent on the rate-locked tangent. After both updates, the rate probe residuals are below $2.0\times10^{-44}$ and the momentum-rate errors are below $9.0\times10^{-52}$. The full displacement-rate errors remain $0.621$ and $0.348$ in each chart. The discrepancy is concentrated in the complement of the two displacement-rate amplitudes. A further test must constrain or resolve that complement before using this state in a composition calculation.

The [numerical checkpoint](../../experiments/checkpoints/adm-common-stage-seven.json) records the finite-grid comparisons, the prepared-packet rate control, the independent 16-panel check that imposes the endpoint and master data before the inherited constraint rows, and the trial with rate probes.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_momentum.py --variant paired4 \
  --panels 16 --order 28 --digits 52 --preservation-stages 8 \
  --common-stage-seven --output ADM_COMMON_STAGE_SEVEN.json
```

##### Full displacement-rate compatibility

Use the same determined-multiplier velocity operator in stages 5, 6 and 7. For each stage let $T$ have orthonormal columns tangent to the endpoint, momentum, rate and inherited ADM constraints. Use its projector $TT^\top$ to restrict the corrections. In each chart, project the quadrature-weighted displacement-rate sampler off the two independent reference amplitudes. Compress its full image into an orthonormal basis constructed from the sampler independently of the state and the constraints. Assemble the two projected responses into a single matrix $A$. The fit minimizes $\lVert Ay+e\rVert_2$, where $e$ is the stacked profile error before the correction. Re-evaluate the full sampler on the fitted state and measure the error outside the compressed image.

Test the attainable profile rank at fixed cutoffs and record $\lVert A^\top z\rVert_2$ for the normalized residual $z$. When the residual is resolved, this quantity tests the left-null witness for incompatibility. The static checks track the endpoints, momentum moments, inherited constraints and weak rate probes. Evaluate the canonical pairing for the corrected state in both charts. Contract the residual with the native momentum-to-metric block, the Legendre-null seam contribution, the determined multiplier term and the remaining terms to locate its origin. The lapse matrices act on the lifted kinetic rate as a separate check.

An added ADM row can be tested first in the null space of the resolved profile response and all earlier hard rows. If it can be satisfied there, the earlier least-squares residual still attains the minimum on the smaller affine space. Check the added equation and the change in the profile directly. Recompute the full response factorization if this continuation fails.

For wide constraint matrices, the multiprecision SVD fallback uses the left singular vectors of the transposed matrix to recover the original right singular directions. This retains the same rank cutoff and avoids constructing a square singular-vector factor in the full phase dimension.

The 16-panel average-frame input through stage 7 has complementary profile errors of $0.621$ and $0.348$ before the full-profile fit. The normalized error direction receives those magnitudes from the lapse-projected canonical momentum-to-metric term to within $9\times10^{-10}$. The determined multipliers contribute at most $9\times10^{-10}$ to the contraction. Both lapse test spaces annihilate the lifted kinetic rate to better than $2\times10^{-49}$ in these packet columns. This localizes the large input error to the kinetic response within the allowed lapse tangent.

The 32-panel average-frame input has corresponding errors of $0.00709$ and $0.0160$. Its kinetic contractions reproduce the errors to within $2.5\times10^{-9}$. The lifted kinetic rates satisfy both lapse test spaces to better than $3\times10^{-50}$. The kinetic origin persists across the two interior resolutions.

The results below agree between the two frames at the precision shown. The last column measures the bulk canonical pairing of the stage-seven state relative to the prepared packets before the optional pairing adjustment.

| Interior panels | Profile ranks at stages 5, 6 and 7 | Largest full rate error after stage 7 | Pairing change from prepared packets |
| ---: | ---: | ---: | ---: |
| 16 | 189, 189, 187 | $6.21\times10^{-39}$ | $2.82\times10^{-9}$ |
| 32 | 221, 221, 219 | $1.04\times10^{-38}$ | $4.52\times10^{-12}$ |

Stage 7 removes two attainable directions on each grid. The reference momentum packets stay in the attainable profile to working precision. At 16 panels relative profile rank tolerances of $10^{-18}$ and $10^{-20}$ give the same stage-seven ranks, errors and pairing changes at the recorded precision. Direct sampling bounds the part of the post-fit error outside the compressed profile image by $2.3\times10^{-39}$ on these two grids. This tests the supplied quadrature rule at these grid sizes.

Both inner-frame solves add the stage-six and stage-seven conditions in the fitted profile's null space. They recover the three ranks and the stage-seven pairing differences of the independent average-frame factorizations. The two stages keep each inner-frame joint residual at its stage-five value in the recorded precision.

The optional `--match-pairing` trial holds the first packet column fixed. It fits each subsequent column to its prescribed pairings with the earlier columns in both charts. The correction is restricted to the tangent that preserves the full fitted profile and all hard linear rows. Record the resulting pairing defect and the actual change in the profile. A failed ordered fit would leave open the effect of a different packet order or a joint fit.

In the 32-panel inner-frame trial, the three additions have ranks 1, 2 and 3. The prepared pairing is recovered in both charts within $2.39\times10^{-47}$. The additional correction gives a compressed profile change below $1.73\times10^{-42}$ and changes the previously locked span projections by less than $8.1\times10^{-54}$. The largest packet correction has norm $3.05\times10^{-5}$. The pairing test at other resolutions and the eighth ADM preservation condition are separate tests of the resulting state.

The [full-profile checkpoint](../../experiments/checkpoints/adm-common-master-profile.json) includes the sampled-rate residuals, working rank bounds, the earlier hard-row errors, the uncorrected kinetic traces and the pairing changes.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_profile.py \
  --panels 16 --order 28 --digits 52 --output ADM_COMMON_PROFILE.json
```

##### Paired state at the eighth preservation stage

Start with the four packet columns fitted through stage 7. Restore the prepared bulk canonical pairing in both charts and resample the displacement rate without compression. Let $X_7$ be the resulting common state and $L$ the orthonormal rows that lock the earlier constraints, endpoint data, master moments and sampled rates. For the two charts stack the new stage-eight rows in common coordinates as $C_8$ with affine targets $b_8$. Fit their residual through $C_8(I-L^\mathsf{T}L)$, then restore the pairing in the tangent that also preserves the retained stage-eight rows. Keep the affine residual in the report even when the projected fit cannot remove all of it.

Recompute the determined multipliers using the rows inherited by stage 8. Evaluate the derivatives of those inherited constraints and compare the full sampled displacement rate and eight weak momentum rates with the independent master evolution. Evaluate the previous multiplier prescription on the same packet as a control. The stage-eight rows constrain the chosen state. Checking their time derivatives in turn requires the next stage.

Run the comparison in the average and inner frames with 52 decimal digits, a collar half-width of $1/8$ and the original six face charges. Keep the four-piece paired junction space and the common hard-row cutoff of $10^{-18}$. Use independent initial packets in the displacement and momentum slots.

At Gauss order 28, each chart contributes one new row at stage 8. The joint increment has rank two on the tangent to the previously locked data in both frames and at both interior resolutions. The determined multiplier rank is 11 at stages 7 and 8. Using the updated multipliers reproduces the independent master rates. The table reports the largest errors across packet columns and both charts and frames.

| Interior panels | New row residual before the stage-eight fit | New row residual after pairing | Full displacement-rate error | Weak momentum-rate error | Bulk pairing error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | $1.46\times10^{-15}$ | $1.50\times10^{-55}$ | $6.21\times10^{-39}$ | $1.30\times10^{-48}$ | $2.08\times10^{-47}$ |
| 32 | $1.45\times10^{-14}$ | $5.89\times10^{-55}$ | $1.04\times10^{-38}$ | $6.67\times10^{-49}$ | $2.39\times10^{-47}$ |

The largest derivative residual among the inherited rows is below $8.73\times10^{-41}$. Restoring the stage-seven pairing changes the directly sampled displacement rate by less than $7.60\times10^{-42}$. The raw stage-eight residual of the paired stage-seven input increases with the tested interior refinement. The corrected result establishes compatibility for these finite grids and leaves the subsequent preservation chain and continuum limit open.

Rebuilding the 16-panel average-frame calculation at Gauss order 24 gives the same joint rank and reproduces the largest pre-fit new-row residual and the pairing correction norms to the reported precision. The retained singular-value lower bounds exceed $5.0\times10^{-5}$ in all five runs. The full displacement-rate error is $1.07\times10^{-32}$ at order 24 and $6.21\times10^{-39}$ at order 28. The corresponding pairing errors are $2.45\times10^{-41}$ and $2.08\times10^{-47}$. The order comparison covers 16 panels in the average frame.

The ordered pairing adjustment can move a packet further than the linear constraint fit. This comparison reports those corrections separately and rechecks the full sampled rates after restoring the pairing. At the next stage, test a simultaneous correction of the four packet columns using

$$
\delta(X^\mathsf{T}JX)=(\delta X)^\mathsf{T}JX+X^\mathsf{T}J\,\delta X
$$

alongside the new preservation equations. Check the exact bilinear pairing after the joint correction and compare the correction norm with the ordered solution. At order 28 the largest stage-eight linear correction is $7.56\times10^{-14}$, and the largest subsequent pairing correction is $1.13\times10^{-5}$. The [stage-eight checkpoint](../../experiments/checkpoints/adm-common-master-stage-eight.json) records both sizes.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_profile.py \
  --panels 16 --order 28 --digits 52 --stage-eight --output ADM_COMMON_STAGE_EIGHT.json
```

Run with `--panels 32` for the interior refinement and with `--order 24 --gauge average` on 16 panels for the quadrature comparison.

##### Simultaneous pairing correction at the ninth preservation stage

Start both corrections from the same paired stage-eight packet matrix \(X_8\). Use the original charge and endpoint data and the sampled master rate in the common radial space. Project the stage-nine equations onto the tangent to the earlier constraints and master data, then solve their affine system for all four columns. This first correction is orthogonal to the variations that also satisfy the new equations. Check the measured residual of the new rows and the velocity residual on the inherited rows using the stage-nine determined multipliers.

Both methods use the bilinear pairing of \(X_8\) as the target in each chart. The ordered method holds the first packet fixed and restores the pairings of each successive packet in turn. The simultaneous method forms the six upper-triangular variations of \(X^\mathsf{T} J X\) in each chart and solves for the minimum-norm linearized correction across all four columns. Project each variation onto the tangent to the locked affine data and measure the exact bilinear error after the step. Update the linearization if the error is resolved and decreases. Compare the correction norms measured from \(X_8\), the separate changes after the affine solve, and the sampled master displacement and momentum of each packet. The linearized norm minimization tests a local update.

The norm of the packet matrix and the norm of the sampled master displacement are separate observables. Include two extra fits. First hold the full bulk configuration after the affine fit. The pairing is then affine in the momenta. Next hold only the sampled master displacement. For this fit, restrict the two master samplers to the resolved configuration row space, find their joint row span, and add it to the hard rows. The direct sampler checks bound the effect of the numerical row cutoffs.

Use the half-width \(1/8\), the original face charges, order 28 and 52 decimal digits. The ninth step adds one row per chart and the two rows are independent on the remaining tangent for both interior resolutions and both frames. The determined multiplier rank remains 11 in each chart. Without the displacement lock, the simultaneous fit reduces the Frobenius norm of the correction but increases the change in the sampled displacement. At 16 panels the latter grows from \(1.40\times10^{-15}\) with the ordered fit to \(2.71\times10^{-6}\). At 32 panels it grows from \(2.39\times10^{-15}\) to \(1.09\times10^{-8}\).

Locking the full bulk configuration leaves five resolved pairing directions at cutoff \(10^{-18}\) in both frames. The trial increases the phase correction norm to \(6.61\times10^{-5}\) at 16 panels and \(6.47\times10^{-5}\) at 32 panels. Its pairing defect is at most \(3.36\times10^{-31}\) and \(1.42\times10^{-28}\), respectively. These defects exceed the matching tolerance. Restricting only the master displacement preserves more of the configuration tangent.

| Interior panels | Ordered correction norm | Simultaneous norm with the master displacement locked | Largest sampled displacement change | Largest pairing change from stage 8 |
| ---: | ---: | ---: | ---: | ---: |
| 16 | \(5.61209\times10^{-5}\) | \(3.62138\times10^{-5}\) | \(1.56\times10^{-37}\) | \(1.15\times10^{-55}\) |
| 32 | \(5.56772\times10^{-5}\) | \(3.85466\times10^{-5}\) | \(1.18\times10^{-35}\) | \(1.33\times10^{-55}\) |

The table combines the two frames and both charts. The sampled displacement lock adds rank 199 at 16 panels and 231 at 32 panels. The pairing Jacobian retains six directions in all four runs. The corrected packets satisfy the new rows within \(1.30\times10^{-57}\). The time derivative residual of the inherited rows, including the stage-eight rows, stays below \(8.72\times10^{-41}\), and the largest full master displacement-rate error is below \(1.04\times10^{-38}\). These checks cover the stated finite grids at one quadrature order and precision. The starting stage-nine residual grows from \(9.74\times10^{-7}\) to \(1.09\times10^{-6}\) under the tested refinement. Check the further preservation stages and the limit separately. See the [stage-nine checkpoint](../../experiments/checkpoints/adm-common-master-stage-nine.json) for the packet and rank diagnostics.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_profile.py \
  --panels 16 --order 28 --digits 52 --stage-nine --sample-lock --output ADM_COMMON_STAGE_NINE.json
```

##### Time preservation of the ninth rows

Start from the four stage-nine columns obtained with the sampled master displacement locked. Carry forward their endpoint data, weak momentum moments, sampled displacement and fitted rates. Impose the two charts' new stage-ten affine equations on the remaining tangent, then restore the stage-nine bulk pairing with a simultaneous update of the four columns. Use the resulting packet and the updated determined multipliers to evaluate \(C_9\dot X\) directly in each chart, where \(C_9\) denotes the rows introduced at stage 9. The affine offsets are time independent. Measure \(C_9\dot X\) before the fit, after the affine fit and after restoring the pairing. Also check the original affine equations and resample the master data on the final packet.

Use 16 interior panels with the original collar and charge targets. Rebuild both radial charts and both frames at Gauss order 24 and 52 decimal digits, and at order 28 and 60 digits. Compare with the order-28, 52-digit reference. Keep the multiplier and row cutoffs fixed. Track the ranks of the projected stage-ten rows and pairing Jacobian, along with the correction norm for each of the four packet columns.

The reference calculation reproduces the displacement-preserving stage-nine correction in both frames. One row enters at stage 10 in each chart, and the two rows have joint rank two on the locked tangent. The retained singular-value lower bound is \(3.74\times10^{-9}\). The determined multiplier rank is 11 in each chart, and the pairing Jacobian resolves six independent directions. The four-component correction norm is \(1.038947870676718\times10^{-9}\) in both frames.

Both independent controls reproduce these ranks, the reported singular-value bound and the reported correction norm in both frames. The largest recorded relative change in any individual column's correction norm is below \(1.08\times10^{-15}\). The table reports maxima across the two frames, the two charts and all packet columns. The pairing change is measured against the stage-nine input in each chart.

| Gauss order | Decimal digits | \(\lVert C_9\dot X\rVert\) before correction | \(\lVert C_9\dot X\rVert\) after pairing | Change in sampled displacement | Change in pairing |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 52 | \(4.08\times10^{-8}\) | \(2.11\times10^{-38}\) | \(1.31\times10^{-43}\) | \(4.33\times10^{-56}\) |
| 28 | 52 | \(4.08\times10^{-8}\) | \(1.07\times10^{-43}\) | \(4.36\times10^{-49}\) | \(6.77\times10^{-56}\) |
| 28 | 60 | \(4.08\times10^{-8}\) | \(1.07\times10^{-43}\) | \(4.36\times10^{-49}\) | \(6.97\times10^{-64}\) |

The affine fit removes the resolved time derivative, and the pairing update keeps the derivative at the same residual scale. Increasing the working precision at order 28 reduces the pairing and new-row errors. The residual in the derivative changes much more when the quadrature order changes. This comparison uses one interior resolution. Check the stage-ten row derivatives and radial refinement in the next preservation test. The [stage-ten checkpoint](../../experiments/checkpoints/adm-common-master-stage-ten.json) records the six runs and the separate linear and pairing corrections.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_profile.py \
  --panels 16 --order 28 --digits 52 --stage-ten --output ADM_COMMON_STAGE_TEN.json
```

##### Radial refinement through the eleventh stage

Compare 16 and 32 interior panels at Gauss order 28 and 52 decimal digits in the average and inner frames. Hold the collar, face charges, test-space construction and numerical cutoffs fixed. Recompute stage 10 on the finer grid before carrying the paired states forward. The correction at stage 11 acts on the joint tangent to the inherited affine equations, the sampled master displacement and rates, and the endpoint and momentum data. Restore the exact bulk pairing of the stage-ten input with a simultaneous correction of the four packet columns.

Stage 10 retains joint rank two, multiplier rank 11 per chart and pairing Jacobian rank six on both grids and in both frames. The lower bound on the retained projected singular values changes from \(3.73738\times10^{-9}\) to \(3.73750\times10^{-9}\). The 32-panel correction norm is 1.90 times the 16-panel value. Its starting affine residual grows from \(1.05\times10^{-11}\) to \(2.05\times10^{-11}\), and the pairing contribution to the correction norm grows from \(8.34\times10^{-12}\) to \(6.92\times10^{-10}\). The correction size is sensitive to radial refinement despite the stable rank at this step.

| Interior panels | Stage-ten correction norm | Peak \(\lVert C_9\dot X\rVert\) before correction | Peak \(\lVert C_9\dot X\rVert\) after pairing | Peak sampled displacement change |
| ---: | ---: | ---: | ---: | ---: |
| 16 | \(1.03895\times10^{-9}\) | \(4.08\times10^{-8}\) | \(1.07\times10^{-43}\) | \(4.36\times10^{-49}\) |
| 32 | \(1.97318\times10^{-9}\) | \(7.96\times10^{-8}\) | \(5.08\times10^{-44}\) | \(6.07\times10^{-48}\) |

Evaluate \(C_{10}\dot X\) before the correction, after the affine solve and after recovering the pairing. Here \(C_{10}\) denotes the actual rows introduced at stage 10 in each chart. Use the stage-eleven multiplier model to evaluate the derivatives in all three states. Compare the projected row rank, the rank of the pairing Jacobian and the norms of the separate packet corrections when doubling the number of panels.

Both frames reproduce joint rank two for the new rows, multiplier rank 11 per chart and pairing Jacobian rank six. The lower bound on the retained projected singular values changes from \(6.11409\times10^{-7}\) to \(6.11242\times10^{-7}\). The stage-eleven correction norms agree between the frames to the recorded digits. The total norm changes by \(1.26\%\) across the grids. Individual column norms have different refinement trends.

| Interior panels | Stage-eleven correction norm | Peak \(\lVert C_{10}\dot X\rVert\) before correction | Peak \(\lVert C_{10}\dot X\rVert\) after pairing | Peak sampled displacement change |
| ---: | ---: | ---: | ---: | ---: |
| 16 | \(6.35862\times10^{-5}\) | \(7.66\times10^{-5}\) | \(1.50\times10^{-42}\) | \(3.73\times10^{-45}\) |
| 32 | \(6.43892\times10^{-5}\) | \(7.64\times10^{-5}\) | \(2.04\times10^{-42}\) | \(3.02\times10^{-45}\) |

The maximum change in bulk pairing from the stage-ten input is below \(1.18\times10^{-55}\). The stage-eleven affine residual is below \(8.80\times10^{-58}\). These measurements establish the time-preservation test on the two finite grids at this quadrature order and precision. A third radial resolution can test whether the column-wise differences persist. The [stage-eleven checkpoint](../../experiments/checkpoints/adm-common-master-stage-eleven.json) includes both stages in both frames.

In stage 11 the affine fit acts mainly on the two \(p\)-labeled columns. The correction norms of the two \(q\)-labeled columns fall by factors of about 838 and 836. The corresponding \(p\)-column norms change by \(+9.84\%\) and \(-0.41\%\). In the average frame, the pairing defect immediately after the affine fit falls from \(2.99\times10^{-10}\) to \(3.08\times10^{-13}\), while the first pairing Jacobian's retained singular-value lower bound changes from \(1.23\times10^{-6}\) to \(1.04\times10^{-6}\). The smaller \(q\)-column correction accompanies a smaller pairing defect at stable rank. Here \(q\) and \(p\) label the input columns. The change in the sampled master field is measured directly by the sampler.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_profile.py \
  --panels 32 --order 28 --digits 52 --stage-eleven --output ADM_COMMON_STAGE_ELEVEN.json
```

##### Three radial grids and stage-twelve preservation

Use 16, 32 and 64 interior panels in the average and inner frames at Gauss order 28 and 52 decimal digits. Keep the collar, charge targets, radial test-space construction and rank cutoffs fixed. Rebuild both radial charts and the common embedding on the 64-panel grid. For each of the four input packet columns, record separately the norm of the affine correction \(X_{\rm affine}-X_{\rm in}\) and the norm of the subsequent simultaneous pairing correction \(X_{\rm paired}-X_{\rm affine}\). Compare the changes between successive grids at stages 10 and 11. These are phase-space column norms. Changes in the sampled master displacement are measured in a separate calculation.

The existing 16-panel stage-ten controls resolve the affine \(q\)-column norm and all four pairing corrections at the displayed scale. At fixed Gauss order 28, increasing the working precision from 52 to 60 digits reduces the affine \(p\)-column norms by roughly four orders of magnitude. Keep those small entries in the record and leave their physical scale open.

The phase-space columns are \(q_s,p_s\) for the first smooth packet and \(q_e,p_e\) for the even packet. A column label identifies the starting packet. The affine and pairing updates can each have components in several ADM variables. Their vector sum is the net correction, so the two norms need not add to the norm of the net correction.

At 64 panels the Frobenius upper bound on the discarded part of the sampled response overlaps the strong-row cutoff. Use a full orthogonal rotation seeded from a binary64 singular-value decomposition and evaluate the rotated Gram matrix at 52 digits. If \(U\) is the square seed rotation and \(\delta=\lVert U^\mathsf{T}U-I\rVert_F\), then \(\lVert A\rVert_2^2\leq\lVert U^\mathsf{T}AA^\mathsf{T}U\rVert_\infty/(1-\delta)\). This bounds the discarded response and can also tighten the retained lower bound through the map from the original rows to the orthonormal rows. In both frames the stage-five strong cutoff is \(1.87836\times10^{-5}\), with bounds \(1.86547\times10^{-5}\) and \(3.28060\times10^{-5}\) around rank 280. The quotient of the strong row spaces is tested separately at the weak cutoff. Use the full multiprecision decomposition when the bounds fail to separate the cutoff.

**Correction norms for stages 10 and 11.** The table uses the average frame. The inner-frame results reproduce the resolved entries. The checkpoint retains both frames and the values of the precision-sensitive affine entries.

| Stage | Packet column | Affine, 16 | Affine, 32 | Affine, 64 | Pairing, 16 | Pairing, 32 | Pairing, 64 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | $q_s$ | \(9.28461\times10^{-10}\) | \(1.64433\times10^{-9}\) | \(3.51371\times10^{-9}\) | \(1.45687\times10^{-12}\) | \(1.14158\times10^{-10}\) | \(2.42471\times10^{-10}\) |
| 10 | $p_s$ | \(7.63363\times10^{-28}\) | \(3.99059\times10^{-27}\) | \(4.18757\times10^{-28}\) | \(7.68170\times10^{-12}\) | \(6.09318\times10^{-10}\) | \(1.19786\times10^{-9}\) |
| 10 | $q_e$ | \(4.66158\times10^{-10}\) | \(8.43475\times10^{-10}\) | \(1.74536\times10^{-9}\) | \(8.03044\times10^{-13}\) | \(8.34414\times10^{-11}\) | \(9.00141\times10^{-11}\) |
| 10 | $p_e$ | \(2.99886\times10^{-21}\) | \(3.68397\times10^{-20}\) | \(4.02668\times10^{-21}\) | \(2.80292\times10^{-12}\) | \(2.94805\times10^{-10}\) | \(5.79875\times10^{-10}\) |
| 11 | $q_s$ | \(2.04539\times10^{-28}\) | \(1.06403\times10^{-25}\) | \(2.57705\times10^{-26}\) | \(1.21241\times10^{-6}\) | \(1.44754\times10^{-9}\) | \(1.29463\times10^{-8}\) |
| 11 | $p_s$ | \(2.53401\times10^{-5}\) | \(2.78346\times10^{-5}\) | \(2.78010\times10^{-5}\) | \(1.57966\times10^{-7}\) | \(1.05522\times10^{-10}\) | \(8.53461\times10^{-9}\) |
| 11 | $q_e$ | \(8.61469\times10^{-29}\) | \(7.84517\times10^{-26}\) | \(9.55166\times10^{-27}\) | \(6.06206\times10^{-7}\) | \(7.25469\times10^{-10}\) | \(6.46985\times10^{-9}\) |
| 11 | $p_e$ | \(5.83004\times10^{-5}\) | \(5.80620\times10^{-5}\) | \(5.70935\times10^{-5}\) | \(5.43689\times10^{-7}\) | \(9.87228\times10^{-11}\) | \(3.67490\times10^{-9}\) |

At stage 10 the two (q)-column affine corrections keep increasing. The 32-to-64 changes are 2.61 and 2.39 times the 16-to-32 changes. The pairing increments for both (p) columns stay close to their previous increments. The total correction grows from (1.03895\times10^{-9}) to (1.97318\times10^{-9}) to (4.15095\times10^{-9}).

At stage 11 the two (p)-column affine corrections dominate the total norm, which spans (6.35024\times10^{-5}) to (6.43892\times10^{-5}). The smooth (p) column changes by about (0.12\%\) from 32 to 64 panels. The even (p) column changes by about (1.67\%\). All four pairing norms rise again at 64 panels and stay below their 16-panel values. The adjacent differences shrink for each pairing column, while the 32-panel values underestimate this part of the 64-panel correction. The three grids do not establish convergence of every correction component.

At stage 12 start from the paired stage-eleven state on each grid. Impose the new affine equations on the tangent to its inherited constraints, endpoint data, momentum moments and sampled master displacement and rates. Recover the bulk pairing with the simultaneous correction of the four columns. Evaluate \(C_{11}\dot X\) before the fit, after the affine solve and after pairing, using the stage-twelve multiplier model throughout. Check the actual stage-eleven affine rows and the stage-twelve equations on the final state in both charts.

Stages 10–12 retain joint rank two, determined multiplier rank 11 per chart and pairing Jacobian rank six on all three grids in both frames. The table gives the common stage-twelve correction norm and the maxima across the four columns, both frames and both charts for the other quantities. Roundoff variations between the frames are retained in the checkpoint.

| Interior panels | Correction norm | \(\max\lVert C_{11}\dot X_{\rm in}\rVert\) | After affine fit | After pairing | Sampled displacement change | Bulk pairing change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | \(5.73822\times10^{-8}\) | \(1.69692\times10^{-6}\) | \(1.62886\times10^{-43}\) | \(1.62887\times10^{-43}\) | \(2.23557\times10^{-47}\) | \(6.83954\times10^{-56}\) |
| 32 | \(1.76600\times10^{-9}\) | \(4.92561\times10^{-8}\) | \(2.98585\times10^{-44}\) | \(2.98583\times10^{-44}\) | \(2.62882\times10^{-48}\) | \(1.19773\times10^{-55}\) |
| 64 | \(2.74913\times10^{-9}\) | \(2.07981\times10^{-7}\) | \(1.52410\times10^{-44}\) | \(1.52410\times10^{-44}\) | \(3.04217\times10^{-49}\) | \(1.44550\times10^{-55}\) |

The stage-eleven affine residual stays below \(1.68\times10^{-57}\) after the stage-twelve update. The new affine residual stays below \(6.16\times10^{-55}\), and the largest sampled master displacement-rate error across the grids is below \(2.56\times10^{-38}\). These checks establish preservation at stage 12 on the three finite grids. The total correction rises by a factor of 1.56 from 32 to 64 panels after dropping by a factor of 32.5 from 16 to 32. Terminal closure and a continuum correction norm remain open. The [stage-twelve checkpoint](../../experiments/checkpoints/adm-common-master-stage-twelve.json) records the component corrections, fixed charge targets, separate frame and chart diagnostics, and ranks. The 16- and 32-panel stage-ten and stage-eleven entries come from the earlier [stage-eleven checkpoint](../../experiments/checkpoints/adm-common-master-stage-eleven.json).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_profile.py \
  --panels 64 --order 28 --digits 52 --stage-twelve --output ADM_COMMON_STAGE_TWELVE.json
```

##### Shared radial norm and stage-thirteen preservation

Measure the affine increment at stage 10, before the simultaneous pairing step. Pull the four packet columns through each frame into the native phase coordinates and lift the two tensor slots through the lapse tangent. For the two faces use the same positive background norm for the metric amplitudes and, separately, for the momentum tensor represented in the dual of the orthonormal tensor chart,

\[
 \|u\|_{J}^{2}=\frac45\int_J r^2
 \left(|u_h|^2+12|u_b|^2+2|u_c|^2+12|u_d|^2\right)\,dr.
\]

The angular weights are those of the ADM tensor Gram matrix. Use the background areal radius, which is the proper radial distance on the flat slice. Integrate the bulk outside \([7/8,9/8]\) and the junction collar inside it. Also resolve the two collar cells immediately adjoining \(r=1\). Record the discrete corner, embedding, charge and auxiliary coordinates separately. The radial norm compares the two tensor slots in a common background representation. The independent invariant master displacement is checked with its own sampler.

Use the union of the rational 16-, 32- and 64-panel breakpoints, including the collar subdivisions and the compact packet breaks. Transfer the four harmonic amplitudes on each source panel by undoing the native tensor weights, interpolating within that panel from its Gauss nodes, and applying the common weights at the target nodes. The method is exact for polynomial amplitudes of degree below the source quadrature order. The compact analytic lifts are checked by comparing the transferred integrals to the native integrals and by varying the source quadrature order. Reintegrate the same transferred test columns at comparison orders 24 and 32 to check sensitivity to the target rule. Each interpolation remains on its own face.

The stage-ten affine increment of each displacement column is dominated by the metric slot. The table gives the metric norms, which agree between the two frames, the two trial charts, and the two target quadratures to the reported digits. The common total reproduces the native tensor norm.

| Interior panels | Packet column | Total | Bulk | Collar | Cells adjoining the seam |
| ---: | --- | ---: | ---: | ---: | ---: |
| 16 | Smooth displacement | \(9.28461\times10^{-10}\) | \(1.52014\times10^{-10}\) | \(9.15932\times10^{-10}\) | \(2.89983\times10^{-11}\) |
| 32 | Smooth displacement | \(1.64433\times10^{-9}\) | \(1.80025\times10^{-10}\) | \(1.63444\times10^{-9}\) | \(7.84531\times10^{-11}\) |
| 64 | Smooth displacement | \(3.51371\times10^{-9}\) | \(2.83244\times10^{-10}\) | \(3.50227\times10^{-9}\) | \(1.38146\times10^{-10}\) |
| 16 | Even displacement | \(4.66158\times10^{-10}\) | \(7.63634\times10^{-11}\) | \(4.59861\times10^{-10}\) | \(1.45702\times10^{-11}\) |
| 32 | Even displacement | \(8.43475\times10^{-10}\) | \(9.61840\times10^{-11}\) | \(8.37973\times10^{-10}\) | \(4.09459\times10^{-11}\) |
| 64 | Even displacement | \(1.74536\times10^{-9}\) | \(1.38743\times10^{-10}\) | \(1.73983\times10^{-9}\) | \(6.74233\times10^{-11}\) |

The collar accounts for 99.3–99.6% of the increase in squared norm across the two refinements. At every resolution the two cells next to the seam account for less than 0.24% of the squared norm. In the common norm the smooth-column difference grows from \(2.04873\times10^{-9}\) to \(5.10293\times10^{-9}\) between adjacent grids, and the even-column difference grows from \(1.03034\times10^{-9}\) to \(2.54889\times10^{-9}\). The increase is mainly in the collar in both cases. The sampled master displacement remains locked within \(5.61\times10^{-48}\). The metric correction therefore exhibits grid sensitivity on these three grids even with the sampled master displacement held fixed.

For the 64-panel control use the nominal Gauss order 28 at 52 decimal digits, Gauss order 32 at 52 digits, and Gauss order 28 at 60 digits. The latter two runs rebuild the native ADM action, chart and preservation chain from the same rational mesh and frozen charge targets. Refit the four columns at stage 13 within the inherited linear tangent and restore the stage-twelve pairing jointly. Evaluate the actual stage-twelve row derivatives with the stage-thirteen multiplier model in all three states, before fitting, after the affine fit, and after pairing.

The 64-panel displacement-column norms and regional split at stage 10 agree to the reported digits with each independent control in the average frame. The four pairing increments also agree at that precision. The affine momentum-column norms in the average frame are sensitive to the working precision.

| Native Gauss order | Decimal digits | Smooth momentum | Even momentum |
| ---: | ---: | ---: | ---: |
| 28 | 52 | \(4.18757\times10^{-28}\) | \(4.02668\times10^{-21}\) |
| 32 | 52 | \(9.67044\times10^{-28}\) | \(9.29794\times10^{-21}\) |
| 28 | 60 | \(3.88304\times10^{-35}\) | \(3.20326\times10^{-28}\) |

Adding eight decimal digits reduces the two tiny entries by factors of \(1.08\times10^7\) and \(1.26\times10^7\). Their recorded sizes are dominated by numerical precision in these runs. The increase of the displacement-column norms under radial refinement survives both controls.

At the nominal setting prepare the paired stage-twelve states independently in both frames. For the precision and quadrature controls use the prepared average-frame state as the common physical input and map it into the independently assembled inner-frame equations. Let \(P_A\) and \(P_B\) be the push maps from the inner coordinates to the native coordinates in the two trial charts. For the average-frame states \(X_A\) and \(M X_A\), use \(P_A^{-1}X_A\) and \(P_B^{-1}M X_A\) as the inner coordinates, with map \(P_B^{-1} M P_A\). The shear only acts on the relative frame coordinates. These coordinates are locked, so the locked tangent is the same through the transformation. Direct checks at the two control settings give native phase differences below \(10^{-109}\), identical bulk pairings to the reported precision and inherited residuals below \(1.73\times10^{-43}\) on the inner side before applying stage 13.

The separate nominal preparations differ by up to \(4.46\times10^{-22}\) in sampled master displacement. The controlled comparison therefore also repeats the nominal inner-frame fit from the transported average-frame state. Its native input matches within \(1.34\times10^{-110}\), and its largest stage-twelve row derivative after the fit is \(1.39519\times10^{-42}\). The independently prepared inner-frame fit gives the same value to the reported digits.

All settings and both frames give joint rank two at stage 13, determined multiplier rank 11 per chart and pairing Jacobian rank six. The correction norm agrees at \(6.66528763656339\times10^{-5}\). The table shows the largest time derivative over the two frames, both charts and all four packet columns.

| Native Gauss order | Decimal digits | Before stage 13 | After pairing |
| ---: | ---: | ---: | ---: |
| 28 | 52 | \(7.78842\times10^{-5}\) | \(1.39519\times10^{-42}\) |
| 32 | 52 | \(7.78842\times10^{-5}\) | \(4.76367\times10^{-43}\) |
| 28 | 60 | \(7.78842\times10^{-5}\) | \(2.86554\times10^{-43}\) |

Across the three settings, the stage-thirteen update changes the sampled displacement by less than \(2.65\times10^{-44}\) and the bulk pairing by less than \(6.47\times10^{-55}\). This establishes stage-twelve time preservation on the 64-panel grid. The constraint chain beyond stage 13 and the continuum behavior of the collar correction remain open. The [stage-thirteen checkpoint](../../experiments/checkpoints/adm-common-master-stage-thirteen.json) records both frames, the separately prepared and transported nominal inputs, the common radial norms and the adjacent-grid differences.

To prepare both frames independently, use the following command. For the control runs change only `--order` or only `--digits`.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python3 -B experiments/einstein_common_junction_profile.py \
  --panels 64 --order 28 --digits 52 --gauge average inner \
  --stage-thirteen --radial-norm --output ADM_COMMON_STAGE_THIRTEEN.json
```

##### Origin of the collar correction and stage-fourteen preservation

At stage 10 form the prescribed row stack \(C\) from the baseline row and the refined row pulled into the baseline phase chart. If \(Z\) is the orthonormal stack of previously locked observables, the affine equation for the update is

\[
B\,\delta X=b-CX,\qquad B=C(I-Z^\mathsf{T}Z).
\]

Record the singular values of \(B\), the forcing along each left singular vector, and the corresponding update along its right singular vector. Reconstruct the signed contribution from each original ADM row family before dividing by the response. At preservation stage \(j\), write the inherited constraints as \(C_j X=b_j\), the gauge-coordinate drift as \(D\) and the resolved parent lift as \(L_j\). The new row is \(N_j=L_j C_j D-(L_j C_j D C_j^\mathsf{T})C_j\). Carry each primary family through this recurrence using common drift iterates. At the final step project the anchor onto the inherited affine surface and compare the reconstructed parent contraction with the direct residual \(N_jX-b_{N_j}\). Combine the oppositely oriented corner-area terms before propagation as a cancellation check. In the native coordinates also compare the refined correction with the bulk and compact lapse tests.

For the nominal 16-, 32- and 64-panel runs, the two singular values remain close to \(1.37\times10^{-2}\) and \(3.74\times10^{-9}\). The table gives the absolute drive along the more responsive direction. For each packet this drive increases by a factor of about 4.9 while the singular value varies by less than 0.07% across the three meshes.

| Interior panels | More responsive singular value | Smooth displacement drive | Even displacement drive |
| ---: | ---: | ---: | ---: |
| 16 | \(1.37229\times10^{-2}\) | \(9.40104\times10^{-12}\) | \(4.71604\times10^{-12}\) |
| 32 | \(1.37258\times10^{-2}\) | \(1.83559\times10^{-11}\) | \(9.15574\times10^{-12}\) |
| 64 | \(1.37171\times10^{-2}\) | \(4.59130\times10^{-11}\) | \(2.29743\times10^{-11}\) |

The weak direction still contributes on every grid. On 64 panels the more responsive direction carries 90.7% and 92.1% of the squared affine norm of the smooth and even displacement columns. The individual inner and outer corner-area contractions are large and cancel to high accuracy. Grouping the oriented area rows leaves a small net projection on the correction. The signed projection associated with radial-flux matching rises to 95.0% and 93.4% of the total squared correction on 64 panels. These projections are evaluated by applying the same inverse response to each primary contribution and taking its inner product with the full correction. Opposing terms can give negative projections or values above unity.

The primary rows are redundant, so repeat the pullback after normalizing each row by its native phase norm before the least-squares solve. On both 64-panel frames this reweights the energy-matching contribution. The radial-flux and combined corner-area projections agree with the unscaled pullback to the reported digits.

Trace the primary contractions again before eliminating the active Legendre-null velocity and save the induced dressing separately. For the 64-panel baseline chart and smooth displacement column, the raw inner tangential charge gives \(2.51562\times10^{-6}\) in the average frame. Its dressing contributes \(-2.51562\times10^{-6}\), leaving a signed sum of \(-2.12\times10^{-12}\). The radial-flux term is \(-4.22523\times10^{-11}\) and its dressing is below \(3.0\times10^{-53}\). Both frames reproduce the cancellation and the radial-flux contribution. The total lapse-test residual of the affine correction is below \(4.51\times10^{-60}\) over the two tensor slots on these grids. The signed reconstruction of the two displacement corrections agrees with the direct solve within \(9\times10^{-46}\).

At fixed interior resolution and four subdivisions, distinguish tensor enrichment from the matched proper lapse and shift tests. The two versions use the same tensor basis. In the average frame, the tensor-only control requires displacement-column affine corrections of \((4.93852,1.56529)\times10^{-12}\) at 16 panels and \((10.4037,6.33776)\times10^{-12}\) at 32 panels. The matched four-subdivision controls require \((9.28461,4.66158)\times10^{-10}\) and \((16.4433,8.43475)\times10^{-10}\), respectively. The tensor-only correction increases in both columns under interior refinement, and the additional constraint tests amplify the fitted correction at each resolution. The difference motivates isolating the proper lapse and shift families at fixed tensor resolution.

| Interior panels | Junction tests | Smooth displacement correction | Even displacement correction |
| ---: | --- | ---: | ---: |
| 16 | Four subdivisions, shift only | \(4.93884\times10^{-12}\) | \(1.56471\times10^{-12}\) |
| 16 | Four subdivisions, lapse only | \(7.16852\times10^{-10}\) | \(3.56749\times10^{-10}\) |
| 16 | Two subdivisions, matched lapse and shift | \(5.94960\times10^{-12}\) | \(2.52432\times10^{-12}\) |
| 32 | Two subdivisions, matched lapse and shift | \(1.45529\times10^{-11}\) | \(8.90060\times10^{-12}\) |

Adding only the shift tests changes each 16-panel tensor-only norm by less than 0.04%. Adding only the lapse tests gives 77.2% and 76.5% of the respective fully matched four-subdivision norms. The two-subdivision matched trials keep the corrections smaller on both tested interior grids. Their corrections still increase with interior refinement. All six collar controls retain joint stage-ten rank two and meet the affine and pairing targets. The collar controls use independently fitted stage-nine inputs. Where the checkpoint compares these inputs with the matched four-subdivision reference, the largest sampled displacement difference is \(2.03\times10^{-12}\). Compare the lapse refinements on an explicitly shared initial master profile to determine how much of the response difference survives with identical input.

At stage 14 feed the paired stage-thirteen average-frame state into both independently replayed gauges. Transport the same physical input as in the preceding stage and check the inherited rows and endpoint data before the fit. Both gauges retain joint rank two, determined multiplier rank 11 per chart and pairing Jacobian rank six. The joint correction norm is \(5.53104\times10^{-9}\) in both gauges. The peak time derivative of the actual stage-thirteen rows drops from \(1.13978\times10^{-8}\) to below \(4.67\times10^{-44}\). The sampled master displacement changes by less than \(1.58\times10^{-48}\) and the bulk canonical pairing by less than \(1.56\times10^{-55}\). This establishes time preservation through stage 14 on the tested 64-panel grid.

The [stage-fourteen and collar ancestry checkpoint](../../experiments/checkpoints/adm-stage-fourteen-collar-ancestry.json) contains the signed reconstruction, the normalized primary-row controls, the six collar variants and the two stage-fourteen fits.

Use `--trace-stage-ten` to reproduce the primary and response analysis. The collar controls share the same half-width and quadrature. With `--variant tensor4`, refine the tensor space alone. Use `--variant lapse4` and `--variant shift4` to select one proper multiplier family on the same tensor grid. With `--variant paired2` or `--variant paired4`, refine the tensor space and its accompanying lapse and shift test spaces together. Launch the stage-fourteen test on the nominal grid as follows.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B experiments/einstein_common_junction_profile.py \
  --panels 64 --order 28 --digits 52 --gauge average inner \
  --stage-fourteen --trace-stage-ten --output ADM_COMMON_STAGE_FOURTEEN.json
```

##### Shared master input and stage-fifteen preservation

Keep the proper half-width at \(1/8\). Compare the collar lapse variants on each fixed radial grid by saving the sampled stage-nine master displacement and bulk canonical pairing of the matched four-subdivision average-frame calculation. At stage 9 retain the earlier state and rate constraints and solve the new ADM rows. Use the remaining configuration tangent to fit the saved displacement in both tensor charts. Lock its full sampled variation before restoring the saved pairing. If the affine target lies outside the retained sample image, report the residual and its projection onto the discarded left space and stop that comparison before stage 10. This keeps an incompatible target from being interpreted as a response on a common initial state.

Let \(Q_{\rm lapse}\) be the orthogonal projector onto the metric and momentum normals excluded by the common lapse tangent. For the original radial-flux matching covector \(F\), measure \(\|FQ_{\rm lapse}\|/\|F\|\). Repeat for \(F(I-UV)D\), where \((I-UV)D\) gives the drift with the determined stage-ten multipliers, and for the normalized stage-ten preservation row. These projections diagnose which equations overlap with the excluded directions. The signed primary-row reconstruction tests separately which groups contribute to an actual correction.

| Interior panels and junction test | Rank of excluded phase normals | Radial flux | Radial-flux rate | Stage-ten row |
| --- | ---: | ---: | ---: | ---: |
| 16, four-subdivision tensor only | 0 | 0% | 0% | 0% |
| 16, four-subdivision lapse only | 20 | 38.70% | 91.56% | 24.44% |
| 32, two-subdivision matched | 4 | 0.144% | 8.76% | 1.96% |

On the 16-panel lapse-only control, the stage-nine displacement agrees with the matched four-subdivision target within \(3.33\times10^{-45}\) per column, the momentum moments within \(1.06\times10^{-56}\) and the pairing within \(1.62\times10^{-54}\). The stage-ten affine norms for the smooth and even displacement columns are \((7.16853,3.56769)\times10^{-10}\), or 77.2% and 76.5% of the matched control. This difference survives matching the measured initial data. The signed radial-flux contribution is 195.6% and 177.3% of the respective total squared correction. The other primary families contribute with opposing signs.

On 32 panels, the matched two-subdivision test reaches the saved displacement within \(3.63\times10^{-47}\), the initial momentum moments within \(1.70\times10^{-55}\) and the pairing within \(3.22\times10^{-54}\). Holding the common input reduces the two stage-ten affine displacement norms to \((7.35257,4.64776)\times10^{-12}\), from \((14.5529,8.90060)\times10^{-12}\) with an independently fitted input. The two-subdivision corrections are 0.447% and 0.551% of the four-subdivision values at the shared input. Both accepted comparisons retain joint rank two at stage 10. The initial data and the multiplier test space therefore both affect this finite-grid response.

For the 16-panel tensor-only control, the common displacement is reached within \(2.78\times10^{-45}\). The first simultaneous pairing step increases the pairing error from \(1.59\times10^{-20}\) to \(1.49\times10^{-15}\), so that step is rejected. The fallback holds the full bulk configuration fixed, making the pairing equations affine in the canonical momenta. It reduces the defect to \(1.08\times10^{-28}\) at pairing rank five, above the \(1.67\times10^{-45}\) tolerance. Stage 10 stays blocked on this tensor-only comparison. The Frobenius bound on the discarded response is \(6.67\times10^{-24}\). Projecting onto the orthogonal complement of the fitted pairing image therefore gives a lower bound of about \(1.62\times10^{-5}\) on any momentum correction that removes the residual in the fixed-configuration tangent. Resolving the weak direction requires an independent rank and physical-state check.

For stage 15, take the paired 64-panel stage-fourteen state at Gauss order 28 and 52 decimal digits. Map that physical state from the average frame into the inner frame and independently replay the preservation equations in each gauge. The two charts agree with the transferred input within \(2.00\times10^{-110}\) per packet column. Both gauge fits give joint rank two, determined multiplier rank eleven in each chart, and pairing Jacobian rank six. The largest time derivative of the stage-fourteen rows drops from \(5.297\times10^{-5}\) to below \(7.25\times10^{-43}\). The sampled displacement and the bulk canonical pairing change by less than \(2.91\times10^{-44}\) and \(2.03\times10^{-55}\), respectively.

The stage-fifteen correction norm is \(4.05866\times10^{-5}\) in both gauges, about \(7.34\times10^3\) times the stage-fourteen norm. The native output states differ by less than \(7.52\times10^{-47}\) per column. The affine solve requires corrections of \(1.78\times10^{-5}\) and \(3.65\times10^{-5}\) in the smooth and even momentum columns. The two projected singular values are \(4.29265\times10^{-2}\) and \(2.22621\times10^{-7}\). The more responsive direction carries more than 97% of each squared affine momentum-column correction. Pairing restoration changes each packet column by at most \(1.25\times10^{-8}\). The retained master momentum moments change by less than \(5.08\times10^{-57}\). The large total correction is a finite-grid result. Its refinement, terminal closure and the vacuum composition test remain open.

On the same 64-panel grid, increase the Gauss order from 28 to 32 at 52 digits, and independently increase the working precision from 52 to 60 digits at order 28. The two average-frame controls reproduce the reported stage-fifteen ranks, momentum corrections and total norm. At 60 digits the displacement-column affine norms fall from the \(10^{-24}\) scale to the \(10^{-31}\) scale. The resolved momentum correction is insensitive to these quadrature and precision changes.

Integrate the metric and canonical momentum tensors with the same spatial measure on a common radial quadrature. The average-frame replays give the same physical affine norms in the baseline and refined charts. The two momentum norms change by 0.153% and 0.069% between 32 and 64 panels. More than 99.64% of each squared norm lies in the fixed-width collar on all three grids, with about 1.6% in the seam cells at 64 panels. The pairing corrections vary by larger relative amounts and remain small compared with the affine momentum corrections. The momentum norms support a persistent finite-grid correction. A comparison of the full radial profiles and terminal closure remain open.

| Interior panels | Smooth affine momentum norm | Even affine momentum norm | Peak residual of the stage-fourteen row derivatives |
| ---: | ---: | ---: | ---: |
| 16 | \(1.63681\times10^{-5}\) | \(3.61319\times10^{-5}\) | \(6.64\times10^{-43}\) |
| 32 | \(1.77985\times10^{-5}\) | \(3.65143\times10^{-5}\) | \(9.35\times10^{-43}\) |
| 64 | \(1.77713\times10^{-5}\) | \(3.64890\times10^{-5}\) | \(7.25\times10^{-43}\) |

The [shared-master and stage-fifteen checkpoint](../../experiments/checkpoints/adm-stage-fifteen-common-master.json) records the collar comparisons, the two gauge replays, the independent numerical controls and the radial norms.

To reproduce the shared-profile comparison, save the nominal target and reuse it with an altered lapse space at the same interior resolution and quadrature.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B experiments/einstein_common_junction_profile.py \
  --panels 16 --order 28 --digits 52 --gauge average --variant paired4 \
  --stage-ten --save-stage-nine-input --output ADM_MASTER_INPUT.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B experiments/einstein_common_junction_profile.py \
  --panels 16 --order 28 --digits 52 --gauge average --variant lapse4 \
  --stage-ten --trace-stage-ten --stage-nine-input ADM_MASTER_INPUT.json --output ADM_LAPSE_CONTROL.json
```

Use `--stage-fifteen --radial-norm` to repeat the preservation chain and separate the affine and pairing changes in the common radial norm. For the exact gauge-transfer control, apply the native-to-inner pullback to the two chart states and their reference velocities, and conjugate the embedding by the baseline and refined gauge maps. Check the inherited affine rows, endpoint data, and full sampled rate in the inner frame before advancing that same state to stage 15.

##### Stage-fifteen collar ancestry and full momentum profiles

Fix the proper collar half-width at \(1/8\) and use the same six initial boundary charges on every grid. At each radial resolution prepare the average-frame stage-fourteen state and transport that native state, the chart embedding, and the reference velocities into the inner frame. Replay the two gauge equations independently. Check the inherited and new rows, the physical master rates, the endpoint data, and the initial charges before comparing the output corrections.

The fixed-charge residual stays below \(1.22\times10^{-50}\) on all three grids. In both the baseline and refined tensor charts, the full affine and pairing-restored momentum profiles in the average and inner gauges agree within \(5.20\times10^{-47}\) in absolute norm. For the full profiles the relative difference is below \(1.43\times10^{-42}\). Both gauge replays give the radial differences in the table, and increasing the comparison quadrature from order 24 to 32 reproduces the average-frame differences at the reported precision.

Define the affine momentum profile as the canonical momentum tensor of \(X_{15,\mathrm{aff}}-X_{14}\). The pairing profile comes from \(X_{15}-X_{15,\mathrm{aff}}\). For each packet and chart, interpolate the four tensor components on their original smooth panels to the union of the 16-, 32-, and 64-panel radial cuts. Use the same weighted inner product on both faces,

\[
\lVert\delta p\rVert^2=\frac45\sum_{\rm faces}\int r^2\,dr\,
  \big((\delta p_1)^2+12(\delta p_2)^2+2(\delta p_3)^2+12(\delta p_4)^2\big).
\]

Subtract the sampled tensors before integrating. Report the full-domain difference and its bulk, collar, and seam-cell parts. Normalize each difference by the larger full-domain norm of the two compared profiles. Compare the order-24 and order-32 results as an independent check of this quadrature.

In the average frame the full affine-profile differences decrease for both momentum columns. The smooth-column difference decreases by a factor of 6.23, and the even-column difference decreases by a factor of 2.24. After restoring the pairing, the complete momentum profiles still differ by 1.66% and 1.80% on the last pair of grids. The two affine norms alone change by at most 0.153%. The profile differences therefore remain significant at the finest resolution tested. More grids are needed to establish continuum convergence.

| Interior panels | Smooth affine-profile difference | Even affine-profile difference | Relative differences |
| --- | ---: | ---: | ---: |
| 16 to 32 | \(1.91471\times10^{-6}\) | \(1.46356\times10^{-6}\) | 10.76%, 4.01% |
| 32 to 64 | \(3.07168\times10^{-7}\) | \(6.54243\times10^{-7}\) | 1.73%, 1.79% |

For the 32-to-64 comparison, 94.76% of the squared affine-profile difference for the smooth packet and 60.89% for the even packet lies outside the collar. The corrections themselves are concentrated in the collar. The remaining shape error makes the bulk grid the first target for a further refinement test.

The pairing-only profiles change by nearly their own full norms between 32 and 64 panels. Their absolute contributions remain small, and including them in the total correction still reduces the radial differences on the finer pair of grids.

For the equation ancestry, take the stage-fifteen residual in each chart as \(L_{15} C_{15}D X_\parallel\), with \(X_\parallel=X-C_{15}^{\mathsf T}(C_{15}X-b_{15})\). Pull the inherited rows back through each preceding preservation step and then into the unprojected ADM rows. Track the active Legendre-null dressing separately. Project the resulting signed primary-row contributions onto the left singular directions of the joint affine solve. Also partition the final insertion of \(D\) into spatial, kinetic, and shift terms from the original ADM forms. This second calculation holds the inherited rows, multiplier projection, and Legendre map fixed.

Split the radial forms at the proper collar edge in the original quadrature. Let \(T\) be the lapse tangent, \(K^+\) the kinetic inverse on its range, and \(C\) the reduced configuration-velocity coupling to the shift. For a region \(R\), the spatial and kinetic contributions are \(T^{\mathsf T}G_R T\) and \((TK^+)^{\mathsf T}M_R(TK^+)\). The shift contribution uses \(-K^+ C_R\) and \(\operatorname{sym}(C_R^{\mathsf T}K^+ C)-S_R\), with \(S_R\) from the shift square in the original velocity form. Include the explicit corner terms and the null-velocity correction. Check the sum against the original native ADM drift before contracting with the parent equations.

In the 64-panel average frame, the larger joint singular value is \(0.0429265\). The radial-flux matching equation supplies 87.99% and 87.48% of its signed drive in the smooth and even momentum columns. Across the three resolutions these shares stay within 87.60–88.05% and 87.39–87.57%, respectively. Normalizing the redundant primary equations before the 64-panel pullback gives the same radial-flux shares to the reported precision. The equation is the inner-minus-outer difference of \(F_r=\mathcal B_r p_{\rm face}+(6t-2\eta)/16\), where \(p_{\rm face}\) includes the original shift in the velocity. The null-velocity dressing of this primary row contributes less than \(1.61\times10^{-53}\) to either baseline parent contraction at 64 panels. The oriented corner-area terms have opposite signs and individual driving magnitudes more than 735 times the total drive. Summing the original primary contributions reconstructs the affine momentum correction within \(1.53\times10^{-44}\) in the joint phase norm.

Contract the original face kinetic and spatial integrands directly with the baseline parent covector and the affine-surface state. On the 64-panel average-frame trial the signed inner kinetic collar contributions are \((-3.56060\times10^{-5},-4.97761\times10^{-6})\), while the outer kinetic collar gives \((8.00206\times10^{-5},9.30057\times10^{-5})\). The spatial collar contractions are below \(1.88\times10^{-66}\) in these momentum columns. The combined kinetic collar term exceeds the net parent response, \((7.62664\times10^{-7},1.54806\times10^{-6})\), in both columns. The placement of the correction in the collar and the signed drive of its parent equation are distinct measurements.

In the same parent equation the kinetic contribution outside the collar is \((-4.36520,-8.64800)\times10^{-5}\). It cancels most of the collar term \((4.44147,8.80281)\times10^{-5}\). The two corner kinetic terms cancel in their sum to within \(2.45\times10^{-44}\). The total shift contribution driven by these momentum slots is below \(4.34\times10^{-89}\), and the direct null-velocity contribution is below \(7.88\times10^{-48}\). The inner-frame contraction reproduces each resolved kinetic term to the reported precision. The measured parent response is therefore resolved by the signed kinetic balance on this grid.

The [profile and ADM ancestry checkpoint](../../experiments/checkpoints/adm-stage-fifteen-profile-ancestry.json) contains the fixed-charge gauge replays, all radial profile differences, the primary-row contributions, and the direct kinetic decompositions.

Run the common-profile diagnostic with the fixed charge reference. It contracts the kinetic forms directly from the native tensor samples. Add `--trace-collar` to reassemble the regional ADM matrices and separately contract the full last derivative.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_profiles.py \
  --panels 16 32 64 --orders 24 32 --output ADM_STAGE_FIFTEEN_PROFILES.json
```

##### Independent exterior-grid and collar-test refinement

The 32-to-64 profile difference outside the collar is almost entirely on the inner-ball side. The inner ball accounts for 99.966% and 99.816% of that squared difference in the smooth and even momentum columns. The compact interval \([1/4,3/4]\) alone accounts for 87.50% and 86.65%, respectively. Hold the areal junction at \(r=1\), the proper half-width at \(1/8\), and the six initial charges at their saved values. Refine the compact radial knots in that interval, wholly below the inner collar edge \(7/8\). Keep the collar tensor and multiplier spaces, outer shell mesh, quadrature order 28, and ADM rank cutoffs fixed.

Use one union of all radial cuts for the crossed comparison. Transfer the canonical momentum tensor to the common order-24 and order-32 rules. Compare the affine and pairing-restored profiles separately in each gauge. Integrate the collar and exterior kinetic bilinear forms independently, using the two velocities obtained from the native Legendre map and the parent row and state as inputs. Evaluate the corners separately. Require their sum to recover the kinetic block of the original ADM action before comparing the cancellation across grids. Orient a single parent row by the sign of its full driving term for each packet.

For the independent collar test, retain the exterior grid and the physical tensor basis. Refine the proper lapse and shift smearings from four to eight subdivisions in the cell adjacent to the junction on each side. Evaluate the old and new test projections on a common union rule in those cells. Recover the original four-subdivision tests before assembling the refined constraint system. Measure the tensor-image leakage and the lapse and spatial Ward residuals of the new shift tests. Check whether the original stage-fourteen input lies on the new common lapse tangent. Any response from an independently prepared input also includes its measured change in the admissible state.

The accelerated runs use the optional FLINT backend for the same exact dyadic products and retain 52 decimal digits. On a dense test the two multiplication implementations give identical rounded entries. The original 64-panel state is resampled on the expanded comparison rule to separate changes in the sampling grid from changes in the ADM trial spaces.

On the 64-panel reference, direct integration of the collar, exterior, and corners reconstructs the native kinetic block within \(1.94\times10^{-52}\) in both gauges and both tensor charts. In the matched four-subdivision chart, the uncancelled fraction \(\lvert K_{\rm collar}+K_{\rm exterior}+K_{\rm corner}\rvert/(\lvert K_{\rm collar}\rvert+\lvert K_{\rm exterior}\rvert+\lvert K_{\rm corner}\rvert)\) is \(3.12\times10^{-9}\) for the smooth packet and \(5.25\times10^{-9}\) for the even packet. The corresponding baseline-chart fractions are 0.866% and 0.887%. The two gauges give the same fractions to the reported precision.

The 96-panel stage-fifteen pairing-restored profile differs from the 64-panel profile by 1.824% for the smooth packet and 1.435% for the even packet. With the affine correction alone the differences are 1.765% and 1.429%. Order-24 and order-32 comparisons give the same reported values. The exterior contains 92.1% and 96.9% of the squared pairing-restored differences. Both gauges reproduce the total correction norm \(4.06588\times10^{-5}\), and their full momentum profiles differ by at most \(3.64\times10^{-47}\) in the common norm. The stage-fourteen row derivatives after pairing restoration are below \(6.30\times10^{-43}\). The direct kinetic integrations reconstruct the 96-panel native block within \(7.58\times10^{-52}\). The uncancelled fractions in the matched chart are \(3.11\times10^{-9}\) and \(5.21\times10^{-9}\). The baseline chart gives 0.391% and 1.464%. The strong cancellation in the matched chart persists alongside a measurable change in the momentum shape.

The 96-to-128 pairing-restored profile differences are 1.106% for the smooth packet and 4.983% for the even packet. The absolute differences are \(1.971\times10^{-7}\) and \(1.821\times10^{-6}\), respectively. The affine-only differences are 0.681% and 4.990%, so the large even-packet change is already present before restoring the pairing. The two quadrature orders give the same reported differences. The collar contains 99.07% of the squared final even-packet change. The inner and outer sides of the collar contribute 48.90% and 50.17%, respectively. The seam-adjacent cells account for 0.038%, and the two largest shares are 20.59% in \([61/64,31/32]\) and 23.10% in \([33/32,67/64]\). This change occurs with the collar grid, tensor space, and multiplier space held fixed. The joint affine rank remains two. Its retained lower bound changes from \(2.22621\times10^{-7}\) on 64 panels to \(2.22584\times10^{-7}\) on 128 panels. The common-norm even-packet sequence has yet to show convergence.

Both 128-panel gauges reproduce the total correction norm \(4.06541\times10^{-5}\) and agree within \(5.36\times10^{-47}\) in the common norm. Both gauges reproduce the reported 64-to-96 and 96-to-128 momentum-packet differences. The stage-fourteen row derivatives after pairing restoration stay below \(7.34\times10^{-42}\). The direct kinetic integrals reconstruct the native kinetic block within \(2.00\times10^{-50}\). The matched-chart uncancelled kinetic fractions are \(3.08\times10^{-9}\) and \(5.79\times10^{-9}\). The regional kinetic terms retain their opposite signs and similar magnitudes throughout the sweep. The baseline-chart fractions are 0.274% and 1.761%. The even-packet cancellation remainder varies with exterior refinement. The full profile and the kinetic remainder give separate convergence diagnostics.

The four-subdivision projection control at 16 exterior panels reproduces the original lapse and shift matrices within \(3.55\times10^{-49}\) in Frobenius norm. The Hamiltonian drift intertwines to \(7.69\times10^{-40}\) and the fixed-charge packet to \(1.38\times10^{-49}\). The common lapse tangent loses no directions in this control.

For a fine test tensor matrix \(W\) on the union rule and orthonormal frozen tensor samples \(P\), form \(E=W-PP^{\mathsf T}W\). Use \(C^{\mathsf T}W^{\mathsf T}WC=I\) to count representable directions from the square roots of the eigenvalues of \(C^{\mathsf T}E^{\mathsf T}EC\). The residual includes any components of \(PP^{\mathsf T}W\) outside the test support. Count directions below the same \(10^{-10}\) threshold as the primary constraints.

On 16, 96 and 128 exterior panels the eight-subdivision multiplier space has 13 independent lapse and 44 independent shift tests per face. Their representable subspaces have dimensions 5 and 20, respectively, exactly the dimensions of the embedded four-subdivision tests. The normalized projection losses reproduce to 16 reported digits when the exterior grid changes. The first excluded residual exceeds 0.113 for lapse and 0.047 for shift on both faces. The normalized lapse Ward residual is approximately \(1.5\times10^{-4}\) and the spatial Ward residual approximately \(3.1\times10^{-4}\). At fixed tensor resolution the new multiplier directions change the discrete constraints. The physical stage-fifteen comparison stops at this check.

The [independent-refinement checkpoint](../../experiments/checkpoints/adm-stage-fifteen-independent-refinements.json) records the common-norm profile checks, direct kinetic integrations, and multiplier image and Ward tests.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_profiles.py \
  --panels 64 96 128 --orders 24 32 --collar-test-subdivisions 8 \
  --output ADM_STAGE_FIFTEEN_INDEPENDENT_REFINEMENTS.json
```

##### Stage-fifteen drive and response on a common collar

Keep the six initial boundary charges and proper half-width \(1/8\) at their previous values. Replay both gauges from the saved stage-fourteen states on 96 and 128 panels. Pull the normalized stage-fifteen rows and their parent ADM covectors back to the native tensor coordinates. Transport their metric and momentum slots with the same weighted tensor rule as the states. Use the identical radial cuts on \([7/8,1]\) and \([1,9/8]\), including the existing junction subdivisions. The discrete collar inner product uses the background radial measure and angular tensor weights. Compare both gauges at Gauss order 24 and repeat the average-frame comparison at order 32. The full native row action also includes the exterior, corner and auxiliary slots.

For each grid let \(R\) be the two normalized preservation rows in the joint fit, \(z\) the stage-fourteen state, \(b\) the affine target, and \(P\) the projector onto the locked tangent. Factor \(RP=U\Sigma V^{\mathsf T}\). Write the collar momentum update as \(F d\), where \(d=U^{\mathsf T}(b-Rz)\), \(G=\Sigma^{-1}\), \(S\) samples the right singular directions in the common collar, and \(F=SG\). Align signs by the common-collar right-mode overlaps. With bars denoting grid averages, use the exact identity
\[
\Delta(Fd)=\bar F\,\Delta d+\bar S\,\Delta G\,\bar d+\Delta S\,\bar G\,\bar d.
\]
The native affine fit and the independently sampled momentum update verify the identity. The reconstructed collar difference agrees with the independently sampled affine difference within \(1.23\times10^{-52}\). The fixed-charge residual is below \(1.92\times10^{-50}\). The signed share of a term is its inner product with the total affine change divided by the squared norm of that change. Pairing restoration is tracked separately.

| Term in the even-packet affine difference | Common collar norm | Signed share |
|---|---:|---:|
| Drive change | \(7.74110\times10^{-6}\) | 173.619% |
| Change in inverse singular values | \(7.19725\times10^{-6}\) | −73.636% |
| Change of sampled response directions | \(6.98900\times10^{-9}\) | 0.017% |
| Reconstructed affine difference | \(1.81236\times10^{-6}\) | 100% |

The two diagonal collar mode cosines exceed 0.99999994. The smaller singular value changes from \(2.22588\times10^{-7}\) to \(2.22584\times10^{-7}\). The larger one drops from 0.0383649 to 0.0314407. The drive and response-strength terms partially cancel. The rotation term has a norm of 0.386% of the affine difference. The absolute even-packet discrepancy between gauges in any of the three affine terms is below \(8.97\times10^{-47}\). After pairing restoration, the full even-packet difference in the collar is \(1.81291\times10^{-6}\). The pairing contribution has norm \(1.84537\times10^{-8}\) and a signed share of 0.0356% along the full difference.

Orient each original row using its collar overlap before comparing the normalized affine residuals. For the even packet the baseline residual changes in magnitude from \(1.38599\times10^{-6}\) to \(1.12524\times10^{-6}\), and the matched row changes from \(3.68959\times10^{-12}\) to \(4.06400\times10^{-12}\). Splitting the modal drive change again gives collar correction norms \(8.52\times10^{-6}\) from changes in those residuals and \(2.19\times10^{-6}\) from the left singular basis. These terms also combine as vectors.

The parent-row contraction locates the sensitivity further. In the baseline row's larger-singular-value channel, the change of the collar covector contributes \(-1.711\times10^{-5}\) to the drive, and the change of the collar state contributes \(-9.88\times10^{-8}\). The exterior, corner and auxiliary remainder contributes \(+1.746\times10^{-5}\) in the same orientation. These components explain why changes in the preservation equation can alter the drive even when the projected correction direction remains aligned.

The [collar-transport checkpoint](../../experiments/checkpoints/adm-stage-fifteen-collar-transport.json) records both gauge replays, the physical norm checks, and the residuals.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_profiles.py \
  --panels 96 128 --orders 24 32 --transport-collar \
  --output ADM_STAGE_FIFTEEN_COLLAR_TRANSPORT.json
```

##### Sensitivity to cancellation in the two preservation rows

🟢 [Done] Adapt the comparison matrix of De Luca, Silverstein and Torroba, [A Frontier de Sitter model in M theory, §5.1.2, Eqs. (5.25)–(5.28)](https://arxiv.org/pdf/2612.30255v1#page=47). Their calculation bounds how two groups of fields respond to residual forces after accounting for a warp constraint. Inverting their displayed matrix gives \(M^{-1}j=(4.43714\times10^{-6},7.56531\times10^{-5})\), consistent with their rounded upper bounds. This arithmetic check assumes their inputs. Their stability argument depends on the effective theory and source matching in that compactification. Here the positive matrix comes from the minimum-norm fit to the ADM rows. It gives no sign information about the gravitational Hamiltonian.

Use the [stored common-collar calculation](../../experiments/checkpoints/adm-stage-fifteen-collar-transport.json) at proper half-width \(1/8\) and the same six initial charges. The two rows refer to the baseline and matched tensor/test spaces within each gauge. In the right singular basis the projected rows are \(A=U\Sigma\). Recover each column of \(U^{\mathsf T}\) from the chart's saved modal contribution divided by its signed original drive. Check orthogonality and replay all four signed affine updates against the saved modes. Work at 40 decimal digits on inputs rounded to 16 significant digits. The norm below is the locked tangent norm before pairing restoration, distinct from the sampled collar norm used for the grid difference.

Write \(D_{ii}=\|A_i\|\), \(B=D^{-1}A\), \(\rho=B_1 B_2^{\mathsf T}\) and \(t=D^{-1}(b-Rz)\). Fitting the baseline first and the matched equation in its kernel gives
\[
  \|x\|^2=t_1^2+\frac{(t_2-\rho t_1)^2}{1-\rho^2}.
\]
Split each original drive into the transported collar parent contraction \(c_i\) and its complement \(e_i=(b-Rz)_i-c_i\), which includes the exterior, corners and auxiliary slots. Hold \(A\) fixed. Allow independent relative perturbations bounded by \(\epsilon\) on each of the four terms. For a control, give both terms within each row the same fractional perturbation and let the two rows vary independently. Set
\[
 M=\begin{pmatrix}1&-|\rho|\\-|\rho|&1\end{pmatrix},\qquad
 j_{\rm independent}=D^{-1}(|c|+|e|),\qquad j_{\rm shared}=|t|.
\]
For either choice, \(\|\delta x\|/\|x\|\le\epsilon\sqrt{j^{\mathsf T}M^{-1}j}/\|x\|\). Indeed the squared change is \(\delta t^{\mathsf T}(BB^{\mathsf T})^{-1}\delta t\). For two rows one can choose the signs of the perturbations to maximize the cross term while saturating both component bounds. This makes the bound sharp for each stated error model. The regression checks all 16 independent sign choices on a separate rectangular system, including a signed rescaling of the rows.

| Exterior panels | Packet | \(1-\lvert\rho\rvert\) | Matched increment in the baseline kernel | Independent gain | Shared gain |
|---:|---|---:|---:|---:|---:|
| 96 | Smooth | 0.708549 | \(3.39630\times10^{-7}\) | \(1.49208\times10^8\) | 1.18086 |
| 128 | Smooth | 0.708516 | \(2.86731\times10^{-7}\) | \(1.49118\times10^8\) | 1.17937 |
| 96 | Even | 0.708549 | \(5.56889\times10^{-6}\) | \(1.50605\times10^8\) | 1.24346 |
| 128 | Even | 0.708516 | \(7.35263\times10^{-6}\) | \(1.50808\times10^8\) | 1.26358 |

The average and inner gauges at order 24 and the average gauge at order 32 agree at the displayed precision. The baseline projected norm falls from 0.0383649 to 0.0314407 while the matched norm stays near \(2.327\times10^{-7}\). The normalized rows remain well separated. For the even packet on 128 panels, perturbing the baseline terms alone gives a gain of 380, while the matched terms alone give \(1.50808\times10^8\). A 1% target on this affine update would require an independent fractional error budget of \(6.63\times10^{-11}\) in the worst case. This is a stress test. Actual discretization errors can be correlated and the projected rows also change. The gain does not explain the measured 4.98% profile difference by itself.

Run `python3 -B experiments/einstein_stage_fifteen_comparison.py` for the archived cases. An optional path accepts a fresh two-grid transport checkpoint.

The following calculation evaluates the original action on one rule for both grids and tracks the signed cancellation through the affine solve. [Regional action analysis](#regional-adm-action-on-a-common-quadrature)

##### Regional ADM action on a common quadrature

At fixed proper half-width $1/8$ and the six reference charges, prepare the same stage-fourteen state for both frame gauges on each of the 96- and 128-panel grids. Each grid contains a baseline trial space and a space with matched metric, lapse and shift refinement. For each stage-fifteen row, let $a=L C_{\mathrm{inh}}F^{-1}$ be the native covector of the preceding preservation equations, with $F$ the gauge pushforward. Let $z$ be the native state after projection onto the inherited affine surface. The signed drive contribution from a Hessian term $H_i$ is $-a J H_i z$, where $J$ is the canonical Poisson matrix. The remaining null-velocity term follows from the original seam constraint. Compare the sum with the archived affine drive at each quadrature order.

Evaluate the tensor amplitudes and radial jets on the union of the two meshes with the same Gauss–Legendre rule on each panel. Keep the native chart, lapse map, kinetic inverse on its range and shift coefficients fixed as the quadrature order changes. The spatial and kinetic terms split by integration domain. The shift square includes a term with the global momentum-to-shift response. Use half of each mixed bilinear term in the associated region so that the regional shift Hessians sum to the original symmetric Hessian. Evaluate the oriented embedding terms on the two sides of the joint and retain the explicit seam null velocity as a separate term.

For the grid comparison, let $Q_n$ carry the two signed original row drives to the even-packet affine correction in the common physical collar norm. If $d_n=\sum_i d_{n,i}$, then
$$
  Q_{128}d_{128}-Q_{96}d_{96}
  =\sum_i \bar Q\,(d_{128,i}-d_{96,i})+(Q_{128}-Q_{96})\,\bar d .
$$
Use the same $Q_n$ within a fixed-grid quadrature sweep. Measure cancellation by the cosine of the regional change vectors and measure their signed effect by projecting on the observed update. Each refinement supplies deterministic changes in the terms. Pairing restoration remains a separately evaluated correction.

The common rules use 24, 28 and 32 points per panel at 52 decimal digits. For the two-grid comparison, reconstruct values and the two spatial jets within each native panel from the stored order-28 Gauss samples. Recompute the shift projection using the original shift tests. Evaluate the same action directly from the spline jets on 96 panels as a separate control. The archived native momentum calculation gives a second check on both grids. Its 144 kinetic terms agree within $4.95\times10^{-20}$ using the archived precision. [Regional ADM checkpoint](../../experiments/checkpoints/adm-stage-fifteen-regional-action.json)

| Original even-packet row | Change in collar drive | Change in exterior drive | Change in total drive |
|---|---:|---:|---:|
| Baseline | $-1.55000933\times10^{-5}$ | $+1.52393494\times10^{-5}$ | $-2.60743950\times10^{-7}$ |
| Matched | $-3.23266572\times10^{-6}$ | $+3.23266609\times10^{-6}$ | $+3.74410084\times10^{-13}$ |

The entries use the original row orientations aligned on the collar. The kinetic terms account for the displayed changes. The matched row retains $5.79\times10^{-8}$ of the sum of the magnitudes of the opposing changes. The corresponding fraction for the baseline row is $8.48\times10^{-3}$. After projection into the common collar, the collar and complementary change vectors have norm about 14.50 each, cosine $-0.999999999999865$, and a surviving fraction of $2.94\times10^{-7}$. The joint and seam changes contribute norms below $4.49\times10^{-36}$ and $1.49\times10^{-44}$, respectively, in the sampled momentum profile.

The two gauges agree term by term within $1.22\times10^{-46}$. The regional sum reproduces the archived drives within $3.24\times10^{-50}$ with the sampled reconstruction. The direct 96-panel integrations agree with the sample reconstruction within $3.28\times10^{-46}$ for each regional term. On that direct control, changing the quadrature alters the even-packet collar update by at most $4.36\times10^{-44}$. The resolved finite grid changes remain stable across all three quadrature orders. The common-node calculation holds the underlying discrete constraints and state fixed during the quadrature sweep.

At fixed original-row coordinates, the change in drive contributes 292.55% along the observed affine update difference. The change in the response operator contributes −192.55%. Their vector sum reproduces the measured $1.81236\times10^{-6}$ affine difference in the collar within $3.67\times10^{-44}$ in both gauges. This split places the left singular basis change in the operator because the drive uses the original preservation rows. The previous calculation used the modal drive. Adding the separately evaluated pairing update gives the archived full collar difference $1.81291\times10^{-6}$. The pairing term supplies 0.0356% along the full difference.

To rebuild the local replay files, use the same stage-fifteen profile entry point with action checkpoint export. Then run the regional quadrature for each grid and trial space. The local checkpoint files contain native matrices and require several gigabytes of storage.

```bash
python3 -B experiments/einstein_stage_fifteen_profiles.py \
  --panels 96 128 --orders 24 32 --transport-collar \
  --action-checkpoints action-inputs --output transport.json
mkdir -p action-integrals action-direct
for panels in 96 128
do
  for variant in baseline paired4
  do
    python3 -B experiments/einstein_stage_fifteen_action_replay.py \
      action-inputs "$panels" "$variant" --from-native-samples --orders 24 28 32 \
      --output "action-integrals/$panels-$variant.json"
  done
done
for variant in baseline paired4
do
  python3 -B experiments/einstein_stage_fifteen_action_replay.py \
    action-inputs 96 "$variant" --orders 24 28 32 \
    --output "action-direct/96-$variant.json"
done
python3 -B experiments/einstein_stage_fifteen_action_compare.py \
  action-integrals action-inputs --direct-control action-direct --include-integrals
```

##### Baseline row normalization and fixed stage-fourteen data

Keep the proper half-width $1/8$ and the six initial charges. Treat the archived 96-panel stage-fourteen packet as a fixed input for exterior refinement. Transfer the metric and canonical momentum tensor profiles onto the union of the radial panels using the radial and angular tensor weights. Obtain coordinates on the target grid with the transpose of the weighted sampling map. Keep the boundary data and explicit shifts fixed when their variables agree. Use a 96-to-96 transfer to measure the numerical error. Test the transported state against the original ADM equations, inherited preservation rows and stage-fourteen rows without restoring compatibility by a new affine fit. For collar refinement, keep the exterior grid fixed. Compare nested proper collar tests on the same tensor space first. In a separate 16-panel test, refine the tensors with the tests and embed the old proper shift functions in the new spline space. Transport their conjugate momenta by the dual map and verify the canonical pairing.

For the baseline stage-fifteen row, take $a=L C_{\rm inh}/\|L\|$ from its original ADM preservation equation. Here $L$ is the lift of the normalized row to the multiplier-annihilating combination of inherited equations. Let $P_{\rm inh}$ preserve the local inherited data and $P$ preserve the full data fixed in the paired fit. With $D$ the ADM Hamiltonian drift, define
$$
  h=aD,\qquad N=\|hP_{\rm inh}\|,\qquad B=\|hP\|,\qquad \|RP\|=B/N.
$$
The local row and the joint tangent have independent roles in this identity. Contract the original regional action with the unit covector witness of each norm. Verify that the regional spatial, kinetic, shift, joint and seam terms sum to the corresponding derivative. Tracing the row through the preservation chain also gives its contributions from the original primary constraints.

| Exterior panels | $N$ before the joint restriction | $B$ after the joint restriction | Normalized projected row $\|RP\|$ |
|---:|---:|---:|---:|
| 96 | 38.6431392 | 1.48254007 | 0.0383648974 |
| 128 | 47.1528175 | 1.48251536 | 0.0314406526 |

Both gauges give these values. Each exterior grid uses the tangent of its archived native preparation. The norm identity depends on that tangent and the Hamiltonian derivative. Using the exact midpoint product rule for $B/N$, the increase in the normalization accounts for 99.992% of the fall in the projected row norm. The unit-parent ADM derivative after the joint restriction changes by only 0.00167%. The normalized row still reconstructs the ADM derivative on the locked tangent within $4\times10^{-40}$ in the tested grids.

The original action locates the change in $N$ in the remaining kinetic contribution after cancellation. Along the locally inherited witness, the collar and exterior terms are $7.6286973\times10^6$ and $-7.6286560\times10^6$ on 96 panels, and $4.4101184\times10^7$ and $-4.4101134\times10^7$ on 128 panels. Their joint remainder increases by 8.32303. The oriented corner kinetic term adds another 0.186644 to the increase of $N$. Along the jointly constrained witness the collar change is $+0.0280901$ and the exterior change is $-0.0281148$. The radial-flux matching contribution in the primary-row trace of this latter witness changes from 1.26118446 to 1.26115047. Direct regional action sums reproduce both norm witnesses in both gauges at both orders.

The correction equation is invariant under rescaling a preservation row and its right side together. In the archived calculation with separately prepared states, fitting the baseline first gives an even-packet collar momentum norm of $3.60733\times10^{-5}$ on 96 panels and $3.57372\times10^{-5}$ on 128 panels. The increment from the matched row within the kernel of the baseline increases from $5.55900\times10^{-6}$ to $7.33972\times10^{-6}$. Its change supplies 96.55% of the signed projection on the observed affine profile difference. Both frame gauges reproduce the archived correction by summing the two updates. This diagnostic uses the recorded per-grid states and companion constraints.

The 96-to-96 replay reproduces the even-momentum tensor within $1.20\times10^{-49}$ in the common radial norm. With the collar held fixed, transfer to 128 exterior panels leaves a $2.06148\times10^{-5}$ even-momentum profile discrepancy in both trial spaces. The loss from restricting the projected momentum to the new lapse tangent is $1.43491\times10^{-5}$ in both trial spaces. The even-packet momentum moments change by $8.65\times10^{-14}$. The baseline inherited-row defect is $2.50\times10^{-11}$ in both gauges, led by the thirteenth preservation row with residual $2.38\times10^{-11}$. The matched chart's inherited-row defect is $4.18\times10^{-16}$. The endpoint residual is below $5.27\times10^{-50}$ for the even momentum column. The retained endpoint data therefore survive the operation while the saved bulk momentum and preservation conditions fail the fixed-state comparison.

A test-only exterior control evaluates the original compact lapse Hessians on the frozen 96-panel metric, with no projection to a finer trial chart. With 98, 132 and 194 proper lapse tests, the largest unit-test residual of the even momentum column is $1.95\times10^{-70}$, $1.17\times10^{-21}$ and $1.85\times10^{-21}$, respectively. The 194-test family uses exterior knots nested with the 96-panel family. The even displacement column gives $2.51\times10^{-52}$, $2.85\times10^{-19}$ and $7.81\times10^{-19}$. This direct lapse test isolates one contribution of the larger test space from the loss caused by changing the tensor representation.

At fixed exterior resolution and frozen 96-panel tensors, the two refined proper collar test spaces represent only 5 lapse and 20 shift directions per face. At 8 subdivisions the requested dimensions per face are 13 and 44, and at 16 subdivisions they are 29 and 92. The largest normalized spatial Ward residual rises from $3.14\times10^{-4}$ to $6.12\times10^{-4}$. The particular even momentum state has shift-test residuals below $2.24\times10^{-44}$. A small residual on that packet coexists with a failure of the operator Ward test on the larger space.

With the exterior grid held at 16 panels, enriching the collar tensors together with the tests restores the tensor image and Ward identities at 8 and 16 subdivisions of the two seam-adjacent cells. Use the archived 16-panel stage-fourteen packet as the coarse input. Re-encoding it on the shared quadrature changes the metric norm by at most $1.86\times10^{-31}$ and the momentum norm by at most $2.39\times10^{-33}$. Keep that representation fixed in the independent collar trials.

| Matched collar subdivisions | Largest transferred momentum discrepancy | Largest normalized primary residual | Largest spatial Ward residual |
|---:|---:|---:|---:|
| 8 | $1.22\times10^{-37}$ | $2.80\times10^{-37}$ | $2.84\times10^{-44}$ |
| 16 | $1.49\times10^{-37}$ | $2.57\times10^{-37}$ | $2.44\times10^{-43}$ |

The normalized primary and original dressed ADM checks agree between the two gauges. The table certifies the state transfer and primary compatibility in the smaller matched model. Higher preservation and the corresponding fixed-state stage-fifteen correction require a separate check.

The exterior trial spaces fail to carry the fixed 96-panel tensor state and its inherited rows at the shared level of accuracy. The frozen-tensor collar tests fail the independent representation and Ward checks. The older native fits use their respective prepared states. They give diagnostics of the direction and magnitude of the affine change, while the fixed-state comparison requires resolving the compatibility failures above. [Fixed-state ADM checkpoint](../../experiments/checkpoints/adm-stage-fifteen-fixed-state.json)

The experiment entry points are [the exterior replay and action witness](../../experiments/einstein_stage_fifteen_fixed_state.py) and [the collar refinement](../../experiments/einstein_stage_fifteen_fixed_collar.py). The exterior replay uses the native stage-fourteen and transport checkpoints exported by the stage-fifteen profile calculation. The collar calculation can import the archived 16-panel packet and can run the two primary gauges without repeating the higher preservation chain.

### Nested exterior meshes with one stage-fourteen state

Fix the proper collar half-width at $1/8$, the initial six boundary charges and the four-piece matched collar. Double the number of exterior panels from 16 to 32 to 64. The exact rational knots of each coarser exterior mesh are included in the next mesh. Evaluate the coarse tensor functions on the fine Gauss panels, take their overlap with the fine orthonormal tensor chart and check reconstruction before restricting to the fine lapse tangent. Keep the discarded lapse components as explicit constraints on both the metric and its canonical momentum. Include the corner and common shift slots in the phase-space map.

In the 16-panel baseline coordinates, assemble the endpoint conditions and all inherited rows through stage 14 from both collar charts and both gauges. Fit the four packet columns to this single affine system with the initial charges held fixed. Use the archived packet to define two displacement and two momentum projections and the bulk canonical pairing. Freeze the result before evaluating any stage-fifteen response. The signed derivative of the normalized ADM parent row gives the drive. Reintegrate its collar, exterior and corner kinetic terms and verify their sum with the other phase-space terms against the original derivative. Test the correction on each mesh's full locked tangent and on the shared tangent with its displacement projections and all eight weak momentum moments held fixed. In each tangent, impose the baseline row first and measure the matched-row increment in its kernel. Compare the complete radial momentum functions with $r^2\,dr$ times the angular tensor weights on the union of all panel edges. Use Gauss orders 24 and 32 for this comparison and order 28 for the action.

At 52 working digits and a row cutoff of \(10^{-18}\), the joint stage-fourteen system has rank 305 in the 1,076-dimensional coarse coordinates. The four master projections bring the rank to 309. The worst constraint or endpoint residual is \(5.36\times10^{-22}\). The bulk canonical pairing differs from the reference by \(1.44\times10^{-56}\). The transfer reconstructs the coarse tensor basis within \(9.04\times10^{-19}\) on every target. The full even displacement profile moves by \(9.11\times10^{-3}\) from its archived norm of \(6.90\times10^{-2}\) during preparation, and the eight weak moments of the even momentum column move by \(1.75\times10^{-8}\). The resulting profiles are shared across the three meshes.

| Exterior panels | Baseline ADM drive, even momentum | Matched ADM drive, even momentum |
| ---: | ---: | ---: |
| 16 | \(3.6858413441\times10^{-5}\) | \(1.3846138618\times10^{-10}\) |
| 32 | \(3.6858188038\times10^{-5}\) | \(1.3846138629\times10^{-10}\) |
| 64 | \(3.6858038166\times10^{-5}\) | \(1.3846138639\times10^{-10}\) |

Both gauges reproduce the displayed drives. The baseline drive changes by \(1.02\times10^{-5}\) in relative magnitude across the tested meshes. The matched drive changes by \(1.52\times10^{-9}\) in relative magnitude. The adjacent matched differences are both about \(1.05\times10^{-19}\). In the even momentum column, contracting the original ADM derivative and using the affine preservation row agree within \(3.45\times10^{-24}\) in the matched chart. These values test the finite-mesh drive at fixed input.

Direct integration of the matched collar, exterior and corner kinetic terms leaves \(1.95\times10^{-9}\), \(1.83\times10^{-9}\) and \(2.44\times10^{-9}\) of the sum of their magnitudes on the 16-, 32- and 64-panel meshes. Adding the remaining ADM terms reproduces the matched drive within \(3.45\times10^{-24}\). The compensated drive stays stable across the tested meshes while the fraction left by the three kinetic terms varies. After imposing the baseline row on the shared tangent, the remaining normalized matched drive changes from \(-1.32402782\times10^{-11}\) to \(-1.32402800\times10^{-11}\). Both gauges reproduce these values.

| Exterior panels | Even momentum increment on the mesh tangent | Profile difference from the preceding mesh | Difference relative to the finer profile |
| ---: | ---: | ---: | ---: |
| 16 | \(2.62893\times10^{-5}\) |  |  |
| 32 | \(2.63545\times10^{-5}\) | \(1.03688\times10^{-6}\) | \(3.93\%\) |
| 64 | \(2.63440\times10^{-5}\) | \(5.51119\times10^{-7}\) | \(2.09\%\) |

The differences are norms of subtracted radial functions. The 32-to-64 difference is 53.2% of the 16-to-32 difference, and 98.6% of its squared norm is outside the collar. Solving in the shared tangent gives a smaller correction with a relative profile change below \(7\times10^{-8}\) on both mesh pairs. Its lock conditions hold the common stage-fourteen rows, the four master projections and the eight weak momentum moments. The mesh tangent is the baseline trial space with the assembled endpoint, inherited and master-data locks for that mesh. The improvement across one pair of refinements supports a further exterior test with the frozen state.

The even momentum gap for the full correction after restoring the bulk pairing decreases from \(4.53931\times10^{-6}\) to \(1.71586\times10^{-6}\), or from 11.9% to 4.52% of the corresponding finer profile. On the finest pair 95.2% of the squared full difference lies outside the collar. Gauss orders 24 and 32 agree at the displayed precision for both comparisons. The largest gauge difference of the matched and full momentum profiles is \(5.12\times10^{-47}\). The corrected states retain the inherited rows within \(5.36\times10^{-22}\) and satisfy the added stage-fifteen rows within \(7.63\times10^{-52}\). The native profile differences are still resolved on the last mesh pair. Extend the mesh to 128 panels and test whether the frozen state survives the added exterior rows before another comparison. [Numerical checkpoint](../../experiments/checkpoints/adm-stage-fifteen-nested.json)

For two nonzero momentum corrections \(v\) and \(w\) in the common radial norm, the squared gap is
\[
\|v-w\|^2=(\|v\|-\|w\|)^2+\|v\|\|w\|
\left\|\frac{v}{\|v\|}-\frac{w}{\|w\|}\right\|^2.
\]
The second term measures the change in the normalized profile. It accounts for 99.61% and 99.96% of the squared matched-increment gaps on the 16-to-32 and 32-to-64 pairs. For the full paired correction the corresponding fractions are 96.46% and 99.48%. These values follow from the three-mesh checkpoint. The exterior part of the matched gap falls from \(7.43\times10^{-7}\) to \(5.47\times10^{-7}\), a factor of 0.736. The collar part falls by a factor of 0.091. Track the normalized radial profile as the exterior space gains directions, alongside the drive remaining after the baseline constraint and the strength of the matched row in its kernel.

### Extending the frozen state to 128 exterior panels

The extension checks the saved phase against the additional lapse normals, endpoint equations and inherited ADM rows before applying any new correction. Record the metric and momentum lapse residuals separately. Evaluate the stage-fourteen row directly in both gauges. If the frozen phase passes, keep its coordinates and add the new homogeneous rows to the correction tangent. If it fails, augment the joint affine preparation while retaining the earlier equations, the initial charges, the four master projections and the bulk canonical pairing. Verify every mesh after the extension. A new preparation requires repeating the old correction comparisons on the new shared input.

The recomputed three-mesh preparation reproduces rank 305 and the recorded maximum residual \(5.36\times10^{-22}\). At 128 panels the tensor reconstruction errors remain below \(9.87\times10^{-19}\), and the lapse normal ranks remain 19 and 29 in the baseline and matched charts. Testing the untouched state gives an even momentum residual through stage 13 of \(2.94\times10^{-8}\) in the baseline chart and \(4.57\times10^{-13}\) in the matched chart. The largest lapse normal component over the four packet columns is \(9.21\times10^{-20}\). The two gauges reproduce the same constraint defects. The raw and affine baseline drives differ by \(3.23\times10^{-7}\) on this inadmissible input, so the four meshes require a joint preparation before another stage-fifteen comparison.

The even momentum baseline residual first crosses the preparation tolerance in the primary block. The largest individually normalized ADM equations in this block are radial-flux matching at \(2.05\times10^{-14}\), tangential-flux matching at \(1.17\times10^{-14}\) and the two tangential boundary charge equations at the same scale. The added rows grow along the odd preservation stages. The norms at stages 1, 3, 5 and 13 are \(2.27\times10^{-15}\), \(2.52\times10^{-13}\), \(1.28\times10^{-11}\) and \(2.82\times10^{-8}\). Both gauges reproduce the sequence. The corresponding residuals are smaller in the matched chart.

The joint four-mesh preparation adds 22 directions. The joint rank is 327 before the four master projections, and the maximum residual is \(9.20\times10^{-20}\). The charge coordinates are preserved, the master projections change by less than \(1.36\times10^{-54}\), and the restored bulk pairing agrees within \(4.39\times10^{-56}\). The preparation moves the full even displacement by 69.3% relative to its three-mesh norm and changes the even momentum measurement by \(4.16\times10^{-5}\) in relative norm. The four-mesh response therefore uses a newly frozen state and repeats the three earlier meshes on that same input.

To control the displacement change, vary one displacement column at a time. In addition to the common constraints and the charges, hold its pairing with the other three columns fixed. These are linear conditions for a single-column update. Apply the spectral factor \(s/(s^2+\lambda^2)\) to the projected displacement response and check the proposed changes against the original constraints at 52 digits. Both momentum columns stay fixed. With \(\lambda/s_{\max}=10^{-2},10^{-3},10^{-4}\), the remaining even displacement discrepancies are 3.74%, 2.97% and 2.09% of the old norm. The corresponding extra phase norms are \(2.77\times10^{-3}\), \(4.79\times10^{-3}\) and \(3.08\times10^{-2}\). The middle setting gives most of the displacement recovery with a smaller phase change. Use it as a second frozen input for the finest-pair check.

On the joint four-mesh state, the signed matched ADM drive in the even momentum column stays near \(1.116988165\times10^{-9}\), with relative spread \(9.91\times10^{-10}\) over the full mesh sequence. The normalized matched-model correction after the baseline condition is stable in norm on the last two meshes. Its radial shape retains a resolved difference.

| Exterior panels | Matched increment norm | Matched profile gap | Full paired profile gap |
| ---: | ---: | ---: | ---: |
| 16 | \(1.60829\times10^{-4}\) |  |  |
| 32 | \(1.61012\times10^{-4}\) | 3.931% | 4.326% |
| 64 | \(1.60980\times10^{-4}\) | 2.092% | 2.387% |
| 128 | \(1.61016\times10^{-4}\) | 2.104% | 2.400% |

The gaps divide the norm of each profile difference by the norm on the finer mesh. On the finest pair the exterior accounts for 98.3% of the squared matched gap and 98.0% of the squared full gap. The normalized shape accounts for more than 99.98% of each squared gap. The matched exterior difference changes from \(3.344\times10^{-6}\) to \(3.359\times10^{-6}\) over the last two pairs. The gauges agree within \(8.31\times10^{-47}\) for the even momentum profiles. The inherited rows after correction hold within \(2.17\times10^{-21}\) and the added rows within \(7.32\times10^{-52}\). The finest pair resolves a plateau in radial profile differences for this preparation.

The radial band \([1/4,1/2]\) contains 74.0% of the squared finest matched gap. The angular trace coefficient \(c\) contributes 83.6% after summing over the full radius. Their intersection therefore contains at least 57.6% of the squared gap. Gauss orders 24 and 32 reproduce these fractions. This identifies a restricted part of the exterior tensor space for testing the response directions.

The shape-controlled state preserves the four-mesh rows within \(9.18\times10^{-20}\) and the bulk pairing within \(4.39\times10^{-56}\). Its even momentum column is identical to that of the joint state. The affine matched momentum correction and its 2.104% finest-mesh gap are the same on the two preparations. For the full correction after pairing restoration, the finest-mesh gap changes from 2.400% to 2.929%.

An independent sum of the matched ADM action terms at 64 and 128 panels reproduces the raw drive within \(9.66\times10^{-25}\). The remaining fraction of the regional kinetic terms changes from \(2.31\times10^{-8}\) to \(3.96\times10^{-9}\). On the common tangent, with the measured weak momentum moments held fixed, the finest-pair matched momentum difference is \(5.15\times10^{-14}\), or \(1.45\times10^{-7}\) relative to the fine correction. This motivates comparing the response directions gained on the mesh-dependent tangents. [Four-mesh numerical checkpoint](../../experiments/checkpoints/adm-stage-fifteen-nested-128.json)

The prepared coordinates are available for the [joint phase](../../experiments/checkpoints/adm-stage-fifteen-nested-128-state.json) and the [shape-controlled phase](../../experiments/checkpoints/adm-stage-fifteen-nested-128-shape-state.json). To reproduce the state control from the coarse and joint preparations, use `probe-shape --shape-damping 0.001 --candidate-work /path/to/shape-controlled` with the same coarse `--source-state`. To trace the rejected input, use `trace-input --panels 128` with that coarse source and the standard full preservation exports.

Use the original 16-, 32- and 64-panel preparation as the source checkpoint. The replay writes the exact working-precision coordinates in a portable JSON file as well as the local binary checkpoint with the row space. The portable file records the coordinate chart and packet order. If the binary checkpoint is missing, use the `fit --frozen-phase` path to reconstruct and verify the locks without moving the stored phase.

The [nested replay](../../experiments/einstein_stage_fifteen_nested.py) reads trusted local ADM checkpoints. Generate standard exports with the [stage-fifteen profile calculation](../../experiments/einstein_stage_fifteen_profiles.py), for example in two runs with `--panels 16 32` and `--panels 16 64`, both with `--orders 24 32 --transport-collar --action-checkpoints /path/to/adm-archive` and distinct `--output` paths. Run the following from the repository root.

```sh
for phase in transfer fit audit-native audit; do
  OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_nested.py \
    "$phase" --archive /path/to/adm-archive --work /path/to/nested-replay
done
```

For the 128-panel check, export the new chart and chain with the same profile command using `--panels 64 128`. Include 128 in the `transfer` phase and keep a copy of the coarse binary checkpoint at a separate path. Run `extend --panels 16 32 64 128 --source-state /path/to/coarse/shared-state.pkl` with the enlarged work directory. The extension record gives the defects of the untouched input and the changes after any joint preparation. If the phase is retained, an `audit-native` run on 64 and 128 panels suffices for the new comparison. A changed phase calls for the full four-mesh audit.

The radial transfer now contracts one measure-weighted interpolation stencil per panel. Its adjoint uses the transpose of that very stencil. The exact matrix path reuses the converted right factor in the transfer residual and retains the working-precision entries in sparse canonical blocks. In a standalone fixture with 28 Gauss nodes, 100 columns and one panel split into eight, the transferred samples differ from the earlier calculation by \(8.63\times10^{-52}\) in the weighted norm. The two measured CPU times are 1.65 and 0.77 seconds for this fixture.

### Separating the exterior response from pairing restoration

Use the shape-controlled stage-fourteen phase at proper half-width \(1/8\) and the same six initial charges on 64 and 128 exterior panels. Let \(P_i\) project onto the native correction tangent after the inherited equations and the baseline stage-fifteen row have been fixed. Let \(r_i\) be the matched ADM preservation covector pulled into the native baseline chart, and \(d_i\) its signed residual after the baseline update. The even momentum increment is \(a_i P_i v_i\), where

\[
v_i = \operatorname{sgn}(d_i)r_i/\|r_i\|,\qquad
a_i = |d_i|\|r_i\|/\|P_i r_i\|^2 .
\]

Lift both charts into the common tensor sample space with their edge, charge and shift slots. The cross pullbacks use the adjoint radial sampler at the action quadrature. They compare the two native tangents without requiring either lapse-restricted space to embed in the other. In the common space write \(\bar x=(x_f+x_c)/2\) and \(\Delta x=x_f-x_c\) for the fine and coarse results. The midpoint identity gives

\[
\Delta(aPv) =
\bar a\,\bar P\,\Delta v+
\bar a\,\Delta P\,\bar v+
\Delta a\,\overline{Pv}.
\]

Measure the three contributions in the common weighted momentum norm and in the intersection of the angular trace component \(c\) with \(1/4\le r\le1/2\). The signed share of a contribution \(u\) is \(\langle u,\Delta(aPv)\rangle/\|\Delta(aPv)\|^2\) in the selected momentum sector. The shares sum to one. They can be negative when contributions cancel. The split uses the preservation covectors in the stated ADM charts.

Compare the existing ordered pairing update with an update that solves the six antisymmetric pairing equations by a minimum-norm Newton step on all four columns. Both prescriptions start from the same affine fit and use the same locked tangent. Check the full pairing after each step, the changes in the inherited rows, and the residuals of the two final preservation equations.

At 52 digits and a rank cutoff of \(10^{-18}\), the measured adjoint defect on the two normalized covectors rounds to zero. At Gauss orders 24 and 32, the common radial profiles reproduce the match and ordered restoration from the previous replay. Both gauges give the same percentages in the table. The absolute gauge difference of all measured even momentum profiles is below \(7.50\times10^{-47}\), and each response budget reconstructs its measured difference within \(3.78\times10^{-45}\) in relative norm.

| Sector of the affine gap | Row share | Tangent share | Scale share |
| --- | ---: | ---: | ---: |
| Entire even momentum profile | −1.700% | 101.679% | 0.020% |
| Angular trace \(c\) on \(1/4\le r\le1/2\) | −1.778% | 101.798% | −0.020% |

The intersection contains 70.46% of the squared affine gap. The unit covectors on the two meshes have common overlap \(0.999999999389\). The tangent difference accounts for the observed discrepancy in this decomposition. The row term opposes it slightly. The result locates the numerical issue in the projected correction space on the tested meshes.

| Pairing prescription | 64-panel phase change norm | 128-panel phase change norm | Even momentum profile gap |
| --- | ---: | ---: | ---: |
| Affine update before pairing restoration |  |  | 2.1044% |
| Sequential restoration | \(1.17066\times10^{-4}\) | \(1.17075\times10^{-4}\) | 2.9286% |
| Simultaneous restoration | \(2.90772\times10^{-5}\) | \(2.93224\times10^{-5}\) | 2.8689% |

The phase change is measured from the affine update on each mesh. The gap divides the common profile difference by the finer profile norm. The simultaneous solve uses four rank-six steps in each gauge and lowers the total pairing correction by a factor close to four. Its effect on the mesh gap is 0.060 percentage points. Both restorations reach the same bulk pairing within \(3.41\times10^{-53}\), leave the locked rows fixed within \(2.90\times10^{-51}\), and satisfy the two new rows within \(5.68\times10^{-52}\). The profile plateau remains resolved on this mesh pair.

The fixed-row comparison below measures the rotation of the inherited directions and the response along any newly admissible fine directions while keeping the endpoint and charge conditions fixed.

The [response replay](../../experiments/einstein_stage_fifteen_response.py) uses the same locally prepared archives and the [shape-controlled phase](../../experiments/checkpoints/adm-stage-fifteen-nested-128-shape-state.json). Its [numerical checkpoint](../../experiments/checkpoints/adm-stage-fifteen-exterior-response.json) stores both gauges and both quadratures.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_response.py \
  --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --output /path/to/shape-controlled/exterior-response.json
```

### Inherited and new directions in the exterior tangent

Hold the signed, normalized 128-panel matched covector \(v_f\) and its scalar response coefficient fixed. The scalar multiplies every term below. Use the same shape-controlled stage-fourteen phase, endpoint conditions and initial charges on both meshes. Let \(E_c,E_f\) lift native coordinates into the common tensor and auxiliary space, \(C=E_f^\mathsf{T}E_c\), and \(P_c,P_f\) be the native admissible projectors after the baseline preservation row has been imposed. The two fixed-row projections are \(c=P_c C^\mathsf{T}v_f\) and \(f=P_f v_f\).

Factor the overlap \(P_f C P_c=U\Sigma V^\mathsf T\) on the native kernels. Use \(I=UU^\mathsf T\) on the resolved singular range and \(W=UV^\mathsf T\) for its polar alignment. The difference between the fine and coarse physical responses splits into

\[
 E_f f-E_c c =
 E_f(f-If)
 +\big[E_f Wc-E_c W^\mathsf T Wc\big]
 + E_f(If-Wc)
 - E_c(c-W^\mathsf T Wc).
\]

The terms are the new fine response, the rotation of the paired coarse directions, a change in their response weights, and the lost coarse response. This separates rotation from an amplitude change within the aligned range. Measure each term over the whole even momentum profile and over the angular trace \(c\) on \(1/4\le r\le1/2\).

Use the binary64 spectrum to locate the overlap range and compare its rank at \(10^{-9}\), \(10^{-8}\) and \(10^{-7}\). Evaluate the inherited projection again with the working-precision transfer and the original locks. If \(x\) is its coarse preimage, compute \(i=P_f Cx\) and test \(P_c C^\mathsf{T}(f-i)\). Report that residual divided by the smallest retained overlap singular value and \(\|f\|\) as a relative projection error estimate. Check the radial budget closure and compare every term in both gauges. The test compares two finite-mesh tangents at a prescribed scalar coefficient.

Both admissible spaces have dimension 443. The overlap has rank 443 at all three cutoffs in both gauges, with smallest singular value \(0.2173751\). Every fine direction therefore has a projected coarse counterpart on these meshes. The largest principal angle is \(77.45^\circ\). The working-precision projection estimate is \(1.24\times10^{-14}\) in relative norm, and the locked residual is below \(2.83\times10^{-50}\). The original mesh-dependent row gap reproduces \(3.38838\times10^{-6}\). The fixed-row gap is \(3.50499\times10^{-6}\), or 2.1768% of the fine response.

| Sector of the fixed-row gap | Rotation share | Reweighting share | Rotation norm / gap | Reweighting norm / gap |
| --- | ---: | ---: | ---: | ---: |
| Entire even momentum profile | 86.519% | 13.481% | 1.2574 | 0.9223 |
| Angular trace on \(1/4\le r\le1/2\) | 84.053% | 15.947% | 1.3011 | 1.0059 |

The shares are projections along the measured difference. Both terms have substantial norms and partially cancel. The computed new-fine and lost-coarse contributions are below \(8.17\times10^{-14}\) and \(5.91\times10^{-14}\) of the full gap norm. The angular trace band contains 70.68% of the squared fixed-row gap. Both Gauss orders reproduce the table, and the largest absolute gauge difference across the measured profiles is \(1.19\times10^{-46}\). These measurements attribute the persistent response difference to a rotation and reweighting within the paired spaces.

The next comparison should resolve the paired principal directions that carry the angular-trace response. Hold the tensor interpolation and fixed covector while tracing each active rotation through the lapse, shift, endpoint and stage-preservation rows. Compare those row groups in the same physical radial chart before changing the exterior resolution.

The [tangent comparison](../../experiments/einstein_stage_fifteen_tangent.py) uses the same local archives and frozen phase as the preceding replay. The [numerical checkpoint](../../experiments/checkpoints/adm-stage-fifteen-tangent-overlap.json) records both meshes, gauges and quadratures.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_tangent.py \
  --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --output /path/to/shape-controlled/tangent-overlap.json
```

### ADM ancestry of the exterior rotation

Keep the proper half-width, all initial face charges and the tracked frozen phase fixed. Let \(u_j,w_j\) be the paired fine and coarse principal directions in the common phase space and let \(\sigma_j\) be their overlap singular values. Write \(N_c,N_f\) for the complementary projectors of the embedded native tangents. Each direction satisfies

\[
 u_j-w_j = \frac{N_c u_j-N_f w_j}{1+\sigma_j}.
\]

Form the two witnesses by contracting this expression with the response weights of the fixed fine covector. On each mesh, resolve the rejected witness into the raw tensor trial-space loss, the original lapse restrictions and the remaining native lock. Within the native lock, use the archived shift equations, seam and charge equations, endpoint rows, and each derivative stage of the ADM preservation chain. Resolve the groups in forward and reverse order to expose overlap between their spans. Keep the residual of the prepared lock distinct so that shared rows and preparation conditions receive no automatic attribution to a single ADM equation.

Measure each contribution by its signed projection along the observed rotation of the angular trace on \(1/4\le r\le1/2\). Use the same physical sample weights and two radial quadratures as the preceding comparison. This budget is distinct from the decomposition of the full fixed-row gap into rotation and reweighting.

Two principal pairs with overlap cosines \(0.2173751\) and \(0.2349846\) supply 85.532% and 13.868% of the angular-trace rotation along its net direction. Their combined signed contribution is 99.400%. The rotation norm is \(3.83400\times10^{-6}\). Both gauges and quadrature orders give the same leading budget.

| Source of the angular-trace rotation | Signed share |
| --- | ---: |
| Raw tensor component outside the native trial space | 53.665% |
| Compact lapse normal after the ordinary lapse restriction | 46.985% |
| Other prepared locks | −0.650% |

The ordinary lapse, shifts, endpoints, seam primary and preservation rows contribute at most \(1.79\times10^{-7}\) of the signed budget when their terms are grouped. The largest change between the two traversal orders is in the small residual assigned to the prepared lock. The compact tests in the original ADM assembly are the integrated Hessians of the scalar smearing \((\Psi'+3\Psi/r)/32\). The assembly uses splines on the compact packet mesh and appends the smooth and even analytic Hessians. Reprojecting on these original rows assigns a signed share of \(0.46985311\) to the spline quotient and \(-2.86\times10^{-7}\) to the analytic quotient. The two gauges agree on this split. The unresolved lapse contribution is \(3.56\times10^{-17}\) in the band norm.

A controlled discretization change uses a common positive-definite norm in the paired tangent coordinates. Use either the principal-angle penalty or the squared operator of the angular-trace difference between the two paired samplers. The trial metric is \(I+\lambda R\), where \(R\) is the normalized penalty. On each mesh independently, solve for the minimum-norm correction with the same matched ADM drive as before. The constraints, frozen state and rank of the trial space remain fixed. Compare the angular trace on independent radial quadratures and check the gap in the full canonical comparison norm. Select a setting only when that gap does not increase and the canonical phase change fits inside the original mesh discrepancy on both meshes. Recheck the selected correction against the original endpoint, primary and preservation rows in working precision.

Scan \(\lambda=0.01,0.1,1,10,100,1000\) for both norms. The angular-trace norm at \(\lambda=100\) gives the smallest band gap among the scanned settings that pass both phase checks. The coarse and fine phase changes relative to their original corrections are 2.091% and 0.403%. Both are within the 2.104% baseline difference in the common canonical norm.

| Quantity on the frozen phase | Original norm | Angular-trace norm with \(\lambda=100\) |
| --- | ---: | ---: |
| Angular-trace gap on \(1/4\le r\le1/2\) | \(2.84429\times10^{-6}\) | \(2.00970\times10^{-7}\) |
| Full canonical phase gap | \(3.38838\times10^{-6}\) | \(9.68605\times10^{-7}\) |

The angle-only norm at \(\lambda=10\) gives the smaller full phase gap among these two settings. The selection prioritizes the source of the observed angular-trace discrepancy. This is a finite-mesh correction norm for comparing the same two admissible spaces.

After the 52-digit projection and rescaling, both gauges reproduce the two gaps. Changes in the two stage-fifteen rows are bounded by \(4.95\times10^{-52}\). The largest normalized action on the original inherited rows is \(2.03\times10^{-44}\) across both charts and meshes. The original primary and endpoint row actions are below \(4.77\times10^{-52}\) and \(1.41\times10^{-70}\), respectively. The next test changes the compact Hessian trial image and lapse tests independently while using the original norm as the control.

The [rotation trace](../../experiments/einstein_stage_fifteen_rotation.py) writes a local matrix cache. The [norm comparison](../../experiments/einstein_stage_fifteen_rotation_control.py) uses that cache and the same two native ADM archives. Pass the archive and working directories to repeat the 52-digit certification. The [numerical checkpoint](../../experiments/checkpoints/adm-stage-fifteen-rotation-control.json) contains the row budgets, lapse split, scanned norms and original ADM row checks.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_rotation.py \
  --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --output /path/to/rotation.json --cache /path/to/rotation.npz
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_rotation_control.py \
  --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --cache /path/to/rotation.npz --output /path/to/rotation-control.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_stage_fifteen_rotation.py \
  --confirm-lapse --archive /path/to/adm-archive \
  --cache /path/to/rotation.npz --output /path/to/rotation-lapse.json
```

### Independent compact lapse and tensor trial controls

Keep the six initial face charges, the shape-controlled stage-fourteen phase and the proper half-width \(1/8\) of the paired collar chart. Change one part of the compact scalar constraint at a time. For the test-only control, leave the 128-panel tensor chart fixed and use the 64-panel compact spline smearing family on both meshes. Integrate its Hessians directly on the 128-panel physical quadrature at Gauss order 28 and retain the two analytic smooth and even smearing rows. Recover the original 128-panel spline Hessian rows separately on that quadrature. For the tensor-only control, keep the original 64-panel compact lapse tests and bisect two radial panels at \(97/256\) and \(113/256\) inside the angular-trace band. Generate one tensor Hessian per inserted knot and retain the original tensor columns. Integrate the original ADM mass and spatial forms, shift generators and exact boundary traces on this enlarged chart. The lapse, shift and collar test functions stay fixed in this control.

Use the same positive tensor measure for both image errors. Normalize each coordinate-space Ward residual by the norm of its operator times the norm of the proper shift generators. Check the ordinary and compact lapse contractions separately from the spatial Ward identity. Embed the unchanged four-column physical phase by the same metric tensor map in both canonical slots. Test the resulting metric and momentum losses, bulk pairing, and all six charge entries. On each gauge chart compare the original endpoints, the primary equations, and the new inherited preservation rows against the fixed state's tolerance. Stage fifteen is the response to be measured, so the input gate ends at stage fourteen. The original correction norm and principal-angle comparison require an admissible input on both meshes.

The cumulative stage-fourteen system inherits every preceding independent row and its offset. For any frozen column \(z\), if a single earlier stage block has \(\|N_j z-b_j\|_2>\tau\), the cumulative residual norm at stage fourteen is at least \(\|N_j z-b_j\|_2\). This gives a direct rejection of the stage-fourteen input from any inherited failing stage. A full replay can still record the ranks and residuals of the later added rows for diagnosis.

On the nonsingular kinetic range a change of the lapse tangent or the tensor space can be diagnosed with the kinetic block \(\left(\begin{smallmatrix}K&C\\C^\mathsf{T}&D\end{smallmatrix}\right)\). Here \(K\) is the restriction to the old directions and \(D\) is the restriction to the added directions. The inverse on the old block acquires \(K^{-1}C(D-C^\mathsf{T}K^{-1}C)^{-1}C^\mathsf{T}K^{-1}\) when the indicated inverses exist. The frozen data can therefore pass the static lapse and Ward tests while the new velocity map changes the boundary charges or the preservation equations. The time-link calculation recomputes the kinetic range and keeps its null momentum equations as primary constraints.

The rational knot multisets are nested. The 64- and 128-panel spline families contain 68 and 132 rows respectively, followed by the two analytic rows. On the unchanged fine tensor chart, the common spline family has relative image error \(2.21\times10^{-45}\). Its largest normalized action on the frozen metric and momentum columns is \(7.30\times10^{-52}\) and \(1.45\times10^{-55}\), respectively. With the proper shift generators, the normalized ordinary-lapse, compact-lapse and spatial Ward residuals are \(1.15\times10^{-50}\), \(1.92\times10^{-48}\) and \(3.38\times10^{-47}\). The common tests therefore pass the static and proper Ward checks before the time-link replay.

The portable frozen phase agrees exactly with the archived working-precision phase. Applying the cumulative stage-fourteen rows, their affine offsets, and the original endpoint rows gives maximum residuals of \(2.19\times10^{-22}\) at 64 panels and \(2.10\times10^{-21}\) at 128 panels on the original paired collar chart in each gauge. The stage-fourteen row alone has maximum residuals \(2.23\times10^{-24}\) and \(8.39\times10^{-24}\). The original baseline chart also passes in both gauges. These checks use the existing tolerance \(9.81\times10^{-16}\). The modified charts use the same phase and tolerance.

The original unweighted correction replay gives principal angles \(77.4451^\circ\) and \(76.4093^\circ\) for the two directions with the largest signed contribution. Both gauges give an angular-trace gap of \(2.84429\times10^{-6}\). Match the two directions across a perturbed calculation by the physical overlap on both sides of each pair. This avoids using singular-value order as a mode identifier when a discretization change reorders the spectrum. Measure the rotation component and the full angular-trace gap separately.

A direct 52-digit integral tests the two added coarse tensors against all 34 compact shift columns in the original spatial ADM action. The largest residual relative to the sum of the integrated magnitudes of the bilinear terms is \(2.65\times10^{-53}\) at Gauss order 20 and \(1.60\times10^{-53}\) at order 28. The matrix of one-sided jumps in \(r\partial_r c\) at the two inserted knots is diagonal, with entries \(-5.83\times10^5\) and \(-1.09\times10^6\) in the unnormalized basis. The original trial functions have zero jumps at these new knots, so the two additions are independent of the old trial space. The direct result checks the added rows of the spatial Ward identity. The full primary and preservation equations use the recomputed kinetic range, boundary charges and gauge frames.

The assembled coarse face has 473 tensor directions and retains the 70 original compact lapse tests. The separate raw trial-space reconstructions of the four metric and momentum columns have errors below \(2.03\times10^{-47}\). The full proper-shift Ward check on the assembled face has ordinary-lapse, compact-lapse, and spatial residuals \(8.91\times10^{-49}\), \(1.04\times10^{-45}\), and \(6.10\times10^{-46}\). The four frozen columns can therefore be transferred to the enlarged raw tensor space before the final lapse and time-link constraints.

The 52-digit replay of the locally enriched 64-panel time link has kinetic nullity 24 and raw primary rank 223. After restricting the tensor slots to the lapse tangent, the largest metric and momentum transfer errors are \(6.40\times10^{-50}\) and \(2.00\times10^{-52}\). The bulk pairing changes by \(4.36\times10^{-53}\), and all six initial charges are identical in the four columns. The fixed-state input and assembled link can be restored from the link checkpoint for preservation replay in either gauge. [Time-link checks](../../experiments/checkpoints/adm-compact-lapse-factorial.json)

The two gauges pass the endpoint and preservation checks through stage fourteen. The largest cumulative residual over the primary and all preservation rows is \(9.0663\times10^{-17}\) in each gauge, below the frozen-fit tolerance \(9.8090\times10^{-16}\). The new stage-fourteen row alone has a maximum residual of \(5.5679\times10^{-22}\). For the response comparison, keep the original 64-panel baseline chart and its unweighted canonical norm. Rebuild the homogeneous lock on the unchanged paired chart and certify its row space against the archive. Then rebuild the lock with the enriched paired chart and replay stage fifteen from the admitted frozen phase. This leaves the cross Gram matrix and angular-trace maps between the two original baseline charts fixed. [Both gauge replays](../../experiments/checkpoints/adm-compact-lapse-factorial.json)

The unchanged 64-panel calibration recovers the archived coordinate map exactly and a constraint lock of rank 824. The two Frobenius norms obtained by projecting one lock basis off the other are each \(7.95\times10^{-52}\). This checks the row-space construction before changing the locally enriched chart. [Original-norm calibration](../../experiments/checkpoints/adm-compact-lapse-factorial.json)

#### Original-norm response of the local tensor control

The enriched chart reproduces the frozen phase in the original correction coordinates within \(6.14\times10^{-32}\). Both frames give a correction lock of rank 826 and identical response diagnostics at the reported precision. The affine angular-trace gap on \(1/4\le r\le 1/2\) falls from \(2.84429\times10^{-6}\) to \(2.98487\times10^{-7}\), a reduction of 89.51% at Gauss orders 24 and 32. The norm of the weighted rotation contribution falls from \(3.83400\times10^{-6}\) to \(4.39818\times10^{-11}\). The two stage-fifteen equations and the correction lock hold within \(5.89\times10^{-52}\) and \(2.65\times10^{-51}\), respectively. [Original-norm results in both gauges](../../experiments/checkpoints/adm-compact-lapse-factorial.json)

For the original pair at \(76.4093^\circ\), the joint overlap with the matched new pair is \(0.9297\). The angle rises to \(76.5543^\circ\), and its weighted band contribution falls from \(1.24085\times10^{-6}\) to \(1.92958\times10^{-12}\). The original \(77.4451^\circ\) pair has joint overlap \(0.02045\) with its assigned partner. An angle change based on that assignment has little meaning for the original pair.

The small overlap also bounds how much of that direction can be represented by the whole new paired space. Write each normalized pair as \((u,v)/\sqrt{2}\) in the direct sum of the coarse and fine correction spaces. The maximum-weight assignment bounds the first original pair's scores at every new index other than the second assigned index by \(0.02046\). At the second assigned index, orthogonality of the two original pairs on each mesh bounds the score by \(\left(\sqrt{1-0.92482^2}+\sqrt{1-0.93460^2}\right)/2\). With at most 441 new pairs, the norm of the projection of the first pair onto their joint span is at most \(0.566\). Follow-up comparisons report the joint projection and both chart projections directly alongside each assigned overlap.

#### Common-lapse gate and reproduction

For the common-test 128-panel time link, the normalized kinetic matrix has nullity 24 and the original primary row space has rank 223. The frozen initial charge error is zero and the pairing defect is \(1.70\times10^{-55}\). The endpoint and primary residuals are below \(3.90\times10^{-50}\) and \(4.04\times10^{-19}\), respectively. Stages one through eight pass in both gauges. Stage nine first exceeds the existing state tolerance, with the same smooth momentum residual \(1.181735806792103\times10^{-15}\) in both gauges. The cumulative stage-fourteen residual is bounded below by this value. The 128-panel common-test arm therefore fails the fixed-state gate at the stated tolerance. The completed run identifies the first failing row. The later individual new rows in this arm have no measured residuals in this run.

A binary64 screen added two singular directions of the unresolved fine Hessian image to a donor representation of the coarse tensor chart. It reduced the relative image defect from 0.7811 to 0.6062. The full donor transfer failed the \(10^{-18}\) multiprecision gate, so the physical tensor control is assembled in the original 64-panel chart. The image defect is a trial-space diagnostic. The angular trace and the two principal directions require a separate preservation test with the original correction norm.

Use [the fixed-state results](../../experiments/checkpoints/adm-compact-lapse-factorial.json) and the same local ADM archive and shape-controlled work directory as the exterior rotation calculation. The `tests` control changes the fine smearing family. The `local` control assembles the extra coarse tensors directly. Both use the four original phase columns. The direct spatial Ward integral requires no archive.

```sh
python3 -B experiments/einstein_compact_lapse_refinement.py native \
  --work /path/to/shape-controlled --output /path/to/native-preservation.json
python3 -B experiments/einstein_compact_lapse_refinement.py local-ward \
  --output /path/to/local-ward.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_refinement.py tests \
  --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --fixtures /path/to/compact-lapse-fixture.pkl --output /path/to/common-tests.json
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_refinement.py local \
  --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --output /path/to/local-tensors.json
```

The modified-chart replay writes each completed constraint stage to the output before proceeding. Add `--link-checkpoint /path/to/assembled.pkl` to preserve the assembled link and its frozen data after the embedding check. The `resume` control takes the same checkpoint and an output path and replays the two gauges without repeating radial assembly. The radial sampler is transformed in blocks with the original exact dot products. The four frozen columns are transferred directly, and the successive preservation stages reuse the exact dyadic representation of the working-precision drift.

Use the original rotation archive generated by `einstein_stage_fifteen_rotation.py` for the comparison. The unmodified benchmark reproduces the angular-trace gap and the two angles at both quadrature orders. The geometry checkpoint stores the two face samplers in the reassembled ADM chart for reuse. With the same archive and frozen state, `--reuse-calibration` reads the completed original-lock check from the existing output file.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_response.py \
  --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --link-checkpoint /path/to/assembled.pkl --preservation /path/to/local.json \
  --geometry /path/to/local-samplers.pkl --rotation /path/to/original-rotation.npz \
  --output /path/to/local-response.json
```

#### Tracing the ninth row to the omitted lapse tests

Write the compact lapse smearing as \(n_g=(3g+s g')/16\) with \(s=r^2\). The spline \(g\) is piecewise quartic and \(C^3\). At every fine knot missing from the coarse grid, define \(D_i(g)=[g^{(4)}]_i\). Vanishing of the jump makes the quartic pieces on either side agree, since their first four Taylor coefficients already agree. The kernel of the 64 jumps is therefore the coarse spline space with the original endpoint conditions. The smearing map is injective on the regular spline space because the homogeneous solution \(g\propto s^{-3}\) is singular at the origin. Both analytic smearings are shared. The omitted knot radii are \((65+2j)/256\) for \(0\le j<64\). The 52-digit jump matrix on the 134 fine test columns has rank 64. Its normalized dual reconstructs the identity with residual \(2.11\times10^{-52}\).

The independent test of the integrated ADM matrices gives 925 raw tensor and embedding coordinates, ordinary lapse rank 23, and common compact rank 68. Projecting the fine lapse equations past these retained rows leaves rank 64. The normalized knot-jump dual reconstructs the projected test matrix with relative Frobenius error \(5.20\times10^{-52}\). The two common analytic rows have combined quotient norm \(2.42\times10^{-53}\). These values verify that the knot coordinates resolve the omitted ADM covectors with the original action and quadrature.

On the common-lapse tangent, restrict the native fine lapse rows to obtain the omitted normal space. Let \(a=L_9 C_8\) be the normalized ninth preservation parent in native canonical variables and \(Q\) the orthogonal projector onto those omitted normals in the metric and canonical momentum slots. Recompute the determined multiplier velocity \(v_c\) on the inherited affine surface. Map the archived native fine velocity \(v_f\) into the common tensor tangent. The signed residual decomposes as \(aQ(v_c-v_f)+a(1-Q)(v_c-v_f)+av_f\). Resolve the first term using the dual of the original fine test rows and then the dual of the removed knots. Record the residual closure, the trace of the native velocity against the omitted lapse rows and the sensitivity of the separated term to free multipliers. A large component in the retained tangent or significant multiplier sensitivity limits a direct causal attribution to the omitted normals. The jump rank alone cannot identify the source of the ninth-row residual.

Both frames reproduce the smooth momentum residual \(1.181735806792103\times10^{-15}\) with a four-column replay error of \(2.38\times10^{-31}\). Its three signed terms are \(-6.341369413659343\times10^{-12}\), \(+6.342550103255053\times10^{-12}\), and \(+1.046211082007723\times10^{-18}\). The first two terms cancel to about one part in 5,367. The even momentum column has terms \(-2.473567359750862\times10^{-13}\), \(+2.476152695599812\times10^{-13}\), and \(+8.565175178619686\times10^{-19}\). The four-column decomposition closes within \(7.52\times10^{-55}\), and the signed contributions at all 64 removed knots agree between the gauges at 16 significant digits. A unit change in the unresolved multiplier vector changes the omitted-normal contraction by at most \(2.70\times10^{-49}\).

The largest smooth momentum term in removed-knot coordinates is \(-6.705485848616772\times10^{-12}\) at \(r=191/256\), followed by \(-6.633213215653354\times10^{-13}\) at \(187/256\). The first knot accounts for 79.26% of the sum of absolute knot contributions. The largest term in the original spline coordinates is the metric-slot contribution of zero-based spline 131, supported on \([47/64,5/6]\). The displacement and momentum columns label the initial states, while the metric and momentum slots label the components of their velocities. The two decompositions represent the same omitted-normal contraction. Because the retained-tangent term is equally large, a replay with this knot restored is needed to measure its effect on the final residual. [Signed trace and all knot contributions](../../experiments/checkpoints/adm-compact-lapse-factorial.json)

The trace reuses a checkpoint of the ADM action blocks with the tall sample maps removed. For each matrix dot product, accept a ball-enclosed value only when both bounds round to the same working-precision dyadic result. Evaluate unresolved entries by integer arithmetic. This preserves the original rounding and avoids promoting small entries to a single very large common exponent when a local bound suffices. The same option is available to the fixed-state replay as `--certified-products`.

Use `--geometry-only` with the fixture, compact-input cache and output path to reproduce the integrated quotient without a time-link replay.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_origin.py \
  --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --fixtures /path/to/compact-lapse-fixture.pkl --record /path/to/common-tests.json \
  --compact-inputs /path/to/origin-inputs.pkl --link-checkpoint /path/to/origin-link.pkl \
  --output /path/to/ninth-row-origin.json
```

#### Restoring only the outermost omitted compact lapse knot

Keep the 128-panel face action, quadrature, proper half-width \(1/8\), reference boundary charges and archived four-column state. Write \(D\) for the row-normalized jump matrix on fine lapse tests that have been divided by their integrated tensor norms. The coefficients of the added test are \(D^\mathsf{T}(DD^\mathsf{T})^{-1}e_\star\), with \(e_\star\) selecting \(r=191/256\). Multiplication by \(D\) must give \(e_\star\). The integrated add-back has norm \(1.43859\) in the raw tensor chart. The unit-jump error is \(2.71\times10^{-53}\), and the ordinary-lapse, compact-lapse and spatial Ward residuals are \(1.15\times10^{-50}\), \(1.92\times10^{-48}\) and \(3.38\times10^{-47}\), respectively.

An independent spline construction inserts \(191/256\) into the rational coarse knot set. It increases the spline dimension from 68 to 69 and gives an exactly zero fourth-derivative jump row at every other omitted knot. The row norm at the inserted knot is \(2.36680\times10^9\) in the unnormalized spline basis. These spline checks agree at 40, 52 and 64 working digits.

Append the test to the 70 common lapse rows and rebuild the kinetic range, primary constraints and gauge frames from the same face action. Verify that the omitted quotient loses one direction and that the restored jump vanishes on the new lapse tangent. Use the same 64 labels in the signed trace so that the restored knot's contribution can be checked against zero. At stage nine orient each new parent by its overlap with the original parent in the common raw canonical coordinates. In addition to the omitted-normal, retained-tangent and native-velocity terms, report \(a_0(v_1-v_0)\) and \((a_1-a_0)v_1\), which separate the change in the determined velocity from the change in the normalized parent. Use each link's inherited affine surface to evaluate its velocity. Test preservation through stage fourteen on the unchanged frozen state and compare cumulative row norms with the existing tolerance.

The restored test reduces the lapse tangent dimension from 834 to 833 and the omitted quotient rank from 64 to 63. The restored jump acts on the new tangent with norm \(1.24\times10^{-53}\). Kinetic nullity stays 24 and the raw primary rank stays 223. The six boundary charges transfer exactly, with maximum metric error \(8.59\times10^{-49}\) and pairing change \(1.27\times10^{-55}\).

In both gauges the stage-nine smooth momentum residual changes sign and its magnitude falls by 68.91%. The signed terms agree at the reported precision.

| Smooth momentum column | Common lapse | One knot restored |
| --- | ---: | ---: |
| Omitted normals | \(-6.341369\times10^{-12}\) | \(+1.783915\times10^{-13}\) |
| Retained tangent | \(+6.342550\times10^{-12}\) | \(-1.787604\times10^{-13}\) |
| Native fine velocity | \(+1.046211\times10^{-18}\) | \(+1.450182\times10^{-18}\) |
| Stage-nine residual | \(+1.181736\times10^{-15}\) | \(-3.674149\times10^{-16}\) |

The normalized parent's overlap is \(0.9999999999676\). The change of velocity contributes \(-1.547113\times10^{-15}\) to the difference of the residuals, and the change of parent contributes \(-2.037956\times10^{-18}\). The three-term decomposition closes within \(6.35\times10^{-55}\) across the four phase columns and both gauges. The restored knot's smooth momentum contribution is below \(1.13\times10^{-62}\). The largest remaining contribution is at \(187/256\), with value \(-4.26053\times10^{-13}\).

Both gauges give a cumulative residual of \(3.78083\times10^{-16}\) through stages nine and ten, below the shared tolerance \(9.80904\times10^{-16}\). Stage eleven is the first failure, with a new-row residual of \(1.09217\times10^{-15}\) and a cumulative residual of \(1.15576\times10^{-15}\). The cumulative residual at stage fourteen is \(1.50106\times10^{-15}\), or 1.5303 times the tolerance. The new stage-fourteen row alone gives \(1.19771\times10^{-18}\). The cumulative system retains the earlier failing row. [Both gauge replays](../../experiments/checkpoints/adm-compact-lapse-factorial.json)

Run [the single-knot experiment](../../experiments/einstein_compact_lapse_single_knot.py) with the same archive and work directory as the omitted-lapse trace. Its `assembly` phase takes the original fixture and compact-input cache and saves the modified link. Its `control` phase uses the original common-lapse link and the tracked factorial report to checkpoint the original parents and velocities in both gauges. Once both checkpoints exist, run the `replay` phase.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_single_knot.py \
  --phase replay --archive /path/to/adm-archive --work /path/to/shape-controlled \
  --link-checkpoint /path/to/knot191-link.pkl --control-checkpoint /path/to/knot191-control.pkl \
  --output /path/to/knot191-replay.json
~~~

#### Tracing the eleventh preservation row after the single-knot restoration

On the archived smooth momentum column, stages nine, eleven and thirteen contribute 5.99%, 52.94% and 40.72% of the squared cumulative stage-fourteen residual in both gauges. If every other component keeps its recorded value, zeroing stage eleven leaves \(1.02973\times10^{-15}\), or 1.0498 times the tolerance. Holding the remaining components fixed leaves a joint norm budget of \(9.05111\times10^{-16}\) for stages eleven and thirteen, 37.69% below their recorded joint norm. Use stage eleven to select the next control and recompute the full sequence through stage fourteen for its acceptance test.

Replay the unchanged 128-panel single-knot link through stage eleven with the archived four-column frozen phase and the original rank cutoffs. Let \(C\) and \(d\) denote the inherited orthonormal rows and their affine offsets. Let \(a=L_{11}C\) be the parent covector, oriented to give a positive stage-eleven residual on the smooth momentum column. Evaluate the determined velocity on \(z-C^\mathsf{T}(Cz-d)\). Record the contraction of each preceding stage's portion of \(a\) before and after the multiplier correction. Separately contract the affine subtraction \(C^\mathsf{T}(Cz-d)\) by row group to distinguish inherited defects from the unprojected drive.

Use the retained multiplier system \(U C F R\), where \(F\) is the free flow before stage eleven, \(U\) selects the resolved left space, and \(R\) spans its responding coefficient directions. Resolve its singular values \(\sigma_i\), drives and ratios \(-b_i/\sigma_i\). Check that these modes reconstruct the determined velocity. Retain the force components from the original primary rows and each preservation increment in the corresponding left direction.

Apply the original inner and outer ADM kinetic and spatial forms to the frozen state's columns, retaining the oriented corner forms, bulk and corner shift terms, and the seam-active Legendre-null velocity separately. The sum must recover the native drift recorded in the link. Trace the final parent through its earlier drift derivatives to the original primary equations and the null-velocity dressing. Also compare the determined velocity with the archived chart carrying the full fine lapse family, resolving the difference on the 63 omitted jump directions and the retained tangent.

Both gauges reproduce the smooth momentum residual \(1.092173032782700\times10^{-15}\) and agree on its dominant action terms and signed omitted-lapse terms at the reported precision. The stage-ten row supplies \(1.088444320720262\times10^{-15}\) of the parent contraction on the determined velocity. This equals 99.66% of the residual. The unprojected drive is \(1.118065034531949\times10^{-15}\), and the stage-nine affine subtraction is \(-3.934715005711459\times10^{-17}\). The stage-seven subtraction contributes \(+1.336029430334274\times10^{-17}\). The affine reconstruction error is below \(1.08\times10^{-55}\).

The 11 retained multiplier directions have singular values from \(1.66217\times10^{-5}\) to 1. The smooth momentum column requires a largest coefficient of magnitude \(5.28005\times10^{-3}\). The sum of their direct contractions with the eleventh parent has magnitude below \(2.31\times10^{-56}\) in either gauge. The kinetic action terms are equal and opposite to leading order across the seam. The inner and outer bulk contractions are approximately \(\mp7.59484\times10^{-4}\) and the corner contractions are approximately \(\mp3.16500\times10^{-4}\). The original tangential charge terms in the recursive primary-row expansion cancel their null-velocity dressing to leading order. The sum of the action vectors reproduces the recorded native drift within \(2.79\times10^{-46}\).

Relative to the full fine lapse chart, the omitted normals contribute \(+7.21122\times10^{-14}\), the retained tangent contributes \(-7.10113\times10^{-14}\), and the mapped fine velocity contributes \(-8.75724\times10^{-18}\) on the smooth momentum column. The largest individual omitted-knot contribution is \(-1.69871\times10^{-13}\) at \(187/256\). Its magnitude exceeds the total omitted-normal contraction, which includes cancellation among the surviving knots. [Both gauge budgets](../../experiments/checkpoints/adm-compact-lapse-stage-eleven.json)

Summing the stage-eleven inner and outer action contributions before rounding gives a net bulk kinetic contribution of \(+1.095691009972940\times10^{-15}\) and a net corner kinetic contribution of \(-3.517977190239786\times10^{-18}\) on the smooth momentum column. Both gauges give these values. The paired action reproduces the row on all four frozen columns within \(1.80\times10^{-52}\).

Extending the same chain reproduces the archived stage-twelve and stage-thirteen ranks and residuals in both gauges. The stage-thirteen smooth momentum residual is \(+9.578092795405378\times10^{-16}\) when oriented positive. The omitted normals supply \(+7.09339\times10^{-15}\), the retained tangent supplies \(-6.13151\times10^{-15}\), and the mapped fine velocity supplies \(-4.07455\times10^{-18}\). The summed trace closes within \(4.50\times10^{-55}\) across both gauges and all four columns. At \(187/256\) the signed contribution is \(-1.03534\times10^{-14}\), the largest in absolute value, followed by \(+2.81270\times10^{-15}\) at \(189/256\). [Thirteenth-row screen](../../experiments/checkpoints/adm-compact-lapse-stage-eleven.json)

The same knot leads at stages eleven and thirteen. This selects \(187/256\) for an isolated add-back to the already restored \(191/256\), keeping the half-width, six initial charges, frozen state, and cutoffs fixed. The signed trace ranks candidates on the old chart. The add-back changes both the retained tangent and the determined velocity, so the control measures the new stage-eleven and stage-thirteen rows and the cumulative stage-fourteen gate directly. [Two-knot control](#adding-the-second-compact-lapse-direction)

The stage-eleven experiment writes one chain checkpoint per gauge. Its `audit` phase then produces the signed budgets without regenerating the geometry or storing a dense drift matrix for each action term.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_stage_eleven.py \
  --link-checkpoint /path/to/knot191-link.pkl --control-checkpoint /path/to/knot191-control.pkl \
  --work /path/to/shape-controlled --record experiments/checkpoints/adm-compact-lapse-factorial.json \
  --checkpoints /path/to/knot191-stage-eleven
~~~

Use the same arguments with `--phase audit`, `--archive /path/to/adm-archive`, `--compact-inputs /path/to/origin-inputs.pkl` and `--output /path/to/stage-eleven-audit.json`.

Repeat with `--phase screen` and a separate `--output` path. The screen sums paired action terms before rounding, extends the saved stage-eleven chain by two stages, and traces the stage-thirteen row on the same frozen phase and omitted lapse quotient.

#### Adding the second compact lapse direction

Read the 71 compact lapse rows from the measured 128-panel \(191/256\) link. Check them against the original 70 common tests and the original unit-jump lift, including the zero extension outside the inner face. Append the fine unit-jump lift at \(187/256\). The normalized fourth-derivative jump vanishes at the other 63 formerly omitted knots on this added test alone. An independent rational spline insertion retains both selected jumps and gives zero jump rows at the other 62 omitted knots in the enlarged family.

Check the proper-shift Ward identity for the added test in isolation and for the entire lapse family. Reassemble the unreduced link from the same face action with the same reference charge data. Require the same ordinary lapse rows, the same 71 previous compact rows, and a one-dimensional reduction of the lapse tangent. Verify both restored jump constraints on the resulting tangent. Transfer the archived four phase columns with the same canonical pullback in the metric and momentum slots, preserving their six initial boundary charges and their canonical pairings within the existing tolerances.

At 52 digits the additional test has normalized unit-jump error \(3.88\times10^{-53}\). The direct insertion grows the spline space from 69 to 70 functions. The proper-shift Ward residual for the added row alone is \(7.02\times10^{-50}\). The ordinary-lapse, full compact-lapse and spatial Ward residuals are \(1.15\times10^{-50}\), \(1.92\times10^{-48}\) and \(3.38\times10^{-47}\), respectively.

The rebuilt link has kinetic nullity 24 and physical primary rank 223, as in the one-knot chart. The lapse tangent dimension falls from 833 to 832 and the omitted quotient rank from 63 to 62. The jump norms on the new tangent are \(1.30\times10^{-53}\) at \(191/256\) and \(1.56\times10^{-53}\) at \(187/256\). The four frozen columns retain their initial charges exactly. The metric and momentum transfer defects are at most \(8.60\times10^{-49}\) and \(4.79\times10^{-52}\), and the pairing defect is \(3.81\times10^{-55}\).

In each gauge compare the norms of the newly generated preservation rows at stages eleven and thirteen and the cumulative constraint norm through stage fourteen. The cumulative norm includes the primary rows and every generated preservation row on each initial column. Keep the endpoint checks and the recorded rank thresholds. The effect of the add-back is measured on the fixed state after rederiving the constraints on the enlarged test space.

Both gauges give the following smooth momentum results. The add-back increases the residual on all four frozen columns at stages eleven and thirteen. The maximum stage-fourteen cumulative norm occurs on the smooth momentum column.

| Smooth momentum residual | Only \(191/256\) | Both knots | Ratio |
| --- | ---: | ---: | ---: |
| Stage seven, new row | \(8.55192\times10^{-17}\) | \(1.11860\times10^{-15}\) | 13.08 |
| Stage nine, new row | \(3.67415\times10^{-16}\) | \(4.12151\times10^{-15}\) | 11.22 |
| Stage eleven, new row | \(1.09217\times10^{-15}\) | \(1.16302\times10^{-14}\) | 10.65 |
| Stage thirteen, new row | \(9.57809\times10^{-16}\) | \(1.05871\times10^{-14}\) | 11.05 |
| Through stage fourteen, cumulative | \(1.50106\times10^{-15}\) | \(1.62988\times10^{-14}\) | 10.86 |

The first failed preservation test moves from stage eleven to stage seven, where the cumulative value is \(1.14722\times10^{-15}\). The stage-fourteen cumulative value is 16.62 times the unchanged tolerance of \(9.80904\times10^{-16}\). The even momentum column also exceeds tolerance at \(1.29046\times10^{-15}\). Stages eleven and thirteen still account for 93.11% of the squared cumulative value on the smooth momentum column. In both gauges the preservation and responding multiplier ranks match the one-knot ranks at all fourteen stages. At stage seven the row rank is one and the multiplier rank is eleven. The retained multiplier singular values have a lower bound of \(1.23806\times10^{-5}\), above the \(10^{-12}\) cutoff. The largest difference between gauges in any reported new-row norm is \(1.0\times10^{-51}\), and the cumulative norms agree at the reported precision. [Full replay](../../experiments/checkpoints/adm-compact-lapse-two-knots.json)

Keep the two-knot link as a failed fixed-state control. To diagnose the first failure, compare the one-knot and two-knot stage-seven parents and determined velocities in the same raw ADM coordinates. Separate the change at fixed parent from the change of the parent itself, then test how those changes enter stages nine, eleven and thirteen. Use the cumulative gate to judge any further lapse change on the frozen state.

Run [the two-knot experiment](../../experiments/einstein_compact_lapse_two_knots.py) with the same single-knot link and compact-input cache used in the eleventh-row trace.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_two_knots.py \
  --phase assembly --baseline-link /path/to/knot191-link.pkl \
  --link-checkpoint /path/to/knot191-187-link.pkl --compact-inputs /path/to/origin-inputs.pkl \
  --output /path/to/knot191-187-assembly.json

OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_two_knots.py \
  --phase replay --baseline-link /path/to/knot191-link.pkl \
  --link-checkpoint /path/to/knot191-187-link.pkl --compact-inputs /path/to/origin-inputs.pkl \
  --work /path/to/shape-controlled --output /path/to/knot191-187-replay.json
~~~

#### Stage-seven origin and propagation through the ADM rows

Hold the charge reference, proper half-width, four frozen columns and both rank cutoffs fixed. Use the same original 128-panel face forms on the one-knot and two-knot links. For each gauge and stage, let \(C,d\) be the inherited orthonormal rows and offsets, \(D\) the gauge-coordinate drift and \(F\) the allowed multiplier flow. Let the rows of \(P\) span the resolved left space and the columns of \(R\) span its responding multiplier coordinates. Define
\[
x_* = x-C^{\mathsf T}(Cx-d),\qquad
v=\bigl[I-FR(PCFR)^{-1}PC\bigr]D x_* .
\]
For an independent preservation row, its parent is \(a=L C\), with \(L\) the normalized lift of the new row. Verify \(a v=Nx-e\) and verify that \(a\) annihilates the remaining free flow. Transform velocities by the gauge push and covectors by the gauge pull, then lift both canonical tensor slots to the same raw ADM coordinates. Align the two parent signs by their overlap there.

With index 0 denoting the one-knot link, record \(a_0(v_1-v_0)\) and \((a_1-a_0)v_1\) separately. Also evaluate the split with both factors anchored at their midpoints. Within the velocity change, resolve the change on the unprojected frozen state and the change from the two affine projections. For stage seven, apply the original bulk, corner, shift and Legendre-null action terms before contraction. Include the resolved multiplier correction separately and sum the two oriented faces before rounding. Expand the parent back through the original primary equations to identify boundary charges, flux matching and the other primary groups with their Legendre-null dressing.

The cross-chart split uses the Euclidean dual induced by the orthonormal raw tensor coordinates. For a comparison on their shared tangent, project the added integrated lapse row onto the one-knot tangent and normalize it to obtain the removed direction \(w\). Check that \(w\) is orthogonal to the two-knot tangent. Let \(Q\) remove the \(w\) component from each canonical tensor slot and act as the identity on the auxiliary slots. Then
\[
r_1-r_0=-a_0(I-Q)v_0+a_0 Q(v_1-v_0)+(a_1-a_0)Qv_1.
\]
Keep the lost-direction contraction and the two changes on the shared tangent as separate terms. Compare the anchored and midpoint splits to expose any large cross term. This diagnostic uses both assembled links and checks their ordinary and retained compact tests entry by entry.

The later-stage check uses two distinct calculations. First expand each later parent backward using
\[
N_j=L_j C_jD-(L_j C_j D C_j^{\mathsf T})C_j.
\]
Stop at the rows inherited through stage six and the new stage-seven row. Contract both parts with the determined velocity and its drift derivatives. Separately record the direct stage-seven coefficient in the later parent. Then compute the contribution of the stage-seven affine defect when projecting the frozen phase onto each later inherited surface, holding the later equations and determined-flow operator fixed. These computations measure algebraic propagation through the specified row chain. Their sum tests and sign conventions must be checked within each gauge.

In both gauges, all four signed smooth momentum residuals reverse sign when the parent is aligned to the one-knot link. The signed comparison uses the one-knot parent as the reference.

| Stage | One-knot residual | Two-knot residual | Fixed-parent velocity change | Parent change on two-knot velocity |
| --- | ---: | ---: | ---: | ---: |
| Seven | \(+8.55192\times10^{-17}\) | \(-1.11860\times10^{-15}\) | \(-1.20565\times10^{-15}\) | \(+1.52652\times10^{-18}\) |
| Nine | \(+3.67415\times10^{-16}\) | \(-4.12151\times10^{-15}\) | \(-4.48475\times10^{-15}\) | \(-4.17671\times10^{-18}\) |
| Eleven | \(+1.09217\times10^{-15}\) | \(-1.16302\times10^{-14}\) | \(-1.26997\times10^{-14}\) | \(-2.25875\times10^{-17}\) |
| Thirteen | \(+9.57809\times10^{-16}\) | \(-1.05871\times10^{-14}\) | \(-1.15336\times10^{-14}\) | \(-1.13076\times10^{-17}\) |

At stage seven the oriented bulk and corner kinetic pairs contribute \(-8.29828\times10^{-16}\) and \(-3.75820\times10^{-16}\) to the fixed-parent velocity shift. The bulk pair accounts for 68.83% of that contraction. In the separate recurrence to the primary equations, the change from radial flux matching is \(-2.50522\times10^{-15}\), and the combined face energies and energy matching supply \(+1.39139\times10^{-15}\). The two oriented corner area terms change by about \(\mp6.78\times10^{-8}\) and leave a net change of \(-6.84282\times10^{-17}\).

The stage-seven raw midpoint split gives \(-5.19794\times10^{-14}\) in velocity and \(+5.07753\times10^{-14}\) in the parent. On the shared tangent, the parent change on the two-knot velocity is \(+1.52652\times10^{-18}\), and switching to the shared midpoint changes that term by \(5.28\times10^{-19}\). The large raw split comes from comparing with the direction removed in the two-knot chart. At stage seven its removal contributes \(+1.01547\times10^{-13}\), while the change in velocity on the shared tangent contributes \(-1.02752\times10^{-13}\). The removed-direction contraction is carried by the metric velocity slot. At stage nine the corresponding terms are \(-8.57184\times10^{-14}\) and \(+8.12336\times10^{-14}\). The normalized removed direction overlaps the two-knot tangent by \(2.11\times10^{-53}\).

The changes along the paths that pass through the stage-seven row are \(-4.63550\times10^{-15}\), \(-1.32011\times10^{-14}\) and \(-5.33016\times10^{-15}\) at stages nine, eleven and thirteen. They account for 103.27%, 103.76% and 46.17% of the signed changes, respectively. The earlier-row paths partly offset the first two changes and provide the other 53.83% at stage thirteen. The direct contraction of the stage-seven row in each later parent is below the verification precision. The differences from the stage-seven affine projection are \(+4.72404\times10^{-16}\), \(-1.88115\times10^{-16}\) and \(+1.34944\times10^{-16}\), respectively. The affine correction opposes the worsening at stages nine and thirteen and supplies 1.48% of it at stage eleven.

The average and inner gauges agree at the reported precision on the anchored split, the common-tangent split, and the stage-seven ancestry and affine changes. The original ADM velocity reconstruction closes within \(1.77\times10^{-46}\), and the primary-group reconstruction closes within \(1.91\times10^{-51}\). The one-knot stage-eleven affine contribution reproduces its archived value within \(4.01\times10^{-33}\). The reference frozen phase was transferred without a fit. Its nested tensor and lapse reconstruction errors reproduce the original transfer diagnostics. [Both gauges and all four frozen columns](../../experiments/checkpoints/adm-compact-lapse-stage-seven.json)

The next screening step measures the lost direction and the shared-tangent velocity together on the one-knot control. At stage seven their kinetic balance and the radial-flux and energy contributions give independent checks. The later rows test propagation of the modified velocity and of the stage-seven ancestry. Admission still uses the full stage-fourteen residual on the original frozen state.

Use the original compact-input cache and the archived frozen phase to run [the stage-seven experiment](../../experiments/einstein_compact_lapse_stage_seven.py). If the local binary inputs are unavailable, rebuild them directly from the tracked portable phase with [the recovery experiment](../../experiments/einstein_compact_lapse_rebuild.py). Run it at 16 and 128 panels, in that order and with the same --work directory. The 16-panel link supplies the original frozen coordinate chart. The 128-panel run builds the original face action, common tests and the nested transfer. Rebuild the one-knot and two-knot links with their assembly commands and the recovered origin-inputs.pkl before replay.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_stage_seven.py replay \
  --chart one --link /path/to/knot191-link.pkl --compact-inputs /path/to/origin-inputs.pkl \
  --native-phase /path/to/frozen-native.pkl --checkpoints /path/to/seven
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_stage_seven.py replay \
  --chart two --link /path/to/knot191-187-link.pkl --compact-inputs /path/to/origin-inputs.pkl \
  --native-phase /path/to/frozen-native.pkl --checkpoints /path/to/seven
OPENBLAS_NUM_THREADS=1 python3 -B experiments/einstein_compact_lapse_stage_seven.py compare \
  --one-link /path/to/knot191-link.pkl --two-link /path/to/knot191-187-link.pkl \
  --checkpoints /path/to/seven --output /path/to/stage-seven-comparison.json
~~~

#### A single lapse test selected from the stage-seven metric velocity

The compact lapse experiment is a discretization control for the vacuum ADM calculation. The native 128-panel chart gives the reference fixed-state preservation result. An alternative lapse family earns a stage-fifteen comparison by passing the full stage-fourteen condition, after passing Ward, endpoint and charge checks. This keeps the ADM comparison tied to the regional measure calculation and the independent microscopic entropy-response gate.

Use the one-knot \(191/256\) link as the control. Lift the normalized jumps at \(183/256\), \(185/256\), \(187/256\) and \(189/256\) into the original inner ADM tensor chart. Restrict those four test covectors to the control tangent and whiten their integrated Gram matrix. This fixes a physical tensor norm for the choice. Let \(U\) have the resulting orthonormal rows and let \(V\) contain the metric velocities in control-tangent coordinates at stage seven for the smooth and even momentum columns in the average gauge. Resolve the independent columns of \(U V\), using the original lapse cutoff for the rate directions. In the local test span, project the normalized \(187/256\) anchor onto the orthogonal complement of those directions and normalize its projection. This gives the unit normal with the greatest overlap with the anchor under the rate conditions. Carry the same coefficients back to the four original lapse tests and append their combination as one row.

This construction holds the two control metric velocities in the newly retained tangent at stage seven. The momentum velocity, endpoint charge conditions and the determined velocity of the reassembled action remain independent checks. The construction takes no rate data from stages nine, eleven or thirteen. Test those rows through both the shared-tangent split and stage-seven ancestry. At stage fourteen use the existing cumulative tolerance on all four frozen columns in each gauge. A small removed-direction contraction tests the selection rule, and the cumulative gate tests the resulting link.

The two rate conditions have rank two. The normal retains overlap \(0.6155693763\) with the normalized \(187/256\) anchor. In increasing knot order its weights in the normalized jump coordinates are \((-0.4536947730,-0.6514182834,+0.5844669603,+0.5324018897)\). The two selected control rate projections are below \(3.33\times10^{-55}\). The added-row proper-shift Ward residual is \(4.78\times10^{-50}\). The new recovery path reproduces the archived tensor reconstruction and lapse projection errors of \(9.87\times10^{-19}\) and \(3.67\times10^{-23}\), respectively, for the nested 16-to-128 transfer.

In both gauges the test holds the stage-seven residual near the single-knot value and first fails at stage eleven. The preservation and responding multiplier ranks match the control at all fourteen stages. Both gauges return the same residuals at the reported precision. The table uses the smooth momentum column for the individual rows and the maximum over the four frozen columns for the cumulative test.

| Measure | Single-knot control | Added local combination |
| --- | ---: | ---: |
| Stage-seven row | \(8.55192\times10^{-17}\) | \(8.52932\times10^{-17}\) |
| Stage-nine row | \(3.67415\times10^{-16}\) | \(3.68060\times10^{-16}\) |
| Stage-eleven row | \(1.09217\times10^{-15}\) | \(1.09518\times10^{-15}\) |
| Stage-thirteen row | \(9.57809\times10^{-16}\) | \(9.59283\times10^{-16}\) |
| Through stage fourteen | \(1.50106\times10^{-15}\) | \(1.50433\times10^{-15}\) |

The maximum is 1.534 times the existing tolerance \(9.80904\times10^{-16}\). The new test removes one lapse direction. Its normalized direction overlaps the new tangent by \(2.12\times10^{-53}\). The two stage-seven metric projections in the independent inner gauge are at most \(1.63\times10^{-54}\). The smooth momentum contraction of the removed direction is at most \(1.66\times10^{-62}\) at stage seven and at most \(1.60\times10^{-28}\) at the three later probe stages. In the average gauge the stage-seven kinetic changes in the bulk and the corner are \(-1.522\times10^{-19}\) and \(+1.541\times10^{-19}\). They leave a shared velocity contribution of \(+1.874\times10^{-21}\). The parent change contributes \(-2.278\times10^{-19}\) there. At stage eleven the signed change of \(+3.004\times10^{-18}\) consists of a parent change of \(+3.120\times10^{-18}\) and a shared velocity contribution of \(-1.161\times10^{-19}\). [Full trial in both gauges](../../experiments/checkpoints/adm-compact-lapse-velocity-guard.json)

This isolates the large effect of the \(187/256\)-only add-back and leaves the original later-row deficit in the sparse test family. For the main vacuum calculation, start the next preservation and master-field comparison on the native 128-panel chart and the locally enriched 64-panel chart, both of which already pass the fixed stage-fourteen gate. Continue to compare compatible seam and endpoint data, and verify closure before interpreting the regional measure. The single-row trials remain useful diagnostics of the effect of changing only the lapse tests. [Admitted chart controls](../../experiments/checkpoints/adm-compact-lapse-factorial.json)

The [stage-seven lapse experiment](../../experiments/einstein_compact_lapse_velocity_guard.py) provides control, prepare, trial and compare phases. The control writes the gauge-specific stage-seven velocities as soon as they are available. Prepare makes the one additional row, verifies Ward and saves the reassembled link. Trial uses the same archived state to recompute all fourteen stages. Compare evaluates the common-tangent and ancestry budgets and reports the stage-fourteen gate. Keep the generated checkpoints to resume either gauge. The [input recovery experiment](../../experiments/einstein_compact_lapse_rebuild.py) can build the tensor chart and original face forms directly. The nested transfer only requires the lapse tangent and canonical dimensions of that reference chart.

~~~sh
work=/path/to/checkpoints
python3 experiments/einstein_compact_lapse_rebuild.py --panels 16 --work "$work"
python3 experiments/einstein_compact_lapse_rebuild.py --panels 128 --work "$work"
python3 experiments/einstein_compact_lapse_single_knot.py --phase assembly \
  --compact-inputs "$work/origin-inputs.pkl" \
  --link-checkpoint "$work/one-link.pkl" --output "$work/one.json"
for phase in control prepare trial compare; do
  python3 experiments/einstein_compact_lapse_velocity_guard.py "$phase" \
    --one-link "$work/one-link.pkl" --candidate-link "$work/guarded-link.pkl" \
    --native-phase "$work/frozen-native.pkl" --compact-inputs "$work/origin-inputs.pkl" \
    --checkpoints "$work/trace" --output "$work/$phase.json"
done
~~~

#### From admitted ADM data to a weak master-field check

Use the native 128-panel chart and the locally enriched 64-panel chart with half-width \(1/8\), the archived charges and rank cutoffs, and the portable four-column frozen phase. Rebuild the native chart from its original compact lapse and face forms. For the enriched chart, transfer the physical tensors directly from the portable 16-panel chart to its radial rule and retain both radial embedding variables and all six initial charges. Check the weighted tensor projection, the pairing, the endpoint defect and the Ward identity before replay. The attached shift coordinates are padded with zeros in the appended test slots.

The preservation replay records the orthonormal residuals on the frozen phase through stage twenty or a stage with zero new rows. It records the first tolerance failure separately. At a zero-row stage it checks the affine velocity against the inherited equations. At the first failing preservation row, project its covector to the tangent with the earlier constraints, endpoint data and seam observables fixed. The inverse of the projected Frobenius norm times the residual norm bounds the required correction in the gauge-coordinate norm. A state correction with additional master-field and pairing conditions must satisfy at least this bound.

On each admitted prefix, the stage-fourteen determined flow acts on the affine surface of its inherited constraints. Record the projection of the input onto that surface, the velocity defect on the inherited constraints and the rates of the endpoint data. The weak comparison uses eight scalar test functions supported in \(1/4\leq r\leq 3/4\), with a fourth-order zero at each end. It reads \(\Psi\) and \(P_\Psi\) from the same metric and canonical momentum as the ADM flow. For a test \(\phi\), integrate the metric expression for \(\Psi\) and the canonical pullback for \(P_\Psi\) by parts so the test functions carry the radial derivatives. This excludes seam and endpoint terms from this interior comparison. Compare the ADM rates with
\[
\langle\phi,\dot\Psi\rangle=\frac83\langle\phi,P_\Psi\rangle,\qquad
\langle\phi,\dot P_\Psi\rangle=\frac38\langle \phi''-6\phi/r^2,\Psi\rangle
\]
in the production master convention. A manufactured independent compact solution checks the signs and time normalization. The 24- and 32-point radial readouts act on the same 28-point tensor samplers and test the quadrature used for comparison. The reported master pairing is the pairing projected to these eight scalar tests with the ADM angular factor \(4/5\). Record the full native ADM bulk pairing separately.

The determined multiplier convention gives the first rate comparison. Measuring the image of the unresolved multiplier directions in the two sets of weak rates distinguishes a mismatch that a remaining multiplier can change from the defect orthogonal to that image. The weak rates concern the admitted prefix and the stated interior probes. Terminal source compatibility and the cut and uncut measures require their own checks.

For the displacement rate, split the native ADM drift before applying the master readout. Project the bulk momentum and explicit shift contributions onto the orthogonal complement of the kinetic kernel retained by the shift equation. Record the kernel contribution, the determined multiplier correction and the remaining drift separately. Compare the kinetic momentum contribution with \(8P_\Psi/3\) on the same probes. Measure \(K v_{\rm kin}-p\) with the restricted kinetic form \(K\) and the frozen canonical momentum \(p\). This checks the discrete kinetic solve independently of its agreement with the master velocity. Verify that the signed components reconstruct the observed defect.

[Replay implementation](../../experiments/einstein_admitted_master_replay.py) · [Independent weak moment construction](../../experiments/einstein_master_weak_moments.py)

Rebuild the local binary inputs at 16 and 128 panels with [the recovery script](../../experiments/einstein_compact_lapse_rebuild.py) if the original inputs are unavailable. Use the same working directory for both charts and the comparison. The binary inputs and intermediate checkpoints are local to the calculation.

~~~sh
inputs=/path/to/recovered-inputs
work=/path/to/admitted-replay
script=experiments/einstein_admitted_master_replay.py
python3 experiments/einstein_compact_lapse_rebuild.py --panels 16 --work "$inputs"
python3 experiments/einstein_compact_lapse_rebuild.py --panels 128 --work "$inputs"
for mesh in 128 64; do
  python3 "$script" prepare --mesh "$mesh" --inputs "$inputs" --work "$work"
  python3 "$script" probes --mesh "$mesh" --inputs "$inputs" --work "$work"
  python3 "$script" replay --mesh "$mesh" --work "$work"
done
python3 "$script" compare --work "$work"
~~~

#### Admitted-chart preservation and kinetic response

The action uses Gauss order 28 at 52 working digits. The rank thresholds are \(10^{-10}\) for the primary space, \(10^{-12}\) for multipliers and \(10^{-6}\) for preservation rows. The archived cumulative tolerance is \(9.80904	imes10^{-16}\). The native resampling reproduces the compact lapse pullback to \(1.00	imes10^{-48}\) in Frobenius norm. The largest weighted trial-space defect in the direct 16-to-64 transfer is \(1.92	imes10^{-19}\). The endpoint frame coordinates and all six charges coincide across the two charts at working precision. The largest difference in the eight seam observables is \(1.215	imes10^{-17}\), and the largest column difference of the full bulk pairing is \(2.28	imes10^{-46}\).

Both tested charts satisfy the original gate at stage fourteen. The first failure is the stage-fifteen momentum row. The stage-sixteen smooth-displacement row has a substantially larger residual on the same frozen phase.

| Radial chart | Stage 14 cumulative | Stage 15 cumulative | Stage 16 new row | Stage 20 cumulative |
| --- | ---: | ---: | ---: | ---: |
| Locally enriched 64 panels | \(9.06626\times10^{-17}\) | \(3.37226\times10^{-11}\) | \(1.12839\times10^{-8}\) | \(1.68661\times10^{-8}\) |
| Native 128 panels | \(2.10392\times10^{-21}\) | \(3.37225\times10^{-11}\) | \(1.12839\times10^{-8}\) | \(1.68661\times10^{-8}\) |

Each stage from fifteen through twenty adds one independent row with multiplier rank eleven in both gauges. The rank histories and cumulative residuals agree between gauges at the reported precision. The stage-fifteen even momentum column needs a correction of norm at least \(3.63\times10^{-11}\) in the gauge coordinates when the inherited constraints, endpoints and seam data are locked. The two later displacement residuals at stages sixteen and twenty exceed the first momentum residual by over two orders of magnitude.

The weak initial-value test gives the following relative norms. Evaluate \(\dot\Psi\) on the two momentum packets and \(\dot P_\Psi\) on the two displacement packets, where the corresponding independent master rate is appreciable. The archive also records the absolute errors on the other columns.

| Radial chart | Smooth \(\dot\Psi\) | Even \(\dot\Psi\) | Smooth \(\dot P_\Psi\) | Even \(\dot P_\Psi\) |
| --- | ---: | ---: | ---: | ---: |
| Locally enriched 64 panels | \(0.10149832\) | \(0.00304454\) | \(4.68059\times10^{-4}\) | \(3.33779\times10^{-4}\) |
| Native 128 panels | \(0.10149685\) | \(0.00304392\) | \(4.84964\times10^{-5}\) | \(3.51752\times10^{-5}\) |

The change in the momentum-rate error is about a factor of ten, while the smooth displacement-rate error stays near \(10.15\%\). The 24- and 32-point field and rate coefficients differ by at most \(3.26\times10^{-49}\) in the weak norm. The corresponding difference between gauges is at most \(1.36\times10^{-33}\). The projected master pairings are \(4.87001694\times10^{-4}\) and \(1.31462882\times10^{-3}\) for the smooth and even pairs at the displayed precision on both charts. The eight weak rates for each canonical variable give a combined rank of zero for the unresolved multiplier image at the archived cutoff. The smooth momentum packet retains an absolute displacement-rate defect of \(3.0831\times10^{-3}\) in the weak norm.

The momentum-driven kinetic term accounts for the full displacement-rate defect at the recorded precision. The resolved multiplier contributes less than \(8\times10^{-25}\) in absolute weak norm. The kinetic form applied to the computed momentum-driven metric velocity recovers the discrete momentum with residual at most \(1.1\times10^{-48}\). The kinetic equation and the master-rate test therefore give distinct numerical conditions to check during refinement. Audit the adjoint of the discrete kinetic map against the independent symplectic momentum pullback on common, constraint-compatible wave packets. Track the stage-fifteen momentum row and the stage-sixteen displacement row together under the same endpoint and seam locks. The full sewing calculation requires a closed evolution that passes the independent rate check.

[Full numerical checkpoint](../../experiments/checkpoints/adm-admitted-master-replay.json)

#### Momentum constraints in the weak kinetic-rate test

The continuum inverse of the ADM DeWitt form maps the canonical tensor amplitudes \(p=(a,b,c,d)\) to \(D p=32(a-\tau/2,b,c-\tau/2,d)\), where \(\tau=a+2c\). Use the same weak \(\Psi\) and \(P_\Psi\) functionals as in the admitted-chart replay. On arbitrary tensor momentum, two integrations by parts give
\[
 {\cal Q}_{\phi}(Dp)-\frac83{\cal P}_{\phi}(p)
 =-\frac83\int\big[f_\phi C_r+g_\phi C_t\big]\,dr ,
 \quad f_\phi=-r^3\phi'-r^2\phi,\quad g_\phi=6r^2\phi ,
\]
\[
 C_r=a'+\frac{2a-2c-6b}{r}, \qquad
 C_t=b'+\frac{3b+c-2d}{r}.
\]
Compact support eliminates the integration traces. The tests have fourth-order zeros at \(1/4\) and \(3/4\). Each constraint integral is evaluated independently, with radial derivatives moved onto its smearing. An analytic off-constraint tensor and an independent strongly constrained master packet verify the two signs and the vanishing sum on the strong packet.

The \(\mathcal Q_\phi\) Riesz density in the weighted ADM tensor norm is \(5/4\) times the strong momentum lift with master profile \(\phi\) and \(a+2b=0\). Applying \(D\) to this density gives the Regge–Wheeler metric lift of \(10\phi/3\) plus its compact proper shift. The two smearing functions above correspond to that shift in the weighted ADM pairing. This identifies explicit tests that can be paired with tensor trial functions in a subsequent constrained Galerkin calculation.

Reconstruct the portable frozen momentum from its original 16-panel chart. Evaluate the two continuum rates and the two constraint moments at orders 24, 32 and 40. Reuse the signed stage-fourteen rates from the existing 64- and 128-panel replays. In each archived gauge, the defect separates into the archived rate minus the pointwise DeWitt rate on the common momentum, the two constraint integrals, and the difference between the common and archived momentum pullbacks. The latter checks the use of the portable state. Preparation does not fit the input or change its collar, embedding or boundary charges. The numerical checkpoint retains the existing stage-fifteen and stage-sixteen residuals alongside this independent comparison.

| Chart and momentum packet | Radial constraint share | Tangential constraint share | ADM rate minus pointwise DeWitt share |
| --- | ---: | ---: | ---: |
| Enriched 64, smooth | 106.637% | −5.773% | −0.864% |
| Native 128, smooth | 106.644% | −5.787% | −0.857% |
| Enriched 64, even | 113.253% | −10.422% | −2.832% |
| Native 128, even | 113.283% | −10.436% | −2.847% |

These are signed projections onto the original error vector. The norm of the native 128-panel discrete-minus-DeWitt remainder for the smooth momentum is \(2.929\times10^{-4}\), about 9.50% of the original error norm. The common and archived momentum pullbacks differ by less than \(3.44\times10^{-20}\) on the two momentum packets. The continuum identity and the four reconstructed budgets agree within \(9\times10^{-53}\) in the weak norm. This localizes the leading effect to an unresolved continuum momentum constraint in the frozen data, with a smaller separate difference in the discrete kinetic map. The same defect and budget appear in both archived gauges.

##### Compact correction with independent validation

Restrict the correction to the interior probe support and vary only the two momentum columns. Hold the eight master momentum moments and the bulk canonical pairing with the frozen metric columns fixed. The fit uses sixteen constraint moments, eight for each component. Orthogonalize four further probes against the fitted probe space without changing the original eight. Evaluate both sets at orders 32 and 40.

| Trial for the smooth momentum column | Response rank | Fitted joint constraint norm | Held-out joint norm |
| --- | ---: | ---: | ---: |
| Original input | — | \(3.347\times10^{-3}\) | \(4.376\times10^{-2}\) |
| Constraint and master moment directions | 14 | \(1.125\times10^{-3}\) | \(3.771\times10^{-2}\) |
| Add independent compact pairing directions | 16 | \(3.60\times10^{-53}\) | \(1.439\times10^{-1}\) |

The table uses order 40. The compact pairing directions recover full response rank and preserve the moment and pairing locks within \(1.50\times10^{-19}\). The smooth held-out norm grows by a factor of 3.29. The even held-out norm changes from \(8.311\times10^{-3}\) to \(8.771\times10^{-3}\). The expanded smooth correction has norm \(5.448\times10^{-4}\), with \(1.901\times10^{-5}\) outside the original inner tensor space. This compact correction is a trial in the sampled tensor functions. Its admissibility in the ADM chart requires a trial-space change and a fresh preservation check. The previously measured stage-fifteen and stage-sixteen residuals stay associated with the original frozen phase.

The relative losses of the eight compact kinetic adjoints in the original inner tensor space range from \(8.05\times10^{-4}\) to \(4.25\times10^{-2}\). The lapse pullback of the represented components removes at most \(4.89\times10^{-43}\) relative to the corresponding adjoint norms. Prioritize an analytic strong momentum lift with a matched tensor and proper-shift space. Keep the eight master moment locks and the bulk pairing, and check the strong residual throughout the support and on independent probes before repeating stages fourteen through sixteen.

~~~sh
work=/path/to/kinetic-audit
python3 experiments/einstein_compact_lapse_rebuild.py --panels 16 --work "$work"
python3 experiments/einstein_master_kinetic_audit.py \
  --geometry "$work/base-geometry.pkl" --output "$work/master-kinetic-audit.json"
~~~

[Implementation](../../experiments/einstein_master_kinetic_audit.py) · [Full numerical checkpoint](../../experiments/checkpoints/adm-master-kinetic-audit.json)

#### Strong momentum reconstruction on the admitted ADM charts

Keep the frozen metric, the boundary charge and frame slots, the half-width \(1/8\), and the original ADM actions. Write \(\tau=a+2c\) for the trace of the quadrupole momentum and choose \(a(s)\) and \(\tau(s)\) with \(s=r^2\). The other components follow from the two differential constraints,
\[
 b=\frac{ra'+3a-\tau}{6},\qquad c=\frac{\tau-a}{2},\qquad
 d=\frac{rb'+3b+c}{2}.
\]
The resulting master scalar is \(P_\Psi=r^3a''+6r^2a'+r\tau-r^2\tau'\). A symbolic comparison with the canonical pullback verifies this identity for independent functions \(a\) and \(\tau\).

Use shared cubic spline profiles for the geometric radial intervals and trace family. In the inner region include the original common quartic packet profiles and the two smooth analytic profiles. For a compact quartic profile \(g(s)\), the trace-free mode with \(a=3g/8\) is exactly the sum of the original spatial momentum column and its compact lapse tensor. This supplies the modes in the existing trial construction. A second check applies the assembled restricted kinetic form to the velocity \(32p\) of these compact trace-free modes. The continuity of \(a\) and \(b\) ensures that neither momentum constraint acquires a knot delta term.

Project the analytic family into each original tensor sampler and impose the two lapse pullbacks in a common coefficient space. Retain the projected tensor and lapse defects as independent checks. With the metric columns held fixed, preserve the eight original master momentum moments and the six antisymmetric bulk canonical pairings. Impose both the assembled ADM seam observables and the one-sided radial and tangential momentum traces. Fix the outer-wall normal momentum traces as an additional boundary control. Track the radial embedding momentum separately from the geometric seam observables. Impose the geometric flux locks before fitting the assembled seam rows in their null space. This ordering keeps the geometric data fixed when the two discretizations resolve slightly different combinations of the seam observables. The first comparison fits the physical locks alone. The second allows a common momentum correction on their null space to fit the original preservation conditions through stage fourteen. A third fit also imposes the inherited velocity tangency through stage fourteen. Stages fifteen and sixteen remain independent tests of each fit.

For each mesh and gauge, replay the original ADM preservation rows through stage sixteen and store their affine responses to the shared momentum family. Apply the stage-fourteen determined multiplier flow to the frozen and reconstructed phase in the same chart. Report the velocity's inherited tangency defect along with its weak master rates. Use Gauss orders 24 and 32 for that comparison. The eight original probe functions are held fixed while four additional orthogonal probes are constructed for validation. Separately differentiate the represented momentum at independent radial nodes on each face and check the one-sided jumps of \(a\) and \(b\). All fits reserve these pointwise evaluations and held-out constraints for validation.

##### Common 64- and 128-panel reconstruction

The common strong family has 148 analytic and embedding modes. The largest tensor representation defect is \(7.90\times10^{-45}\). The joint lapse restriction removes 25 mode directions. In both charts the compact trace-free kinetic identity holds to relative error below \(3.88\times10^{-43}\).

Fitting the physical data alone already reduces the smooth momentum packet's relative displacement-rate error to \(2.67\times10^{-18}\) and \(2.72\times10^{-19}\) on 64 and 128 panels. The first preservation failure then occurs at stage three. After incorporating the original preservation rows and inherited velocity tangency through stage fourteen in the common fit, both gauges give the following results.

| Radial panels | Frozen smooth \(\dot\Psi\) relative difference | Reconstructed smooth \(\dot\Psi\) relative difference | Cumulative stage 14 | New stage 15 row | New stage 16 row |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 0.1014983 | \(7.76\times10^{-20}\) | \(7.97\times10^{-19}\) | \(1.03\times10^{-8}\) | \(1.13\times10^{-8}\) |
| 128 | 0.1014969 | \(6.46\times10^{-21}\) | \(7.99\times10^{-19}\) | \(1.03\times10^{-8}\) | \(1.13\times10^{-8}\) |

Fitting only the static rows through stage fourteen gives a cumulative residual of \(4.17\times10^{-17}\) and an inherited velocity tangency defect of \(1.34\times10^{-15}\). Including tangency reduces the largest velocity defect to \(2.21\times10^{-16}\). The static rows and the time derivatives then both meet the archived tolerance \(9.81\times10^{-16}\). The \(\dot P_\Psi\) discrepancies at fixed metric are \(4.68\times10^{-4}\) and \(4.85\times10^{-5}\) for the smooth displacement column on 64 and 128 panels. Both quadrature orders reproduce the rate comparison.

Across both tensor components and all four phase columns, the largest independently sampled pointwise residual is \(6.18\times10^{-22}\) on 64 panels and \(4.03\times10^{-23}\) on 128 panels. The one-sided normal-trace jump maxima inside the two regions are \(4.84\times10^{-26}\) and \(1.55\times10^{-27}\). At Gauss order 40 the joint weak residual over the four reserved probes is bounded by \(1.83\times10^{-46}\) and \(1.45\times10^{-48}\). The represented joining-sphere flux changes by at most \(1.50\times10^{-29}\) and the outer-wall flux by at most \(1.63\times10^{-55}\).

The assembled seam residual on each chart is \(7.71\times10^{-18}\). The master moment and pairing defects are at most \(1.39\times10^{-27}\) and \(1.13\times10^{-19}\). The canonical radial embedding momentum changes by \(1.44\times10^{-13}\) in norm on each mesh. Its remaining response after the physical locks is below \(1.04\times10^{-39}\) in the joint fit, so keeping that additional canonical slot at its frozen value gives a separate compatibility condition.

An independent late-stage fit within the remaining momentum directions reduces the stacked stage-fifteen residual from \(2.14\times10^{-8}\) to \(5.91\times10^{-18}\), using a momentum update of norm \(1.23\times10^{-5}\). The stacked stage-sixteen residual stays at \(2.40\times10^{-8}\). Its response to the available momentum directions has Frobenius norm \(1.21\times10^{-48}\).

Build the native sample caches and replay the two unchanged actions with the following commands. The optional strong-wave face step can run as soon as a tensor sample file exists. The preparation step builds the same face cache on demand.

~~~sh
work=/path/to/strong-wave
script=experiments/einstein_strong_wave_replay.py
python3 experiments/einstein_compact_lapse_rebuild.py --panels 16 --work "$work"
python3 experiments/einstein_compact_lapse_rebuild.py --panels 128 --save-samples --work "$work"
for mesh in 64 128; do
  python3 experiments/einstein_admitted_master_replay.py prepare --mesh "$mesh" --inputs "$work" --work "$work"
  python3 "$script" prepare --mesh "$mesh" --work "$work"
  for gauge in average inner; do
    python3 "$script" replay --mesh "$mesh" --gauge "$gauge" --work "$work"
  done
done
python3 "$script" compare --test-flow-tangency --work "$work"
~~~

[Implementation](../../experiments/einstein_strong_wave_replay.py) · [Numerical checkpoint](../../experiments/checkpoints/adm-strong-wave-replay.json)

### Relational tests for conformal structure and physical scale

🟢 [Done] Falsify the proposed universal pairwise mutual-information distance $d(A,B)=\ell_0\log(1+I_0/I(A:B))$ for positive $I_0$ and $\ell_0$. Take two independent fair bits $A$ and $C$ and two registers in $B$ that store their classical copies. The joint state is diagonal with four equiprobable entries. It gives $I(A:C)=0$ and $I(A:B)=I(B:C)=\log 2$. The proposed $d(A,C)$ diverges while both legs through $B$ are finite, violating the triangle inequality. Any metric reconstruction based on additional structure must state that structure and test it independently.

🟢 [Done] Verify a local retarded-response difference in the shared-vacuum control. For the real one-excitation Hamiltonian $H_1$ and Hermitian bond operators $X_x$ that create a unit excitation from the vacuum, $i\langle[X_x(t),X_y]\rangle=-2\operatorname{Im}(e^{-iH_1t})_{xy}$ for $t>0$ and $\hbar=1$. For distinct bonds this is zero in the projector model. For nearest neighbors with hopping matrix element $-J$ it starts at $-2Jt+O(t^3)$. The identical vacuum, including all its equal-time reductions, therefore allows different retarded responses even before taking a continuum limit.

🟠 [Next] Test causal reconstruction from dynamics. Use the existing bond-projector and positive-hopping Hamiltonians as a shared-vacuum control, measuring the retarded commutator $i\theta(t)\langle[A_x(t),B_y(0)]\rangle$ with a local bond excitation and a common time unit. The hopping control has a quadratic band edge at gap closure. Test the relativistic common-cone hypothesis in a candidate with propagating gapless clock and matter probes. Control operator overlap, volume, lattice spacing and time units. Require the same limiting cone after one common clock calibration. [Bravyi, Hastings and Verstraete](https://arxiv.org/abs/quant-ph/0603121)

🟠 [Next] Test conformal scale against a physical clock and ruler. Introduce a nondynamical positive reference scale $\chi$ as a diagnostic, with $g_{\mu\nu}\mapsto e^{2\sigma}g_{\mu\nu}$ and $\chi\mapsto e^{-\sigma}\chi$. The metric $\bar g_{\mu\nu}=(\chi/\chi_*)^2g_{\mu\nu}$ is invariant for fixed reference value $\chi_*$. Define the sphere, collar and fixed generalized volume using $\bar g$ in the scale-redundant version of the test. Compare a simultaneous rescaling of $g$ and $\chi$ with a variation that changes $\bar g$ at fixed $\chi$. Derive the scale Ward identity from the same regulated bulk and boundary action, including any explicit breaking terms. Match the Ward residual and the independent physical response before proposing a dynamical scale field. This test uses the Einstein branch and its existing fixed-volume controls.

For a clock variable held Weyl-inert, the local bulk test uses the functional-density combination $2g_{\mu\nu}\,\delta\Gamma/\delta g_{\mu\nu}-\chi\,\delta\Gamma/\delta\chi$. Vary the boundary terms and regulator as well. Check the identity first for a compactly supported scale variation and then for one that reaches the collar, keeping physical boundary data fixed. Compare elapsed clock periods and ruler lengths in dimensionless units when identifying physical scale changes.

🔴 [Later] Test the inertial response of a localized wave packet with the same Hamiltonian that defines the causal cone. Determine the small-momentum dispersion and response to a conserved gravitational source using independently fixed clock and ruler units. Compare inertial and gravitational coupling via the soft-source response for more than one probe. Keep cosmology after these tests, where any expansion claim must be expressed through dimensionless clock and ruler observables.
