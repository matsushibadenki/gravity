# Ultraviolet and curvature matching

[Roadmap index](../../roadmap.md)

### Quartic constraint elimination and the smooth action response

🟢 [Done] Computed the second background variation of the reduced scalar Hessian and its canonical measure at a fixed clock reading. Evaluated the smooth determinant response on the same spatial spectral lattice used in the preceding ball tests. Reproduce the calculation with [quartic_clock_reduction.py](../../experiments/quartic_clock_reduction.py) using NumPy and PyTorch.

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

🟢 [Done] Matched the curvature and independent potential insertions in a time-dependent Laplace-type control, using the same periodic box and spectral spatial derivative as the clock reduction. Reproduce the cutoff and spacing sweep with [time_dependent_uv_match.py](../../experiments/time_dependent_uv_match.py).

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

🟢 [Done] Matched the isolated connection term of the rank-five projected tensor on the spectral spatial regulator. Tested which curvature and clock perturbations can be varied independently after applying the implemented ADM constraints. Reproduce both calculations with [projected_uv_matching.py](../../experiments/projected_uv_matching.py).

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

🟢 [Done] Measured the off-shell lapse–metric cross response of the base-metric part of the projected tensor. Compared the resulting Einstein coefficient with the independently computed time-dependent metric response. Reproduce the comparison with [off_shell_tensor_curvature.py](../../experiments/off_shell_tensor_curvature.py).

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

🟢 [Done] Fixed the linear ADM gauge on the clock FLRW reference, derived the canonical determinant cancellation for nonzero modes, and checked the unreduced scalar lapse–shift Hessian against the physical kinetic block on three grids. Reproduce the check with [canonical_clock_gauge_measure.py](../../experiments/canonical_clock_gauge_measure.py).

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

🟢 [Done] Tested the classical off-shell Ward identity and the gauge-fixing insertion on a time-dependent Einstein–clock sector with a common spectral derivative in space and time. The test exposed a substantial defect at momenta close to the lattice cutoff. Reproduce it with [off_shell_clock_ward.py](../../experiments/off_shell_clock_ward.py).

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

🟢 [Done] Specified the continuum background Hessian in all four dimensions and verified the complete component count, zero-mode prescription, Ward algebra, and leading volume divergence on a flat four-torus. Reproduce the lattice calibration with [four_dimensional_gauge_heat.py](../../experiments/four_dimensional_gauge_heat.py).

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

🟢 [Done] Matched the quadratic clock-gradient divergence of the Euclidean clock–gravity determinant on the flat spectral four-torus. The full metric–clock mixing and all ten metric components are retained. Reproduce the Ward and heat-trace checks with [clock_gradient_heat.py](../../experiments/clock_gradient_heat.py).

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

🟢 [Done] Implemented matrix-free applications of the metric–clock Hessian and the de Donder ghost on time-dependent curved four-dimensional backgrounds, with and without an independent clock gradient. Reproduce the grid sequence with [curved_clock_ward_4d.py](../../experiments/curved_clock_ward_4d.py).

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

🟢 [Done] Defined and checked a perturbative curved-space Gaussian contour and a low-mode prescription. Evaluated the metric–clock and ghost heat traces at fixed positive proper time on a static conformal family with and without a clock gradient. Reproduce the calculations with [curved_clock_heat_blocks.py](../../experiments/curved_clock_heat_blocks.py).

Use $g=e^{2w(x)}\delta$, $w=0.015\cos(2\pi x/L)$, $T=vt$, $v=0$ or $0.1$, and $L=1.8$. The action, gauge term, and ghost application come from the four-dimensional lattice Hessian in the previous section. The background is constant along the other three coordinates. Resolve every retained transverse momentum by a real sine–cosine pair and diagonalize the small remaining $x$-dependent blocks. One auxiliary phase grid with three points suffices for evaluating the quadratic form on this pair: the background is phase independent and all terms in the quadratic form have at most two phase factors. Reflections and interchange of the two transverse spatial momenta reduce the number of distinct blocks without dropping their multiplicities.

Use the background norms for symmetric metric tensors, scalars, and contravariant ghosts. For the conformal background, metric norm half-density factors cancel in covariant metric components, the scalar fluctuation is $e^{-2w}$ times its normalized component, and the ghost vector is $e^{-3w}$ times its normalized component. Multiply the metric components by $\sqrt2$ for the Einstein kinetic normalization in action units $A=1$. Then rotate the normalized unit trace direction $\delta_{\mu\nu}/2$ by $i$. The quadratic Hessian transforms by complex congruence, not by Hermitian conjugation. In the tested blocks its rotated real part is strictly positive, including with metric–clock mixing, and the heat traces are real to numerical precision. The phase of the Gaussian is fixed by continuation from the flat prescription. This check is specific to the weak backgrounds tested. [Euclidean conformal rotation](https://www.sciencedirect.com/science/article/pii/055032137890161X).

At zero transverse momentum remove the normalized profiles of the three constant coordinate vectors along Killing directions, with the companion scalar shift when the translation changes the winding clock by a constant. The code also projects out the constant coordinate vector in the $x$ direction as a continuation of the flat infrared convention. That fourth profile is fixed by prescription on this curved family and is not identified as an exact Killing zero mode. In the bosonic block fix the mean values of the normalized fields, continuing the flat moduli and scalar infrared prescription. The finite torus traces depend on this choice. The flat calibration on several blocks reproduces $11$ boson and $4$ complex ghost channels before the one-loop weighting $K_{\rm boson}-2K_{\rm ghost}$.

For the zero and first transverse momentum blocks and samples $s=0.025,0.0375,0.05$, refinement from $N_x=13$ to $17$ agrees at relative tolerance $2\times10^{-5}$ for both traces. Separately sum the full retained transverse box with mode integers between $-3$ and $3$ in each direction. Across $s=0.07,0.085,0.10$, refinement from $N_x=9$ to $13$ changes the traces by about $2\times10^{-7}$ for the curvature-only background. Including the last transverse shell changes the traces by at most about $1.6\times10^{-3}$. At $s=0.085$ the curvature-only traces are $90.361080122$ for metric plus clock and $32.879605218$ for the ghost. The analogous clock-gradient sequence is tested with the same tolerances. The two resolution checks address different grid directions. The shell change is a measured sensitivity and is not an error bound on an extrapolation.

🟠 [Next] Tighten transverse tail control as the proper-time cutoff is reduced. Use all independent background profiles from the preceding section, including temporal curvature and a clock wave at flat metric, and extrapolate the response derivatives before fitting the local coefficients. Fixed-band trace agreement for this one spatial profile leaves the ultraviolet curvature and mixed coefficients undetermined. The full generalized volume and the subtracted fixed-volume $r^4$ result remain open.

### Temporal curvature and flat clock wave

🟢 [Done] Added the temporal conformal and flat clock-wave probes under the same spectral and conformal-contour prescriptions. Run [clock_wave_uv.py](../../experiments/clock_wave_uv.py).

In the curved Fourier blocks move the winding direction onto the coordinate along which the metric varies. Relabeling that coordinate as Euclidean time gives the temporal curvature profile. With zero winding, this is a permutation of the spatial curvature probe. At nonzero winding the two profiles differ. Compare 9 and 13 points along the inhomogeneous direction and compare transverse mode bounds 2 and 3 at fixed samples $s=0.07,0.085,0.10$. In the temporal probe the maximum relative changes are $2.002×10^{-7}$ under longitudinal refinement and $1.593×10^{-3}$ from the last transverse shell. These measure finite-time trace resolution.

For the independent clock probe use a flat metric and a periodic clock-gradient wave of external momentum $q$. At quadratic order in the wave amplitude the diagonal metric insertion has zero rotated trace, and the ghost is independent of the clock. The norm of the metric–clock vertex in the rotated normalization is the scalar momentum squared times the gradient amplitude squared. Subtract the homogeneous clock-gradient response with the same integrated $X$. The continuum two-insertion momentum integral, divided by the unperturbed heat density, has form factor

$$
\int_0^1du\, e^{-s u(1-u)q^2}\left(\frac{2}{s}+u^2q^2\right).
$$

The $q^2$ coefficient is $\int_0^1[u^2-2u(1-u)]du=0$. Consequently the logarithmic shell coefficient of the flat integrated $(\Box T)^2$ term is zero in this field split and gauge. This statement treats integrated clock Hessian squared and integrated $(\Box T)^2$ as the same flat operator; curvature lifts that equivalence.

The numerical check sums the exact spectral weights with both internal global zero modes excluded when applicable. After dividing by the integrated $(\Box T)^2$, the finite shell estimates on the $129$-point grid are $3.60119\times10^{-5}$, $4.87756\times10^{-6}$ and $9.11458\times10^{-7}$ at lower proper times $0.02000$, $0.00500$ and $0.00125$. The $65$- and $129$-point sums agree within the specified fixed-band tolerance. At the smallest cutoff the $17$-point estimate is $-2.02415\times10^{-4}$. The nonzero finite-shell response includes higher-momentum and finite-box contributions.

🟠 [Next] Resolve the amplitude derivatives of the temporal and spatial curved traces, including transverse refinement at each lowered band and subtraction of lower-dimensional terms. Use a nonconformal metric probe for pure curvature-squared operators. The flat clock wave fixes one coefficient but leaves $RX$ and $R_{\mu\nu}T^\mu T^\nu$ unmeasured. Their boundary and generalized-volume contributions and the subtracted finite $r^4$ coefficient remain open.

### Mixed heat-response resolution and nonconformal curvature probe

🟢 [Done] Evaluated finite-amplitude mixed heat differences for temporal and spatial curvature, tested their cutoff sensitivity, and implemented a nonconformal shear probe. Reproduce with [mixed_curvature_response.py](../../experiments/mixed_curvature_response.py).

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

🟢 [Done] Implemented direct second curvature derivatives and direct fourth mixed curvature–clock derivatives of the regulated heat traces. Reproduce with [direct_curvature_insertion.py](../../experiments/direct_curvature_insertion.py) using NumPy, PyTorch and SciPy.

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

🟢 [Done] Factored and summed the transverse Fourier dependence of the direct mixed and pure-curvature trace derivatives. Reproduce with [transverse_insertion_sum.py](../../experiments/transverse_insertion_sum.py) and [pure_transverse_insertion_sum.py](../../experiments/pure_transverse_insertion_sum.py).

For the flat reference inside the Taylor calculation the transverse part of the heat operator is $p_\perp^2 I$. Factor out $e^{-s p_\perp^2}$ before computing the block exponential. A curvature vertex is at most quadratic in transverse momentum. A first winding vertex is at most linear in momentum and a second winding vertex is independent of momentum. Thus the coefficient of $b^2v^2$ after factoring the Gaussian has degree at most six. With temporal curvature, rotation symmetry among the transverse coordinates makes it a polynomial of degree at most three in $p_\perp^2$. With spatial curvature it is a polynomial of total degree at most three in the squared transverse time momentum and squared transverse spatial momentum. For the pure second curvature derivative the degree is at most four in momentum. The shear probe uses all three squared transverse components. Independent off-axis evaluations check the polynomial identities. The projected zero-transverse sector replaces the unprojected zero-sector polynomial value. Longitudinal Fourier insertions in the unprojected mixed calculation shift mode indices by at most the curvature order. The implementation tests that entries outside this support are roundoff before removing them for the sparse exponential.

For the mixed derivative subtract $4s^2\sum_k k^2e^{-sk^2}$ on the same momentum grid. This is the winding derivative of the flat $X$ response times the curvature derivative of the integrated $X$ volume factor. For the conformal pure derivative subtract the leading flat heat density times the second derivative of the volume factor, using the adopted finite-box projection. The shear has constant volume. The pure traces still contain the Einstein term. These operations do not fit any local coefficient to the sphere.

At $N_x=9$, the subtracted spatial mixed response at $s=0.035$ is $1.723596$, $7.261759$, and $7.273777$ for transverse bounds 3, 5, and 12. At $s=0.07$ those values are $4.382605$, $4.413309$, and $4.413309$. The temporal projection at bound 12 gives $8.192987$ and $5.322469$ at the two respective times. The summation removes large transverse-cutoff shifts seen in the earlier finite-shell estimates. It is a check at fixed longitudinal resolution and sampling times.

At $s=0.07,0.105,0.14$ the volume-subtracted pure responses on the two grids agree to better than $0.06\%$ between $N_x=9$ and 13 with transverse bound 8. At the shorter diagnostic time $s=0.035$ the shear result changes from $433.242729$ to $359.642382$ and the conformal result from $-1018.655926$ to $-935.767237$. At $N_x=13$, increasing the transverse bound from 5 to 8 changes the shorter-time shear result by about $0.022$ and the conformal result by about $0.027$. Longitudinal resolution is therefore the limiting error for these shorter-time pure probes. These are proper-time samples and are not a fit to logarithmic coefficients.

🟠 [Next] Resolve the longitudinal short-time error and verify quadrature convergence on each full band before lowering the cutoff. Separate the Einstein term from the two curvature-squared responses with independent momentum or band scaling. Use the resulting ultraviolet coefficients, a matched physical state, and the same fixed generalized volume to test the coupled $r^4$ residual. No partial heat response has been used as a sphere counterterm. [Heat-kernel expansion and local counterterms](https://arxiv.org/abs/hep-th/0306138).

### Proper-time quadrature and momentum separation of the Einstein term

🟢 [Done] Added proper-time band integration and a distinct external-momentum check for the pure metric fit. Reproduce with [curvature_band_matching.py](../../experiments/curvature_band_matching.py) and [mixed_band_resolution.py](../../experiments/mixed_band_resolution.py).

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

🟢 [Done] Verified two further pure-metric band responses under quadrature and lattice refinement, obtained an independent shear prediction from the two-wave fit, and implemented nested mixed-band quadrature. Reproduce with [curvature_band_matching.py](../../experiments/curvature_band_matching.py) and [short_mixed_quadrature.py](../../experiments/short_mixed_quadrature.py).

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

🟢 [Done] Resolved the short-band temporal mixed quadrature on the 17-point grid. At fixed band $[0.035,0.070]$ and transverse bound 12 the nested 3-, 5-, and 9-node Simpson integrals are $3.491366826$, $3.486887287$, and $3.486540709$. The last change is $0.00994\%$. Changing the transverse bound from 8 to 12 at nine nodes changes the result by $2.85\times10^{-11}$. [Nested mixed quadrature](../../experiments/short_mixed_quadrature.py).

For the pure metric fit, double $L_x$ from $1.8$ to $3.6$ with transverse length and proper-time band fixed. The two probe momenta become $q/2$ and $q$, where $q=2\pi/1.8$. The shared momentum $q$ provides a control for the changed box and infrared mode prescription. The maximum value of $s q_{\rm probe}^2$ across the band and the two waves falls from about $3.41$ to $0.85$. Use both the independent shear prediction and the direct combination $(C+3S)/q^4$ to test the extraction. This combination removes the Einstein term algebraically at each momentum and would equal $18c_{R^2}+9c_{\rm Ric^2}$ in the local truncation. For the previous box its two measured values are $-0.01451512$ and $-0.01066537$, showing the discrepancy even before fitting $c_R$. On the long box the fundamental conformal band response is $2.83247869$, $2.82674677$, and $2.82666877$ at 21, 25, and 29 longitudinal points, respectively. At 29 points the transverse bound 5 gives $2.82672474$, compared with $2.82666877$ at bound 8. The 8- and 16-node integrations agree to the displayed precision. The long-box fundamental conformal result passes the fixed-band numerical tolerance. This alone cannot test the local curvature decomposition. [Longitudinal-box matching](../../experiments/curvature_band_matching.py).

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

🟢 [Done] Completed the short-band temporal mixed integral checks. At $[0.035,0.070]$ the 21-point 3-, 5-, and 9-node Simpson integrals are $3.491366778$, $3.486887262$, and $3.486540695$. The 17-point nine-node result was $3.486540709$, a change of $1.40	imes10^{-8}$. At 21 points, changing the transverse bound from 8 to 12 shifts the nine-node integral by $2.85	imes10^{-11}$. The last quadrature change is approximately $0.010\%$. These comparisons establish convergence of this band integral to the selected numerical diagnostic tolerance. [Nested mixed quadrature](../../experiments/short_mixed_quadrature.py).

The mixed driver now persists the full sampled response through the same checkpoint mechanism as the pure driver, so the longitudinal check can compare individual quadrature samples as well as the integral. The long-box driver accepts any increasing sequence of at least two supported grids and evaluates the shear probes first. At $L_x=3.6$ the fundamental shear band response is $-1.051188791$ at 25 points and $-1.051153422$ at 29 points. Their relative difference is $3.36\times10^{-5}$. At 29 points the transverse bounds 5 and 8 agree to about $3.08\times10^{-5}$ relative, and the change between the 8- and 16-node proper-time integrals is $2.92\times10^{-11}$ in absolute units. The second-harmonic shear moves from $-4.322094709$ to $-4.321766559$ between the same grids, a relative change of $7.59\times10^{-5}$. Both shear probes pass all three numerical checks at the fixed band.

The completed 29-point checkpoint gives conformal responses $2.826668773$ and $10.837045453$ at the two momenta. All four probes pass the longitudinal, transverse, and quadrature checks at the fixed band. The Einstein-free projections $(C+3S)/q^4$ are $-0.03521772$ and $-0.01433488$. Fitting the conformal pair and the fundamental shear predicts $-5.355236445$ for the second shear, versus the direct $-4.321766559$. The 19.3% mismatch persists after numerical refinement, so these projections cannot be used as ultraviolet coefficients.

As an infrared diagnostic, restoring the global zero sector in the heat trace and using the corresponding unprojected volume subtraction changes the Einstein-free projections to $-0.01532208$ and $-0.01415452$. The zero-sector convention therefore accounts for most of the discrepancy in this particular difference of projections. A momentum dependence of about 7.6% relative to the fundamental remains. This comparison does not change the prescription for the physical clock state or certify either projection as an ultraviolet coefficient. The checkpointed driver can repeat it with `--compare-zero-projection`.

After the fixed-band numerical checks, lower the proper-time band to $[0.028,0.056]$ for a fundamental shear pilot. At transverse bound 8 and 16 quadrature nodes the 29- and 33-point responses are $-1.308558118$ and $-1.308544829$. At 33 points the transverse bound 5 gives $-1.307783109$ and the eight-node result at bound 8 agrees within $3.0$ times $10^{-11}$. This pilot passes the same 0.1% numerical criteria. It does not separately determine the Einstein and Ricci-squared coefficients.

🟠 [Next] Complete the shorter-band probe family and distinguish finite-volume and finite-momentum contributions before fitting a divergence. The long-box driver exposes the lower proper-time cutoff as a checkpoint key. The bulk coefficients and the state-inclusive fixed-generalized-volume entropy residual have yet to be determined.

### Common volume reference for the curvature fit

🟢 [Done] Corrected the volume reference in [curvature_band_matching.py](../../experiments/curvature_band_matching.py). Earlier conformal checkpoint rows subtracted 24 times the primed flat heat trace. The two curvature probes should use a common flat volume subtraction when comparing the projected and unprojected quadratic traces. The missing flat unit is independent of momentum and proper time. Restoring it subtracts 24 from the conformal heat derivative and adds $6\log 2/(L_x L_\perp^3)$ to each dyadic conformal band, since the action response per amplitude squared integrates the second derivative with weight $-1/4$. The shear probe has no quadratic volume change. The conversion is applied during matching, so the raw checkpoint data remain reusable.

For $L_x=3.6$, $L_\perp=1.8$, and the resolved band $[0.035,0.070]$, the common-reference shift is $+0.198087329$. The Einstein-free momentum projections change from $(-0.03521772,-0.01433488)$ to $(-0.01387021,-0.01300066)$. In the unprojected trace with the same volume subtraction they are $(-0.01532208,-0.01415452)$. The common reference removes the constant subtraction artifact; neither comparison meets the existing momentum consistency tolerance. The individual Ricci-squared projections with the common reference are $-0.00143858$ and $-0.00114873$. A synthetic local action check independently recovers its Einstein, scalar-squared and Ricci-squared inputs through the new extraction routine.

At $[0.028,0.056]$ the temporal mixed nine-node band integrals are $3.33146513156331$ and $3.33146513153210$ at 21 and 25 points. On the 25-point grid the five-node integral is $3.33178746622918$ and the transverse bound change from 8 to 12 is $1.79\times10^{-8}$. Longitudinal, transverse, and quadrature checks pass. This is one orientation of the mixed probe. The dyadic mixed driver now accepts the lower cutoff as a parameter and keeps it in the checkpoint key.

Both harmonics of both pure probes pass the numerical checks at $[0.028,0.056]$ on the 29- and 33-point grids. With the common reference, the Einstein-free projections are $(-0.01403405,-0.01354088)$, a difference of 3.51% relative to the fundamental, down from 6.27% at $sigma=0.035$. The scaled finite-band Einstein projection $sigma c_R$ changes from $0.01192419$ to $0.01190774$. The two Ricci-squared projections remain distinct at $-0.00140942$ and $-0.00124503$. These are converged band responses and a scaling diagnostic. They do not establish independent ultraviolet coefficients.

🟠 [Next] Complete the spatial mixed probe on the shorter band and extend the resolved cutoff and momentum sequence with the common reference. Use agreement of the local curvature projections to determine which coefficients can be used for a sphere subtraction. The finite $r^4$ balance including the constraint and state responses remains open.

### Spatial mixed convergence and longer-box scaling checks

🟢 [Done] Added joint orientation matching and independent longitudinal length to [short_mixed_quadrature.py](../../experiments/short_mixed_quadrature.py). The integrated fourth derivative is converted to an action density with factor $-1/(8 L_\perp^3 L_x)$, including the two factorials and the determinant factor. The temporal and spatial curvature responses then give the separate $RX$ and $R_{\mu\nu}T^\mu T^\nu$ projections. A synthetic local action check recovers both inputs, and a nondefault box test checks factorized against unfactorized mixed traces. The flat-gradient subtraction uses the distinct longitudinal and transverse momenta. The driver reports projections only after both orientation checks pass.

At $[0.028,0.056]$ the spatial mixed nine-node integrals at 21 and 25 points are $2.655051033989727$ and $2.655051033957530$. The five-node result at 25 points is $2.655370888723786$, and the transverse bound 8 to 12 changes the integral by about $1.77$ times $10^{-8}$. The joint checkpoint replay passes the longitudinal, quadrature, and transverse criteria for both orientations. The two finite-band mixed projections are $c_{RX}=0.001085223735$ and $c_{\mathrm{RicTT}}=-0.000661025048$. The corresponding nine-node estimates in the previous band are $0.001135739551$ and $-0.000680399965$. The propagated shifts from the tested numerical refinements are $1.05$ times $10^{-7}$ and $6.28$ times $10^{-7}$ on the shorter band. The differences from the previous band, approximately 4.45% and 2.85%, exceed those shorter-band shifts and show remaining cutoff dependence at fixed external momentum. No coefficient from either band is used in a ball subtraction.

🟢 [Done] Added configurable transverse bounds and propagated the observed refinement shifts into the Einstein-free quartic projection. For the completed band $[0.028,0.056]$ at $L_x=3.6$, the observed shifts from the three numerical refinement directions sum to $4.04\times10^{-4}$ for the fundamental and $2.61\times10^{-5}$ for the second harmonic after propagation through $(C+3S)/q^4$. The two projections differ by $4.93\times10^{-4}$. This is close to the propagated shifts. They are numerical diagnostics and do not bound the true remainder. Tightening the transverse check is particularly important once division by the small momentum to the fourth power amplifies the response error.

The first shear response at $L_x=4.2$ and $[0.024,0.048]$ is $-1.116853828$ at 33 points and $-1.116625954$ at 37 points. The 37-point transverse bound 5 gives $-1.111951449$. Longitudinal refinement and quadrature pass, while transverse bounds 5 and 8 fail the 0.1% response-level comparison. On the 33-point grid the tighter transverse comparison moves from $-1.1168538280$ at bound 8 to $-1.1168538502$ at bound 12, a change of $2.22$ times $10^{-8}$. The larger bound resolves this response at fixed longitudinal size. The complete tightly controlled two-wave fit remains pending.

🟠 [Next] Complete the refined pure-curvature family at $[0.024,0.048]$ and $L_x=4.2$ and repeat with tighter transverse bounds if needed. Then test the momentum and cutoff extrapolations before using any coefficient in the fixed-generalized-volume entropy. The state and constraint contributions to the renormalized $r^4$ term remain open.

### Tight transverse cutoff and curvature extrapolation

🟢 [Done] Verified both long-box shear harmonics at transverse bounds 8 and 12 on 33- and 37-point longitudinal grids. At $L_x=4.2$ and $[0.024,0.048]$ the 37-point, bound-12 values are $-1.1166259767$ and $-4.5458330012$. Raising the transverse bound changes each by approximately $2.22\times10^{-8}$. The longitudinal and quadrature checks pass for both shear harmonics.

🟢 [Done] Implemented common-reference cutoff diagnostics in [curvature_cutoff_extrapolation.py](../../experiments/curvature_cutoff_extrapolation.py). For each numerically resolved band, use the two harmonic projections to form a linear $q^2$ intercept of the scalar- and Ricci-squared terms and scale the Einstein projection by $\sigma$. Compare a three-band linear intercept in $\sigma$ with the two-shortest-band intercept. Propagate the observed refinement shifts through the linear weights. A synthetic test recovers the inputs after both extrapolations and the volume correction.

Both conformal harmonics also pass the longitudinal, transverse and quadrature checks. At 37 points and bound 12 their stored band responses are $3.1078970213$ and $12.3394231103$, and the respective changes from bound 8 are about $3.79$ and $3.40$ times $10^{-8}$. With the common volume reference, the Einstein-free projections are $-0.01441336$ and $-0.01407917$. Their difference $3.34$ times $10^{-4}$ is comparable to the sum of the observed refinement shifts, $3.17$ times $10^{-4}$. The requirement of a momentum-independent local projection is not resolved at this precision.

| Cutoff extrapolation | Scaled Einstein | Scalar squared | Ricci squared |
|---|---:|---:|---:|
| Three bands | 0.01183473 | -0.00014299 | -0.00139905 |
| Two shortest bands | 0.01182302 | -0.00003901 | -0.00175339 |
| Propagated observed shifts for three bands | 0.00001565 | 0.00021162 | 0.00058958 |

The Einstein intercept is consistent across the two fits on this diagnostic. The higher-curvature intercepts vary substantially. Two momenta leave the next momentum power untested, and changing $L_x$ on the shortest band confounds the cutoff comparison. These are finite-data extrapolations and no coefficient is used to subtract the physical entropy.

🟠 [Next] Compare bands at fixed box and add a momentum to test the higher-power remainder. Continue independent clock matching and the matched state and constraint calculation before inferring a renormalized held-volume $r^4$ coefficient.

### Fixed-box cutoff comparison and third-wave holdout

🟢 [Done] Implemented [curvature_momentum_validation.py](../../experiments/curvature_momentum_validation.py). At fixed $L_x=4.2$, the same two momenta can be compared between $\sigma=0.028$ and $0.024$ without changing the volume reference. A separate test removes the Einstein term through $(C+3S)/q^4$, fits a line in $q^2$ at the first two waves, and evaluates its prediction on the third wave. The line retains a $q^6$ term in the original response. The code propagates observed numerical refinement shifts through this prediction. A synthetic local action with an additional $q^6$ term gives a zero holdout residual.

The operator jet now obtains the value and both derivatives from one nested JVP. The earlier direct trace derivative at five points is reproduced to relative tolerance $10^{-8}$. The temporary checkpoints from the earlier run are unavailable. The previously recorded 37-point reference and observed grid shifts are included explicitly in the diagnostic. The new fixed-box and third-wave rows are saved in [experiments/checkpoints](../../experiments/checkpoints/) as they complete.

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

🟢 [Done] Implemented [curvature_band_batch.py](../../experiments/curvature_band_batch.py) to evaluate several proper-time bands from the same operator samples. The batch calculation uses the same 8- and 16-node quadratures and writes the existing individual checkpoint records. A seven-point numerical run reproduces the separate integrations to relative tolerance $10^{-10}$.

🟢 [Done] Extended [curvature_momentum_validation.py](../../experiments/curvature_momentum_validation.py) to run the third-wave holdout at each available fixed-box band and substitute a finer fundamental only after checking it against the 37-point result. The three-wave projections allow distinct $q^6$ terms for the conformal and shear families. Reconstruct their $q^2$ and $q^4$ coefficients and propagate the observed refinement shifts through the linear fit. A synthetic check with independent $q^6$ terms verifies the lower-order projections. The state and constraint terms are not included in this smooth-action diagnostic.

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

🟢 [Done] Added the fourth harmonic to the batch driver and implemented [curvature_four_wave.py](../../experiments/curvature_four_wave.py). It fits each response family through $q^8$, compares the lower-order projections with the previous $q^6$ fit, and propagates the observed refinements through the fits. Independently, it fits the first three Einstein-free quartic projections as a quadratic in $q^2$ and predicts the fourth. A synthetic pair of responses verifies both the coefficient recovery and the fourth-wave holdout. The box and the common volume reference are fixed for all comparisons.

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

🟢 [Done] Made the longitudinal box length a parameter of the batched curvature driver and added [curvature_cross_box.py](../../experiments/curvature_cross_box.py). The new pure probe uses $L_x=5.6$ with unchanged transverse lengths. Its fundamental momentum is $3/4$ of the $L_x=4.2$ fundamental. The cutoff comparison uses $[0.024,0.048]$ and $[0.021,0.042]$ at each fixed box length. The longer box uses 49 and 53 longitudinal points and transverse bounds 8 and 12. Fundamental conformal results on the 53-point grid are $1.727715005$ and $1.994222202$ at the two respective cutoffs and pass all three numerical checks. The comparison also tests the Einstein-free combination at the two new momenta against a $q^6$ prediction from the shorter box. This change of momentum and box probes the combined sensitivity. An overlapping physical momentum would make an additional independent finite-volume check.

The mixed probes use $L_x=2.4$ with unchanged transverse lengths and keep the same shortest band $[0.021,0.042]$ for a direct comparison with the previous $L_x=1.8$ data. Their fundamental momentum is also reduced by a factor of $3/4$. The temporal nine-node integrals at 29 and 33 points are $2.014610329765$ and $2.014610321681$. They pass longitudinal, transverse and quadrature refinement. The corresponding spatial orientation is evaluated independently.

🟢 [Done] Both mixed orientations on the longer box pass the three numerical checks. At 33 points the spatial integral is $1.795785983417$, compared with $1.795785991451$ at 29 points. At the same band the projections change from $(0.001018185747,-0.000584605416)$ at $L_x=1.8$ to $(0.000875011584,-0.000285127842)$ at $L_x=2.4$. For the longer box the observed shifts are $1.10$ times $10^{-7}$ and $6.63$ times $10^{-7}$. The changes in magnitude, about 14.1% and 51.2%, are far larger than those numerical shifts. The comparison changes both the external momentum and the finite box. [Mixed cross-box diagnostic](../../experiments/mixed_cross_box.py).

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

🟢 [Done] Added a physical-momentum comparison in [matched_wave_comparison.py](../../experiments/matched_wave_comparison.py). For the pure action, harmonic 3 on $L_x=4.2$ and harmonic 4 on $L_x=5.6$ have identical $q=2\pi\,3/4.2$. Both transverse lengths and proper-time bands stay fixed. The test compares the common-reference responses and their Einstein-free combination $(C+3S)/q^4$. At this matched momentum a difference between the two regulated responses measures longitudinal box dependence, including the finite-volume zero-sector prescription.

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

🟢 [Done] Repeated the matched pure comparison after restoring the global zero sector in the differentiated traces. Both conventions use the same full flat volume reference. The original Einstein-free differences at $\sigma=0.024,0.021$ are $-1.11215$ and $-0.89599$, respectively, in units of $10^{-4}$. With the sector restored the differences are $+6.46$ times $10^{-7}$ and $-3.75$ times $10^{-7}$. These are below the coarse-to-fine shifts of $5.94$ and $3.63$ times $10^{-5}$ in the restored responses. Thus the zero-sector exclusion explains the resolved pure box dependence to the present precision. This is a diagnostic on heat traces and does not change the physical clock prescription. Reproduce using [matched_wave_comparison.py](../../experiments/matched_wave_comparison.py) with the pure comparison and zero-sector diagnostics.

At fixed box length and fixed external harmonic, removing a finite-dimensional global sector changes the leading heat trace by a rank term. Its curvature and clock amplitude derivatives vanish at $s=0$ while the rank stays fixed. In the finite lattice calculation the remaining change is $O(s)$ at short proper time. At the derivative orders used here the changed zero-sector contributions transfer only finitely many multiples of the external momentum. The diagnostic removes a finite-band infrared effect without assigning a new prescription to the physical ball.

The same infrared diagnostic on the two lower harmonics gives the following two-band cutoff intercepts with a common volume reference:

| Longitudinal box | Restored scaled Einstein | Restored scalar squared | Restored Ricci squared |
|---:|---:|---:|---:|
| 4.2 | 0.01187579 | -0.00006698 | -0.00153792 |
| 5.6 | 0.01187551 | -0.00009024 | -0.00146966 |

The Einstein intercepts agree more closely than in the projected calculation. The higher-curvature differences are small relative to the previous numerical variation propagated through the same two-band fit. With two bands and two momenta neither the higher momentum remainder nor the short-time tail is controlled. [Restored-sector cutoff diagnostic](../../experiments/matched_wave_comparison.py).

🟢 [Done] Completed the equal-momentum mixed comparison in both boxes at both cutoffs. The new $L_x=3.6$ band passes the 41-to-45-point, transverse, and quadrature checks. The two-projection results are:

| Lower proper time | $L_x=1.8$: $RX$, Ricci–clock | $L_x=3.6$: $RX$, Ricci–clock |
|---:|---:|---:|
| 0.024 | $(0.00104872,-0.000624574)$ | $(0.00109699,-0.000789183)$ |
| 0.021 | $(0.00101819,-0.000584605)$ | $(0.00105559,-0.000710634)$ |

The raw same-momentum box differences exceed the propagated numerical shifts in both bands. The magnitude of the box difference falls at the shorter band. The projected two-band cutoff intercepts are approximately $(0.00080446,-0.00030482)$ and $(0.00076577,-0.00016079)$. Their difference is substantial for the Ricci–clock projection.

🟢 [Done] Restored the zero sector in both mixed bands at matched momentum. The raw zero-sector changes of the integrated traces agree between the two boxes to roundoff for each orientation. After volume normalization and restoration, the largest remaining same-momentum difference in the two mixed projections is $1.67$ times $10^{-9}$ at $sigma=0.024$ and $1.90$ times $10^{-10}$ at $sigma=0.021$. Both are far below the numerical shifts observed in the primed responses. The restored two-band intercepts agree across boxes, approximately $(0.00072705,-0.00001676)$. This agreement tests finite volume at one momentum. It does not test the cutoff fit over a wider range or resolve the momentum dependence of either mixed coefficient. The projected-to-restored correction is diagnostic and does not insert a new clock state.

🟠 [Next] Extend the restored common-reference comparison across cutoff and momentum ranges, especially at lower external momentum. The ultraviolet coefficients and the matched constraint and state variations remain to be fixed. None of these diagnostic coefficients has been applied to the held-volume sphere; $r^4$ cancellation remains undetermined.

### Restored short-cutoff and lower-momentum comparison

🟢 [Done] Implemented [restored_short_cutoff.py](../../experiments/restored_short_cutoff.py). It compares pure responses on the fixed $L_x=5.6$ box over the lower cutoffs $0.024,0.021,0.018$ using longitudinal points 53 and 57 for the shortest band. The corresponding restored mixed comparison uses $L_x=2.4$ at $0.021$ and $0.018$ and retains $L_x=1.8$ as a higher-momentum control. The two momenta differ by a factor of $3/4$. Both the projected band check and the independently checkpointed zero-sector correction are recorded. The reported numerical shifts are those of the raw grid test, propagated through the restored fit; they do not bound extrapolation error.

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

🟢 [Done] Added signed longitudinal, transverse, and quadrature refinement differences in [curvature_band_matching.py](../../experiments/curvature_band_matching.py). Propagating each simultaneous change through the pure projection keeps the observed cancellations between conformal and shear responses and between harmonics on the same grid. Summing magnitudes only after this propagation preserves the distinction between observed paired changes and the older independent-response variation. The three-band restored pure intercepts remain $(0.01187485,-0.00007331,-0.00151925)$. Their paired observed shifts are $(0.000003601,0.000022329,0.000068691)$, versus $(0.000005365,0.000191201,0.000530828)$ with independent-response propagation. These comparisons do not bound the cutoff or momentum remainder.

🟢 [Done] Implemented [mixed_momentum_holdout.py](../../experiments/mixed_momentum_holdout.py). It compares the original two low momenta with an independent fundamental at $L_x=3.0$ in $[0.018,0.036]$. The third momentum is $2\pi/3.0$. The code propagates the measured numerical shifts through both a linear prediction from the first two momenta and a quadratic fit to all three. The third zero-sector correction agrees between 9 and 13 points in both orientations.

The same accounting is available for the mixed orientations, whose quadrature shifts are nearly equal before subtraction. In the previous joint two-momentum, two-cutoff intercept the Ricci–clock estimate $+7.38$ times $10^{-6}$ has a paired observed shift of $4.98$ times $10^{-8}$, rather than the independent-response sum $4.16$ times $10^{-5}$. The value therefore exceeds this particular numerical diagnostic. Its sensitivity to the momentum and cutoff fits must be tested separately, and the paired shifts are not a total error bar.

🟢 [Done] Both third-wave orientations pass the longitudinal, transverse, and quadrature checks. From 37 to 41 points the nine-node integrals change from $1.393242594227$ to $1.393242504461$ in the spatial orientation and from $1.485398128938$ to $1.485398036787$ in the temporal orientation.

At fixed proper-time band the restored third-wave residual relative to the two-momentum linear prediction is $(4.763	imes10^{-7},1.379	imes10^{-6})$ in $(RX,mathrm{Ricci!-!clock})$ order. The paired observed shifts are $(6.145	imes10^{-7},5.258	imes10^{-9})$. The independent-response shifts are $(6.145	imes10^{-7},3.682	imes10^{-6})$. Fitting a quadratic in $q^2$ to all three momenta changes the Ricci–clock intercept from $-5.898	imes10^{-6}$ to $+8.552	imes10^{-8}$. The quadratic uses all three data points, and the third point changes both momentum and box length. These values establish sensitivity to the extrapolation and leave the ultraviolet coefficient undetermined.

🟢 [Done] Added `--matched-box` and `--two-bands` to [mixed_momentum_holdout.py](../../experiments/mixed_momentum_holdout.py). The volume control compares the fundamental in $L_x=3$ with harmonic two in $L_x=6$ at the same $q=2\pi/3$ and proper-time band. The second mode repeats the three-wave test at $[0.021,0.042]$ and compares two-band cutoff intercepts obtained with the two momentum fits. Both diagnostics propagate observed refinement shifts.

The zero-sector correction for the matched wave agrees across the 9- and 13-point calculations and scales inversely with longitudinal volume. In the short band it is $(-3.549\times10^{-5},1.111\times10^{-4})$ at $L_x=3$ and $(-1.774\times10^{-5},5.556\times10^{-5})$ at $L_x=6$. The full-trace comparison restores the corresponding correction in each box before forming their difference.

🟢 [Done] Replaced the dense longitudinal Fourier conjugation in the mixed insertion with orthonormal FFTs along the bra and ket site axes. The mixed heat derivatives agree with the dense reference within $6.9\times10^{-15}$ in representative spatial and temporal blocks, including harmonic two.

🟢 [Done] Both orientations pass longitudinal (37 to 41 points), transverse (8 to 12), and quadrature refinement for $[0.021,0.042]$. The third-wave residuals in $(RX,\mathrm{Ricci\!-!clock})$ order are $(5.962\times10^{-7},1.899\times10^{-6})$, with paired observed variations $(3.253\times10^{-7},7.085\times10^{-10})$. Thus the Ricci–clock discrepancy recurs in both bands. The two-band Ricci–clock cutoff intercept changes from $+7.376\times10^{-6}$ with the linear two-momentum fit to $-1.866\times10^{-7}$ with the quadratic three-momentum fit. The latter has an observed paired refinement variation of $1.284\times10^{-7}$. The two time bands determine a line exactly, and the momentum fit still combines different box lengths, so these intercepts are diagnostics.

🟢 [Done] Both orientations in the doubled box pass the 65-to-73-point longitudinal, transverse, and quadrature checks. The restored differences $L_x=6$ minus $L_x=3$ change from $(1.104\times10^{-8},-1.275\times10^{-9})$ at 65 points to $(9.893\times10^{-11},-8.271\times10^{-12})$ at 73 points. The summed paired observed variations are $(5.143\times10^{-7},4.895\times10^{-9})$. For the Ricci–clock channel the box difference and its observed paired variation are both below the short-band third-wave residual of $1.379\times10^{-6}$. This controls the box-length change at the tested momentum and band.

### Independent cutoff and momentum holdouts

🟢 [Done] Extended [mixed_momentum_holdout.py](../../experiments/mixed_momentum_holdout.py) with `--three-bands` and `--fourth-wave`. The added proper-time band is $[0.024,0.048]$ at the same three physical momenta. The additional fundamental at $L_x=3.6$ gives $q=2\pi/3.6$. Zero-sector corrections for the new rows agree between 9 and 13 points in each orientation.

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

🟢 [Done] Factorized the transverse Gaussian moments into one-dimensional sums and added configurable cap pairs to [short_mixed_quadrature.py](../../experiments/short_mixed_quadrature.py). The factorization agrees with explicit transverse enumeration through cap 16. At 9 longitudinal sites in the original fourth-wave box, the largest pointwise cap-10-to-12 changes over the shortest band are about $2.2\times10^{-6}$ in both orientations. The cap-12-to-16 changes are about $1.6\times10^{-10}$. The small-grid comparison tests tail sensitivity and still requires confirmation on the production grids.

🟢 [Done] Both doubled-box orientations pass longitudinal (65 to 73 points), transverse, and quadrature refinement. The restored differences $L_x=7.2$ minus $L_x=3.6$ in $(RX,\mathrm{Ricci\!-!clock})$ order are $(5.322\times10^{-10},-5.290\times10^{-11})$. The orientation-paired variations summed across boxes are $(2.439\times10^{-7},6.729\times10^{-9})$. Both the Ricci–clock box difference and its paired variation are below the magnitude of the fourth-wave residual $2.415\times10^{-8}$ at the tested band. The independent-response variation is $1.457\times10^{-6}$. This comparison controls box length only at this momentum and band to the resolution of the paired checks.

### Production transverse tails and the shorter cutoff holdout

🟢 [Done] Added [mixed_uv_refinement.py](../../experiments/mixed_uv_refinement.py) for cap-12-to-16 comparisons on the original production grids and for the independent band $[0.015,0.030]$ at all four original physical momenta. The driver reuses the same operator insertions across multiple time grids and retains separate quadrature and checkpoint data for each band. Grouped traces agree with separate evaluations in the small-grid reference.

The new band is held out of the three-band quadratic fit. The analysis reports the pointwise-in-momentum residual, its zero-momentum projection, and the changes in cutoff intercepts under linear, quadratic, and cubic fits. The sign and size of an intercept must be interpreted alongside the measured refinement variations and the changes across fit choices.

🟢 [Done] Applied the existing finite Fourier-transfer trace to the projected zero-transverse-momentum block. The change of basis uses the same mean-zero subspace as the original operator, and each closed curvature-order-two path visits only its starting mode and the two adjacent probe transfers. Grouped traces agree with the original full exponential within $1.8\times10^{-15}$ in tests covering both orientations and harmonics one and two.

🟢 [Done] Verified the cap-12-to-16 comparison at all four momenta and in both orientations on production grids. The largest pointwise trace change is $5.755\times10^{-8}$ in the new shortest band and $1.875\times10^{-10}$ across the three earlier bands. In the shortest band the cap change alters the restored $RX$ and Ricci–clock projections by at most $1.721\times10^{-12}$ and $8.023\times10^{-15}$, respectively. The new band passes longitudinal and quadrature refinement at all four momenta.

At fixed momenta, the fourth-band Ricci–clock residuals against the quadratic cutoff fit to the earlier bands range from $4.294\times10^{-9}$ to $1.487\times10^{-8}$. Their orientation-paired observed variations are at most $1.320\times10^{-9}$. After the four-wave momentum projection the residual is $1.523\times10^{-8}$ with observed variation $2.621\times10^{-8}$. The four-band, four-wave Ricci–clock cutoff intercepts for linear, quadratic, and cubic fits are $+3.174\times10^{-8}$, $-1.556\times10^{-7}$, and $+5.077\times10^{-7}$. The corresponding observed variations are $3.357\times10^{-8}$, $1.983\times10^{-7}$, and $1.058\times10^{-6}$. These are fit diagnostics rather than total uncertainties. For the four-band quadratic intercept the simultaneous Ricci–clock changes are $-1.596\times10^{-8}$ from longitudinal refinement, $-1.014\times10^{-13}$ from the cap increase, and $+4.207\times10^{-9}$ from quadrature refinement.

### Separate quadrature from longitudinal refinement

🟢 [Done] Added nested Romberg integration to [mixed_uv_refinement.py](../../experiments/mixed_uv_refinement.py). It reuses the nine production time nodes and recomputes the zero-sector correction with the same quadrature. For the four-wave four-band quadratic Ricci–clock cutoff fit, the separately propagated observed shifts decrease from $1.983\times10^{-7}$ to $1.017\times10^{-7}$, while the intercept changes from $-1.556\times10^{-7}$ to $-1.553\times10^{-7}$. The simultaneous longitudinal and quadrature changes in the Romberg fit are $-1.521\times10^{-8}$ and $1.030\times10^{-9}$. The earlier-band longitudinal differences still use the stored Simpson comparisons. These diagnostics measure observed changes under the stated refinements.

The Romberg all-band Ricci–clock intercepts remain sensitive to fit degree. The four-wave linear, quadratic, and cubic intercepts are $+3.165\times10^{-8}$, $-1.553\times10^{-7}$, and $+5.071\times10^{-7}$. Reduced quadrature variation leaves this fit dependence visible.

🟢 [Done] At the lowest momentum and shortest band, verified the overlap of the 9- and 17-node traces at 49 longitudinal points and ran both orientations at 53 points. With Romberg quadrature and the matching zero-sector correction, the Ricci–clock projection changes by $5.267\times10^{-13}$ from adding time nodes and by $2.879\times10^{-12}$ from refining the longitudinal grid. Substituting the refined row shifts the four-wave, four-band quadratic cutoff intercept by $3.330\times10^{-10}$. The measured change is small compared with the spread across fit degrees.

🟢 [Done] Rank individual rows by their observed contributions to the quadratic intercept variation. The largest remaining longitudinal contribution is at $L_x=3$, $\sigma=0.015$ and is $3.335\times10^{-8}$. The $L_x=3$, $\sigma=0.024$ row gives a quadrature contribution of $1.604\times10^{-8}$. The initial ranking still includes the older $L_x=3.6$ grid pair, for which the independent refinement is reported above.

### Audit of ultraviolet matching and the sphere test

🟢 [Done] At $L_x=3$, refined the longitudinal grid from 41 to 45 points in $[0.015,0.030]$ and the time quadrature from 9 to 17 nodes in $[0.024,0.048]$. Both orientations pass the refinement checks, and the denser time grid reproduces the shared nodes. With matched zero-sector corrections, the changes in $(RX,\mathrm{Ricci\!-\!clock})$ are $(-2.621\times10^{-11},+2.281\times10^{-12})$ and $(-3.123\times10^{-10},-1.942\times10^{-12})$, respectively.

🟢 [Done] Refit all four waves and four bands with these rows and the previously verified $L_x=3.6$ refinement. The Ricci–clock cutoff intercepts are $+3.163\times10^{-8}$, $-1.551\times10^{-7}$, and $+5.066\times10^{-7}$ at degrees one, two, and three. The paired variation propagated independently across rows for the quadratic fit decreases to $3.461\times10^{-8}$. The held-out shortest-band residual after the four-wave momentum projection is $1.520\times10^{-8}$, compared with a propagated observed variation of $6.622\times10^{-9}$. The refinements preserve the model dependence. Reproduce with `mixed_uv_refinement.py --analyse --quadrature romberg --refined-fit` and the production checkpoint directory.

The accumulated probes provide useful checks of the discretized trace, of the volume reference, and of individual numerical refinements. The extraction of a local Wilson coefficient needs additional evidence. For the four-wave, four-band quadratic estimate, the sums of absolute momentum and cutoff intercept weights are $21.21$ and $41.00$. Their product $869.64$ is the amplification for arbitrary uniform per-row errors. Signed paired changes can be much smaller, and they test only the simultaneous refinements actually performed. Moreover, a function proportional to $\prod_j(\sigma-\sigma_j)$ vanishes at the measured lower cutoffs $\sigma_j$ and changes the extrapolated constant. An independently justified short-time remainder or an analytic coefficient is therefore needed.

🟠 [Next] Derive the local short-time expansion of the complete gauge-fixed metric, clock, and ghost operator with its measure and contour. Verify the relevant principal symbol and show which power terms survive subtraction. For a projected kernel with a local constant term $k_0$ and bounded $O(s)$ remainder, the dyadic integral $B(\sigma)=\int_\sigma^{2\sigma}k(s)\,ds/s$ approaches $k_0\log 2$. This links the band diagnostic to the logarithmic divergence only after lower powers, operator mixing, and reference terms are controlled. The exact relation $\partial_{\log\sigma}B=k(2\sigma)-k(\sigma)$ gives a check on the running from endpoint traces without a time quadrature. Check the projected kernel directly at shared proper times and check the analytic coefficient against held-out regulated data. The standard Laplace-type result provides a benchmark. [Vassilevich, heat-kernel expansion and one-loop divergences](https://arxiv.org/abs/hep-th/0306138)

🟢 [Done] Evaluated the restored mixed kernel before integration in [mixed_kernel_endpoints.py](../../experiments/mixed_kernel_endpoints.py). Overlapping bands agree at identical proper times, including points recomputed on different production grids. At $s=0.015$ the measured Ricci–clock ratio $k(s,q)/(sq^2)$ ranges from $-0.0033184$ to $-0.0032992$ over the four momenta. This motivates testing a short-time, finite-momentum correction proportional to $sq^2$. It does not determine the local constant.

The exact endpoint derivative of the shortest band, extrapolated in momentum, is $1.464\times10^{-7}$ with three waves and $2.763\times10^{-9}$ with four. In the longest band it is $1.996\times10^{-7}$ and $-3.285\times10^{-7}$, respectively. Thus strong momentum-model sensitivity is present even before time quadrature. The shortest-band endpoint changes propagated from substituting the refined rows are at most $1.101\times10^{-9}$ in the four-wave projection.

On a periodic smooth background, integration by parts relates $\int R_{\mu\nu}\nabla^\mu T\nabla^\nu T$ to $\int[(\Box T)^2-(\nabla_\mu\nabla_\nu T)^2]$. Fix the bulk basis and track the associated total derivative separately on the replica geometry.

🟢 [Done] Checked the independent bulk basis $(RX,R_{\mu\nu}T^\mu T^\nu,(\Box T)^2)$ for the constant-winding conformal probes in [mixed_invariant_rank.py](../../experiments/mixed_invariant_rank.py). Normalized by the integrated squared conformal gradient and the squared winding, the parallel and transverse rows are $(-6,0,4)$ and $(-6,-2,0)$. Their null direction is $(2,-6,3)$. The flat clock wave adds the independent row $(0,0,1)$ after its own normalization, giving determinant $12$. If its coefficient is $c_{\Box}$, the two curved-only projections give $c_{RX}-2c_{\Box}/3$ and $c_{\rm Ric}+2c_{\Box}$. The existing flat-wave continuum form factor has zero $q^2$ coefficient in the specified gauge and starts at $-sq^4/60$ after the homogeneous subtraction. This controls the flat bulk combination for that operator. The full mixed short-time coefficient and the replica total derivative remain open.

🟢 [Done] Implemented the transverse physical-period comparison using the same momentum polynomial with rescaled Gaussian moments. Fractional-momentum insertions agree with the rescaled polynomial in both orientations. At fixed $L_x=3$, $q=2\pi/3$, and 41 longitudinal points, changing all three transverse periods from $1.8$ to $2.4$ changes the Ricci–clock endpoint by $-4.272\times10^{-17}$ at $s=0.015$ and by $+3.351\times10^{-7}$ at $s=0.048$. The $RX$ change at $s=0.048$ is $+3.916\times10^{-6}$. The cap tests at both periods agree to floating-point precision at these endpoints. The original-period traces reproduce the production checkpoints. This measures a finite transverse-volume effect in the longer-time data at the tested wave. An all-wave infinite-volume extrapolation is still needed.

### Transverse continuum at fixed longitudinal momentum

🟢 [Done] Added the analytic Gaussian moments and [mixed_transverse_continuum.py](../../experiments/mixed_transverse_continuum.py). For dimensionless transverse momentum $p=k_\perp/w$ with $w=2\pi/1.8$, the one-dimensional moments are $\Gamma(j+1/2)/(sw^2)^{j+1/2}$. Products and binomial expansions generate the two- and three-dimensional moments of the same polynomial used in the periodic trace. A periodic sum with common transverse period $P$ is multiplied by $(1.8/P)^3$ before comparing to the integral. The periodic comparison restores the global sector, whose isolated contribution per transverse volume vanishes in the continuum. Independent one-dimensional quadrature and normalized periodic Gaussian moments verify the formula.

🟢 [Done] Verified all four waves and four bands in both orientations at transverse periods $1.8$, $2.4$, $3.6$, and $4.8$. The maximum projected Ricci–clock pointwise discrepancies from the transverse continuum, over all waves and time nodes, are $3.387\times10^{-7}$, $2.037\times10^{-12}$, $2.353\times10^{-16}$, and $2.819\times10^{-16}$, respectively. The cap pairs agree at each period. The continuum longitudinal grid comparisons and 9-to-17-node quadrature checks pass. Reproduce the fit with `mixed_transverse_continuum.py --analyse` and the production checkpoint directory.

| Cutoff fit degree | Four-wave transverse-continuum $RX$ intercept | Four-wave finite-period Ricci–clock intercept | Four-wave transverse-continuum Ricci–clock intercept | Observed Ricci–clock refinement variation |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 7.315758e-4 | +3.167e-8 | -5.915e-9 | 9.865e-11 |
| 2 | 7.315580e-4 | -1.553e-7 | +5.681e-9 | 5.591e-10 |
| 3 | 7.315785e-4 | +5.073e-7 | -2.876e-9 | 2.534e-9 |

The transverse continuum removes the large negative long-band endpoint running seen at period $1.8$. For the four-wave projection on $[0.024,0.048]$ it changes from $-3.285\times10^{-7}$ to $+1.847\times10^{-8}$. After transverse decompactification, the shortest-band Ricci–clock holdout residual is $-1.965\times10^{-10}$ with observed variation $4.536\times10^{-11}$. The remaining cutoff-fit spread and the disagreement of the three- and four-wave extrapolations preclude a matched Ricci–clock coefficient. The $RX$ value near $7.316\times10^{-4}$ is a stable scale in this diagnostic.

### Matched longitudinal boxes in the transverse continuum

🟢 [Done] Added a matched-box mode to [mixed_transverse_continuum.py](../../experiments/mixed_transverse_continuum.py). It holds the physical momentum fixed when changing from the fundamental in $L_x=1.8$ or $3.6$ to harmonic two in $L_x=3.6$ or $7.2$. It uses the same transverse continuum, 17-node proper-time grids, and four bands in both boxes. The analysis replaces the two matched rows of the four-wave fit without changing its momenta, and reports the separate contribution of each replacement to the cutoff intercept.

🟢 [Done] Added a radial integration path for matched-box traces. The response quadratic in the winding direction has scalar and rank-two dependence under transverse rotations. For a transverse winding the angular average is obtained at $p_t^2=|p|^2/3$. Four radial samples determine the cubic in $|p|^2$, and an independent angular check uses the axial and perpendicular probes. On a test grid in the doubled box the radial and full Gaussian integration paths agree within $8.0\times10^{-13}$ in both orientations.

🟢 [Done] At the highest physical momentum $q=2\pi/1.8$, both orientations in the doubled box pass the 49-to-57 lattice and 9-to-17-node quadrature checks in all four bands. The Ricci–clock integrated difference $L_x=3.6$ minus $L_x=1.8$ grows from $8.780\times10^{-15}$ at $\sigma=0.015$ to $2.307\times10^{-10}$ at $\sigma=0.024$. At the longer band the separate-box refinement variation is $1.667\times10^{-14}$. The change at this fixed physical momentum is a longitudinal finite-volume effect. Substituting the highest-wave row changes the quadratic cutoff intercept by $-4.232\times10^{-10}$.

🟢 [Done] At the lowest physical momentum $q=2\pi/3.6$, both orientations pass the band checks in the doubled box. The longer bands use the 73-to-81 lattice comparison, and the two shorter bands use 81-to-89. At $\sigma=0.015$ the Ricci–clock band difference $L_x=7.2$ minus $L_x=3.6$ is $-2.845\times10^{-10}$ with a separate-box refinement variation of $1.031\times10^{-8}$. In all four bands the difference is below the observed refinement variation. The tested resolution therefore leaves the magnitude of the low-momentum longitudinal finite-volume effect unresolved.

🟢 [Done] Refit the four waves and four bands with both matched-wave substitutions. The Ricci–clock linear, quadratic, and cubic cutoff intercepts are $-1.073\times10^{-8}$, $-2.163\times10^{-8}$, and $-1.301\times10^{-7}$. The corresponding propagated observed variations are $1.835\times10^{-7}$, $1.102\times10^{-6}$, and $5.652\times10^{-6}$. For the quadratic fit, the highest- and lowest-wave substitutions change the intercept by $-4.232\times10^{-10}$ and $-2.689\times10^{-8}$ respectively. The stronger influence of the lowest wave comes with larger longitudinal grid sensitivity. Reproduce using `mixed_transverse_continuum.py --analyse --matched` with the production checkpoint directory.

### Independent local expansion of the mixed operator

🟢 [Done] Implemented [mixed_local_expansion.py](../../experiments/mixed_local_expansion.py). The calculation starts from the gauge-fixed metric–clock Fourier vertices with the trace contour already applied. The mixed insertion takes two winding derivatives. In this gauge the ghost acts on the metric gauge condition and its winding derivative vanishes. The field normalization depends on the metric, so its Jacobian also has no winding derivative in this calculation.

A vertex at winding degree $w$ is homogeneous of degree $2-w$ in the input momentum and the probe wave number. The driver reconstructs these local polynomials from operator matrix elements and checks them at a separate momentum and wave number. At curvature degree two a closed path from a given input momentum visits only that momentum and the neighboring transfers $\pm q$. The flat $e^{-p^2}$ factor is removed after scaling the loop momenta by $\sqrt{s}$. Expanding the remaining matrix exponential in the two amplitudes and the scaled probe wave number gives finite polynomials that are integrated by Hermite and generalized Laguerre moments over the fully decompactified loop momenta. The homogeneous mixed coefficient reproduces the flat $X$ subtraction.

For $z=sq^2$ the projected $RX$ kernel starts at $1.0554289963\times10^{-3}$, consistent with $1/(96\pi^2)$ in the Euclidean action normalization. The Ricci–clock kernel has zero constant at the evaluated precision and starts at $-0.0033246013383z+0.0001356980138z^2+0.0000194751779z^3$. The constant dyadic-band values are approximately $(7.31567633\times10^{-4},0)$. These numbers are obtained without fitting the production bands. The cubic prediction reduces the maximum Ricci–clock band residual on the highest wave from $9.538\times10^{-4}$ for a constant to $9.335\times10^{-8}$. At the lowest wave its maximum residual is $3.754\times10^{-10}$.

🟢 [Done] Extended the independently derived series to $z^5$ using the probe expansion through $q^{12}$. In the Ricci–clock projection the extra coefficients are $-3.54094144\times10^{-6}z^4$ and $+3.10820852\times10^{-7}z^5$. The constant is stable under the change of expansion order and the independent Gaussian rules, with a Ricci–clock value of $-1.04\times10^{-17}$ in the kernel at the higher order. Against the production data, the maximum Ricci–clock band residual decreases to $3.537\times10^{-10}$ at the highest wave and $3.571\times10^{-14}$ at the lowest. Over all sixteen band and momentum combinations, subtracting the derived nonconstant terms gives an $RX$ band constant in $[7.31567634,7.31569432]\times10^{-4}$ and a Ricci–clock band constant in $[-3.537\times10^{-10},-5.409\times10^{-15}]$. This residual range combines the finite longitudinal volume, truncation of the local series, and numerical effects.

🟢 [Done] Refined the lowest-wave doubled box at $L_x=7.2$ with 97 longitudinal points in the shortest band. The 89-to-97 comparison passes in both orientations. The separate-box Ricci–clock refinement variation decreases from $1.031\times10^{-8}$ to $2.831\times10^{-10}$. The new box difference is $-5.138\times10^{-12}$, and the 97-point residual against the independently derived $z^5$ series is $-5.174\times10^{-12}$. The box difference remains below the observed refinement variation. Substituting both matched waves gives conventional linear, quadratic, and cubic cutoff intercepts $-5.906\times10^{-9}$, $+5.687\times10^{-9}$, and $-7.258\times10^{-9}$. This extrapolation still depends on the fit degree. The directly derived local mixed coefficient and the freely fitted intercept measure different levels of control of finite-momentum terms.

### Independent pure-curvature matching and a local sphere benchmark

🟢 [Done] Extended the independent expansion to the conformal and shear probes in [pure_local_expansion.py](../../experiments/pure_local_expansion.py). At second amplitude order the local trace contains the diagonal second derivative and a pair of first derivatives linked by the flat heat divided difference. For input longitudinal momentum $k$, the shifted contribution has the weight $\int_0^1 du\,e^{-u(2k\delta q+q^2)}$ for $\delta=\pm1$ after extracting the flat Gaussian. The two metric–clock and ghost traces are evaluated separately and combined as $K_{bb}^{\rm boson}-2K_{bb}^{\rm ghost}$, with the two real Fourier phases divided out. The independent Gaussian rules reproduce the conformal volume term $24/(16\pi^2)$ at scaled time one and zero for the volume-preserving shear. Subtract the volume term and isolate the $q^2$ Einstein term before comparing $q^4$ responses.

In the action integrand with measure $ds/s$, the local Einstein coefficient is $15/(64\pi^2s)$, and the scalar-squared and Ricci-squared logarithmic coefficients are consistent numerically with $-1/(1280\pi^2)$ and $-43/(1920\pi^2)$, respectively. These are in the action normalization of the production traces and the bulk basis modulo the Euler density. The Einstein coefficients inferred from the two orientations agree. The two periodic probes leave the Euler coefficient unidentified.

🟢 [Done] Validated both probes at two physical wave numbers and all four proper-time bands with analytic transverse continuum moments. The longitudinal pairs are 53-to-57 points and, for the shortest band, 57-to-65. All pass the pointwise trace and 9-to-17-node quadrature checks. The independently derived Einstein kernel is subtracted before quadrature to keep its integration error out of the $q^4$ comparison. The band residual of the independent expansion through $q^{10}$ is smaller than the observed longitudinal-plus-quadrature variation in each row. For harmonic two at $\sigma=0.024$, the two-probe scalar-squared estimate after removing the independent higher terms is $-7.91552\times10^{-5}$, compared with the directly derived $-7.91572\times10^{-5}$.

### Fixed-momentum heat integration

🟢 [Done] Evaluate the second-amplitude conformal and shear traces at fixed physical $q$. Keep the diagonal second variation and both first-variation transfers. For $Q=\sqrt{s}\,q$, shift the scaled longitudinal loop momentum by $u\delta Q$ in the divided-difference integral. The two-propagator exponent becomes a centered Gaussian plus $u(1-u)Q^2$. Integrate the vertex polynomials against exact Gaussian moments and evaluate the remaining parameter integral with its exponential intact. The shear angular weights match the second and fourth moments in the continuum and in the periodic transverse reference. Combine the eleven metric-clock channels and four ghost channels with the original ghost weight and subtract the conformal volume term in the same normalization. The pure-curvature probes use zero background clock winding. [Implementation](../../experiments/pure_curvature_form_factor.py) · [Codello and Zanusso, heat-kernel form factors](https://arxiv.org/abs/1203.2034)

🟢 [Done] Compared all 32 pure responses in the existing four-wave, four-band benchmark at $L_x=4.2$. The harmonics are $1$ through $4$, and the lower proper times are $0.035$, $0.028$, $0.024$ and $0.021$, each integrated to twice its lower limit. Match the transverse cap and the primed sector to the stored runs. Evaluate the projector correction on the original moving ghost domain, with an independent grid check, and refine the proper-time and divided-difference quadratures separately. Use the sum of the absolute stored longitudinal, transverse and quadrature shifts as the observed variation for each row.

| Probe | Rows within observed variation | Largest absolute difference | Largest difference divided by observed variation |
| --- | --- | ---: | ---: |
| Conformal | 16 of 16 | $4.283\times10^{-4}$ | $0.05873$ |
| Shear | 16 of 16 | $2.805\times10^{-4}$ | $0.05195$ |

Independently doubling each quadrature from 16 to 32 nodes changes individual band contributions by at most $1.43\times10^{-13}$. Refining the zero-sector grid from 17 to 21 points changes the correction by at most $4.72\times10^{-15}$. The restored-sector benchmark at $L_x=5.6$ also agrees on two waves across all four transverse-continuum bands for both probes. Its largest differences are $5.553\times10^{-5}$ and $2.389\times10^{-5}$. The largest row-wise difference-to-variation ratios there are $0.1193$ and $0.1142$. The fully decompactified traces are compared with the periodic predictions separately to expose finite-volume effects. These checks concern the finite proper-time bands. Reproduce with `python3 experiments/pure_curvature_form_factor.py` in the existing NumPy, SciPy and PyTorch environment.

### Fixed-momentum integration of the mixed clock response

🟢 [Done] Evaluate the two-curvature, two-winding heat derivative at fixed $q$ for the spatial and temporal clock orientations. Keep the ordered products with one to four insertions. A closed Fourier path at this curvature order visits at most two neighboring longitudinal momenta. Cyclicity yields the $1/n$ trace weight for $n$ insertions. Integrating the simplex at fixed total time fraction $u$ on the shifted momentum gives a beta weight. Complete the square in the longitudinal Gaussian and retain $\exp[-u(1-u)sq^2]$ intact. Integrate the exact finite-degree vertex polynomials over the transverse continuum and use either the original longitudinal box or a longitudinal Gaussian integral. Use the restored zero sector and the common flat-$X$ subtraction. The metric-clock Hessian supplies the mixed derivative. The gauge-fixed ghost operator and the field-normalization Jacobian are independent of the winding in this calculation. [Implementation](../../experiments/mixed_curvature_form_factor.py)

🟢 [Done] Match all 16 bands in each orientation using $L_x=1.8,2.4,3,3.6$ and $q=2\pi/L_x$. The lower proper times are $0.015$, $0.018$, $0.021$ and $0.024$, each integrated to twice its lower limit. Compare the response per physical volume and per $q^2$. The measured variations are the absolute longitudinal grid and 9-to-17-node proper-time changes added together. The largest combined change from independent refinement of the two new quadratures is $6.11\times10^{-16}$.

| Clock direction | Original bands within observed variation | Largest original difference | Largest original difference divided by observed variation | Largest difference after local subtraction |
| --- | ---: | ---: | ---: | ---: |
| Spatial | 16 of 16 | $4.344\times10^{-11}$ | $0.00536$ | $9.075\times10^{-12}$ |
| Temporal | 16 of 16 | $4.371\times10^{-11}$ | $0.00538$ | $9.344\times10^{-12}$ |

Subtract the independently derived constants on the proper-time nodes before integration. The spatial and temporal constants agree with $1/(4\pi^2)$ before invariant projection. The projected constants are $c_{RX}=1.0554289963\times10^{-3}$ and $c_{\mathrm{RicTT}}=-1.04\times10^{-17}$, numerically consistent with $1/(96\pi^2)$ and zero. The local-subtracted data agree with the fixed-wave integral within the observed variation, new quadrature variation and a roundoff allowance of $64$ machine epsilons times the integrated flat-$X$ scale. The maximum discrepancy fractions of that combined allowance are $0.429$ for the spatial response and $0.347$ for the temporal response. The rows outside the bare refinement variation differ by at most $2.45\times10^{-15}$. An equal-wave control on the doubled $L_x=3.6$ box also agrees across all four bands. The shortest-band $L_x=7.2$ check uses the stored 89-to-97-point pair.

| Projected invariant | Data after subtracting the local constant | Maximum absolute decompactified remainder after subtracting the independent series through $(sq^2)^5$ |
| --- | ---: | ---: |
| $RX$ | $[6.372\times10^{-5},\;4.138\times10^{-4}]$ | $1.348\times10^{-10}$ |
| $R_{\mu\nu}\nabla^\mu T\nabla^\nu T$ | $[-9.538\times10^{-4},\;-1.515\times10^{-4}]$ | $1.230\times10^{-10}$ |

The finite-band residual after subtracting only the local constants is resolved in both projections. The largest data-minus-series residues are $1.798\times10^{-9}$ and $-3.537\times10^{-10}$. At that wave and band the longitudinal volume effects account for $1.663\times10^{-9}$ and $-2.307\times10^{-10}$, respectively. The decompactified form factors account for the remaining series error within the numerical variation. These bulk comparisons leave the boundary and state contributions to the physical sphere open. Reproduce with `python3 experiments/mixed_curvature_form_factor.py`.

### Local sphere benchmark

🟢 [Done] Added a flat CFT control with the same matched local band action in [matched_pure_ball.py](../../experiments/matched_pure_ball.py). Write $A,B,D$ for its $R,R^2,\mathrm{Ricci}^2$ coefficients. For a flat reference sphere its curvature-derivative entropy and first-order generalized-volume variation are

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
