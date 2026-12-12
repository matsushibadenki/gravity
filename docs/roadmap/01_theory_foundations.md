# Theory foundations and comparison models

[Roadmap index](../../roadmap.md)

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

🟢 [Done] Isolated a curvature-order counterexample in the isotropic bond response with the leading uniform response removed at the ball center. Run [curved_ball_entropy_filter.py](../../experiments/curved_ball_entropy_filter.py).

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

For the area check, a conformal perturbation $h=(1-\epsilon f)I$ gives $\delta A_h|_V=A_0(\langle f\rangle_{\rm ball}-\langle f\rangle_{\rm surface})$, where $A_0=4\pi r^2$. This includes the boundary displacement needed to hold the physical volume fixed. At first order the same result applies to the geodesic ball because the round reference sphere is stationary for volume-preserving shape changes. Numerical surface and volume averages over four radii give $R_{\rm UV}/(\eta_0\delta A_h|_V)\to-5$.

With $R_*=1/|k|$, the normalized curvature residual tends to $-4\pi/3$. A constant area coefficient fails on this state family if its tangent is admitted as a physical perturbation. The construction establishes a valid microscopic state variation and a nonzero geometric response. It does not show that a particular stable low-energy Hamiltonian admits the spatial profile in its physical sector. Accordingly, the dynamical candidate remains inconclusive unless its allowed perturbations are specified independently. In particular, removing only a homogeneous mode does not itself prove the required local entropy response on the remaining admissible profiles.

#### Small-ball numerical control

🟢 [Done] For $x=kr$, let $S$ and $B$ denote the normalized surface and volume means of $\cos(kz)$. The exact windows in three spatial dimensions obey

$$
S-1=xj_1(x)-2\sin^2(x/2),\qquad B-S=j_2(x),\qquad B-1=(S-1)+j_2(x).
$$

Here $j_l$ is a spherical Bessel function. The first identity follows from $xj_1(x)=\sin(x)/x-\cos(x)$ and the second from the recurrence for $3j_1(x)/x$. The zero-mode differences vanish by continuity. Directly subtracting the two means in binary64 can lose the entire $O(x^2)$ signal. The shared [cosine windows](../../experiments/ball_windows.py) avoid that subtraction. The static and CFT areas use $+8\pi\Psi r^2 j_2(x)$, while the moving clock metric with perturbation $+2fI$ uses $-8\pi r^2 j_2(x)$. The moving-ball solver tracks the fractional radius shift $d$ and subtracts the flat volume using $d+d^2+d^3/3$ before root finding.

Independently, the [bond test](../../experiments/curved_ball_entropy_filter.py) integrates $-2\sin^2(xu/2)$ over $u=|z|/r$ on $[0,1]$. The surface weight is one and the cross-sectional volume weight is $3(1-u^2)/2$. At $x=10^{-8}$ the previous radial integrand rounded the volume response to zero and returned a residual-to-area ratio near $-2$. With 12,000 midpoint nodes the ratio is $-5.000000046$. The original four-radius conclusion is unchanged. The [regressions](../../tests/test_ball_windows.py) check both signs of the wave number, the zero mode, an 80-digit reference for the windows and an independent moving-boundary solve down to $r=10^{-12}$ at $k=1$. These are continuum reference integrals. They supply no estimate of a lattice cutoff error.

### Dynamical admissibility of the nonuniform bond perturbation

🟢 [Done] Constructed a positive local bond Hamiltonian, specified its low-energy window before the entropy test, and checked that the nonuniform tangent is admissible. The $r^4$ mismatch persists for this dynamical candidate. Run [low_energy_curved_ball.py](../../experiments/low_energy_curved_ball.py).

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

🟢 [Done] Restored the spatial trace in a local constrained comparison model, defined its area response for a tracked boundary, and tested a gauge-invariant coupling to the massive shell. Reproduce the checks with [gauge_shell_mixing.py](../../experiments/gauge_shell_mixing.py).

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

🟢 [Done] Tested the static coupling and integrated the local entropy residual on a fixed-volume ball. The calculation is linear in a prescribed conserved source in the comparison model. Reproduce the checks with [static_ball.py](../../experiments/static_ball.py).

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

🟢 [Done] Evaluated the vacuum-subtracted CFT state contribution for a static conserved density mode. It cancels the area term at the matched Einstein coupling and leaves the massive-shell entropy residual. Reproduce the quadrature with [cft_ball_balance.py](../../experiments/cft_ball_balance.py).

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
