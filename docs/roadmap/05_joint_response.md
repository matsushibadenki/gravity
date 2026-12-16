# The entropy-response filter and joint response

[Roadmap index](../../roadmap.md)

## 3. Joint gravitational response in a single model

### Entropy-response filter

For the coupled clock–gravity candidate, use the regional algebra and normalized trace tested in the [cut-and-glue calculation](02_adm_and_master_variables.md#implementation-order-and-decision-criteria). The vacuum Einstein composition test calibrates the boundary prescription. The microscopic candidate must also satisfy the entropy and geometric response criteria below.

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

Use the [relational position benchmarks](07_relational_position.md) when a candidate reconstructs the observer, center, or region from internal reference systems or quantum correlations. These checks calibrate the observables used in the entropy and causal comparisons.

### Composite spin-two tests

🔴 [Later] Apply the following tests to a microscopic candidate for the radiative sector of the [joint response checks](#joint-response-checks). Keep the current vacuum ADM calculation as an independent calibration. A candidate can fail early. Passing these tests still leaves the fixed-volume entropy comparison open.

**Start with the proposed operator.** For two vector fields in four spacetime dimensions, take

$$
H_{\mu\nu}=A_\mu B_\nu+A_\nu B_\mu-\tfrac12\eta_{\mu\nu} A\cdot B .
$$

The trace vanishes identically. In signature $(-,+,+,+)$, choose $k^\mu=(1,0,0,1)$ and equal transverse polarizations $A^\mu=B^\mu=(0,1,0,0)$. Then $k^\mu H_{\mu\nu}=-k_\nu/2$. This example shows why tracelessness alone cannot establish transversality. It leaves the physical spectrum undecided. If the vectors carry gauge redundancy, construct a physical probe or verify invariance of its matrix elements under both gauge transformations.

1. **Resolve the spectrum before projecting.** Specify the Hamiltonian, physical constraints, vacuum and operator normalization. If the model uses periodic internal phases, specify how they generate the vector operators. Measure the connected two-point function across scalar, vector and tensor channels at several nonzero momenta. Compare independent free vectors with a free massless transverse-traceless (TT) field. At fixed physical momentum take the large-box and continuum limits before shrinking the spectral window around the proposed pole. Require nonzero positive delta-function weight in both helicities $+2,-2$ and test the dispersion against matter as momentum decreases. Track extra physical polarizations before any TT projection. A finite-box peak alone is inconclusive. A resolved continuum with no pole rules out this operator as evidence for a graviton. [Existing polarization and dispersion controls](01_theory_foundations.md#local-constraint-and-dispersion-test)

2. **Check the total energy carrier.** Identify the generator of translations, including boundary contributions. Determine whether a conserved total stress tensor has Lorentz-covariant physical matrix elements and supplies that generator in the continuum. Check its forward matrix element on the proposed massless states. If all [Weinberg–Witten hypotheses](https://www.sciencedirect.com/science/article/pii/0370269380902129) hold, an energy-carrying massless helicity-two state contradicts them. Document which assumption fails and how the energy is recovered. Lattice Lorentz breaking alone cannot settle this continuum question.

3. **Measure universal coupling and self-interaction.** In a Lorentz-invariant scattering regime with the required soft poles, extract each leading soft coupling $g_a$ independently with the tensor normalization fixed by its pole. Use mixed-species processes with nonzero momentum transfer and include hard tensor legs. Test decoupling of a pure-gauge soft polarization through $\sum_i s_i g_{a_i}p_i^\nu=0$, with $s_i=+1$ for outgoing and $-1$ for incoming hard legs in the soft limit. For elastic $a+b\to a+b$ this reduces to $(g_a-g_b)\Delta p_a^\nu=0$. Include deliberately unequal couplings as a failure control. Require a common nonzero coupling consistent with the independent static $G_{\mathrm N}$ in the same convention. [Weinberg on soft emission](https://doi.org/10.1103/PhysRev.135.B1049)

   Independently derive the cubic action and first correction to the gauge transformation from the candidate. Check $\delta_0 S_3+\delta_1 S_2=0$ including the specified boundary terms, and trace any defect to a vertex or a boundary variation. This tests the first nonlinear consistency condition. If asymptotic scattering is unavailable, keep the soft comparison open. [Deser on gravitational self-interaction](https://arxiv.org/abs/gr-qc/0411023)

### Internal energy, inertia and gravity

🔴 [Later] Test whether the same generator accounts for the inertia and passive gravitational response of stored energy. First add the four-momenta of two massless excitations with opening angle \(\alpha\). Check \(M^2c^4=2E_1E_2(1-\cos\alpha)\) under boosts, including parallel rays and equal counterpropagating rays. The latter give \(M=2E/c^2\) for the pair. A claim of a stable composite also requires a spectral or lifetime test against the free two-particle continuum. [Spectral controls](#composite-spin-two-tests)

Compare two stationary internal states of one isolated cavity in its rest frame. Include the radiation, wall stresses and interaction energy in the conserved total stress tensor. Account for energy exchanged during preparation. Measure the total rest-energy difference \(\Delta E_0\), then infer each inertial mass from the curvature of its energy at zero total momentum, \(M_{\rm in}^{-1}=\partial_P^2 E|_{P=0}\) along a chosen axis. Independently infer the passive mass from the force \(F_x=-M_{\rm grav}\partial_x\Phi\) in a weak, slowly varying external potential calibrated with a reference probe. Derive the coupling from the candidate action before testing the force. [Cavity energy accounting](https://arxiv.org/abs/1108.2250) · [Clock and release control](#clock-redshift-free-fall-and-tides)

Require \(\Delta M_{\rm in}=\Delta M_{\rm grav}=\Delta E_0/c^2\) within controlled errors as the field gradient and tidal corrections are reduced. Vary the orientation and the fraction of energy in the walls at matched total rest energy. A residual dependence on energy partition calls for a stress-conservation check before inferring a failure of universal coupling. [Coupled propagation](07_relational_position.md#coupled-propagation-and-a-mass-gap)

### Bekenstein-Hawking entropy

🔴 [Later] Test whether a candidate that passes the joint response checks reproduces the leading entropy of a stationary black-hole horizon in its four-dimensional Einstein regime. Take $A_H$ from the induced metric on the horizon and $G_{\mathrm N}$ from the independent long-distance static response. The area law fixes the target normalization. [Gibbons and Hawking, gravitational partition functions](https://doi.org/10.1103/PhysRevD.15.2752)

$$
\frac{S_{\mathrm{BH}}}{k_{\mathrm B}}=\frac{A_H}{4\ell_{\mathrm P}^2},\qquad
\ell_{\mathrm P}^2=\frac{\hbar G_{\mathrm N}}{c^3}.
$$

1. **Calibrate with Schwarzschild.** For each of several masses $M$, compute the entropy by varying the Euclidean opening angle at fixed mass. Check $A_H=16\pi G_{\mathrm N}^2 M^2/c^4$ and derive $T_H=\hbar c^3/(8\pi k_{\mathrm B}G_{\mathrm N}M)$ from the surface gravity or Euclidean regularity with asymptotically normalized time. Use $d(Mc^2)=T_H\,dS_{\mathrm{BH}}$ as a separate check of the entropy calculation. [Hawking, particle creation by black holes](https://doi.org/10.1007/BF02345020)
2. **Specify the microscopic entropy.** Fix the horizon-regular state, the exterior algebra, and the treatment of any boundary or clock degrees of freedom. Compute the entropy from that prescription and match local terms to the effective action using the same regulator. Count the local area contribution already absorbed into the renormalized Newton constant once. Track higher-curvature Wald terms and finite exterior matter contributions when present. [Susskind and Uglum, entropy and Newton constant renormalization](https://arxiv.org/abs/hep-th/9401070) · [Wald, Noether-charge entropy](https://arxiv.org/abs/gr-qc/9307038)
3. **Compare across horizon sizes.** Remove the numerical regulator at fixed physical horizon size and infrared boundary conditions before comparing large horizons. Report infrared sensitivity and uncertainties for both $S_H/S_{\mathrm{BH}}$ and the area slope $\eta_H=\partial(S_H/k_{\mathrm B})/\partial A_H$ along the stationary family. Check that both $S_H/S_{\mathrm{BH}}$ and $4\ell_{\mathrm P}^2\eta_H$ approach one and that $\eta_H$ agrees with the vacuum area coefficient in the same units. Check the first law with independently determined energy and temperature using the same time normalization. The Schwarzschild calculation calibrates these checks. The microscopic test requires its own entropy prediction with the static value of $G_{\mathrm N}$ held fixed.

### Black-hole clock and curvature control

🟢 [Done] Check the effect of the proposed nested logarithm of the remaining proper time on an exact Schwarzschild infall. For a radial geodesic released from rest at infinity, let $r_s=2G_{\mathrm N}M/c^2$ and $\Delta\tau=\tau_* - \tau$. Integration of $dr/d\tau=-c\sqrt{r_s/r}$ yields $r^{3/2}=(3/2)c\sqrt{r_s}\,\Delta\tau$. The Kretschmann scalar is finite at the horizon, with $K(r_s)=12/r_s^4$. [Schwarzschild reference geometry and infall](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html)

$$
K=\frac{12r_s^2}{r^6}=\frac{64}{27c^4(\Delta\tau)^4}.
$$

For $0<\Delta\tau\leq t_0$, the new label $T=t_0\log[1+\log(t_0/\Delta\tau)]$ gives $\Delta\tau=t_0\exp(1-e^{T/t_0})$. Thus $K(T)=64\exp[4(e^{T/t_0}-1)]/(27c^4t_0^4)$, and integrating $d\tau/dT$ from $T=0$ to $\infty$ still gives $t_0$. The coordinate relabeling preserves the finite proper duration and the divergent scalar. Use this exact result as a control for an operational clock model.

🔴 [Later] Test curvature-dependent clock synchronization if a covariant action supplies its backreaction. A factor with asymptotics $S(K)\sim1/\log\log(K/K_0)$ gives divergent $K S(K)$ on the Schwarzschild solution. For an action-based proposal, derive and solve the constraints and metric equations and check curvature invariants, transported tidal components and extendibility of causal geodesics. In the static one-function ansatz $f(r)=1-2G_{\mathrm N}m(r)/(c^2r)$, use $m=O(r^3)$ with $m'=O(r^2)$ and $m''=O(r)$ as a regular-center control. Check the horizon entropy and asymptotic normalization from the same action in its Einstein regime. [Hayward, nonsingular spherical geometries](https://arxiv.org/abs/gr-qc/0506126)

### Quantum clock memory and relative phases

🔴 [Later] Use two-stage suppression of clock updates as a model-building target. The reference rate equations $\dot A=e^{-A}/t_0$ and $\dot T=t_0\dot A/(1+A)$ with $A(0)=T(0)=0$ yield $T=t_0\log[1+\log(1+t/t_0)]$. Derive or reject the two rates in an autonomous quantum model with a finite, declared memory or a hierarchy of ancillas. Measure the readout and its backreaction from the same generator. Compare against a memoryless control and vary the memory depth independently of the readout resolution. The rate equations give a reference trajectory for that comparison.

🔴 [Later] Test curvature-dependent relative phases with Ramsey probes and an independent reference clock. A common $T(t)$ gives $H_{\mathrm{eff}}(t)=\dot T(t)H$. A prescribed delay on fixed spectral projectors instead gives a diagonal Hamiltonian with eigenvalues $E_n\dot T_n(t)$. Compare a common relabeling, level-dependent coherent phases, and a distribution of relative delays using the same state and readout. For zero-mean Gaussian relative timing noise, the reference visibility is $\exp[-(\Delta E)^2\sigma_T^2/(2\hbar^2)]$. A phase-only model commuting with $H$ preserves its populations and mean energy. For $\sigma_T\propto\log\log(K/K_0)$ the Gaussian factor also decays more slowly than any inverse power of $K$. Derive a conserved stress tensor and a metric response from the same clock interaction before interpreting loss of visibility as curvature suppression.

🔴 [Later] Use changes of Fourier coordinates as diagnostics for the independently defined clock records. Calibrate the original proper-time Fourier spectrum and the Mellin spectrum on a known log-periodic signal. For the nested-logarithm coordinate $u=\log\log(t/t_0)$ on $t>t_0$, compare the spectrum with the Jacobian $du=dt/[t\log(t/t_0)]$. If the recorded signal uses the $L^2(dt)$ norm, transform its amplitude with the corresponding square-root Jacobian. Check norm or inverse-transform recovery and run the same warp on null controls. Compare spectra across readout windows so that reparameterizing one trace supplies the baseline for any claimed physical phase effect.

#### Spin precession and relative clock rates

🔴 [Later] Measure a Ramsey spin phase against an independently calibrated clock. For constant splitting $H_0=\hbar\omega_0\sigma_z/2$, the reference phase is $\omega_0 t$. A common time relabeling $\tau(t)=\tau_0\log[1+\log(1+t/t_0)]$ with positive $t_0$ and $\tau_0$ produces the same phase-versus-reference-phase curve when applied to both probe and clock. A prescribed spin-only drive $H(t)=\dot\tau(t)H_0$ gives $\phi(t)=\omega_0\tau(t)$ against the laboratory clock, with rate

$$
\dot\phi(t)=\frac{\omega_0\tau_0}{(t+t_0)[1+\log(1+t/t_0)]}.
$$

Use both as calibration controls for the autonomous memory model above. Compute the phase and visibility from the same probe–memory generator and readout, with the reference clock outside the proposed coupling. Compare a memoryless interaction and a prescribed drive at matched initial phase rate. Require a stable phase-versus-reference-phase signal on held-out time windows as memory depth and readout resolution vary independently. Account for dephasing separately using the visibility. An imposed drive establishes the target trajectory. Deriving it from the autonomous dynamics remains the physical test.

### Discrete scale invariance and a regular-core benchmark

🔴 [Later] Test whether a local quantum hierarchy with the recursion $N_{n+1}=N_n+N_{n-1}$ generates discrete scale invariance in an independently measured correlation or static response. With a phase shift $\Delta\theta$ per level, $r_n=r_0\lambda^n$ and $\theta_n=n\Delta\theta$ give a logarithmic spiral in the scale and phase variables. The Fibonacci counting model gives $\lambda=\varphi=(1+\sqrt5)/2$ if each level's physical length is proportional to its count. Derive or test that length assignment. Compare with a periodic hierarchy, a different growth ratio, and a shuffled placement at matched density. Require a log-period and phase stable under refinement, and test rotational symmetry and the independent low-energy gravity checks before associating the phase-space pattern with a spatial geometry. [Sornette, discrete scale invariance](https://arxiv.org/abs/cond-mat/9707012)

For $N_n=C\varphi^n(1+o(1))$ with $C>0$, the identity $\log\log N_n=\log n+\log\log\varphi+O(n^{-1})$ is a count-to-coordinate control. Any operational identification of this coordinate with time requires clock dynamics and a physical readout.

🟢 [Done] Check the weak-field template $\Phi=-G_{\mathrm N}M[1+\varepsilon\cos(\omega\log(r/r_0))]/r$ with $\omega=2\pi/\log\lambda$. Away from the origin its Poisson density is $M\varepsilon[\omega^2\cos(\omega\log(r/r_0))-\omega\sin(\omega\log(r/r_0))]/(4\pi r^3)$. It changes sign, and the enclosed Newtonian mass inferred from $r^2\Phi'/G_{\mathrm N}$ oscillates without a limit for a nonzero constant amplitude. Use a matched finite scale window for a candidate exterior. Derive the modulation and its bounds from the same local interaction that yields the long-distance Newton constant.

🟢 [Done] Use the dialogue's mass profile $m(r)=Mr^3/(r^3+\ell^3)$ as a static geometric control. For $f(r)=1-r_s r^2/(r^3+\ell^3)$, the center has $K(0)=24r_s^2/\ell^6$. Positive-radius horizons exist only for $\ell^3\le4r_s^3/27$, with a double root at equality. Check the invariant and the horizon condition independently. This provides a bounded-curvature reference geometry for testing a proposed source.

🟢 [Done] Check the outer-horizon first law as an independent diagnostic of the static ansatz. On the nonextremal outer branch and at fixed $\ell$, the horizon equation gives $r_s=r_H+\ell^3/r_H^2$. For the temperature from $f'(r_H)$ and the Einstein area entropy $S_{\rm area}$, this branch gives

$$
\frac{d(Mc^2)}{dr_H}-T_H\frac{dS_{\rm area}}{dr_H}
=\frac{c^4}{2G_{\mathrm N}}\frac{\ell^3}{r_H^3+\ell^3}\left(1-\frac{2\ell^3}{r_H^3}\right).
$$

The difference is resolved at finite $r_H$ and vanishes in the large-horizon limit. An action-based completion must account for it through the energy, entropy and any matter or clock work terms of that same theory.

🔴 [Later] Derive the stress and clock backreaction for any proposed realization of the regular core. Check conservation, a horizon-crossing freely falling frame, causal geodesic extension, and the response of the inner horizon to ingoing and outgoing perturbations. Compare a control that preserves the same asymptotic mass and admits a common entropy and temperature calculation from its action. Use the Schwarzschild and Bekenstein-Hawking benchmarks when the outer horizon lies in the Einstein regime. [Hayward, regular spherical geometry](https://arxiv.org/abs/gr-qc/0506126) · [Carballo-Rubio et al., inner-horizon stability](https://arxiv.org/abs/2205.13556)

### Clock redshift, free fall, and tides

🟢 [Done] Establish an independent operational control for the joint response test. Use the static metric $ds^2=-N(x)^2dt^2+dx^2+dy^2+dz^2$ with $c=1$ and proper radial ruler $x$. A held clock has rate $N$ and signed proper acceleration $a_{\rm hold}=\partial_x\log N$ along $x$. At release from rest the trajectory initially has $d^2x/d\tau^2=-a_{\rm hold}$. The geodesic four-acceleration vanishes. The signed longitudinal tidal coefficient in the falling frame is $-N''/N=-\partial_x a_{\rm hold}-a_{\rm hold}^2$. A simple difference of coordinate accelerations omits part of this transport. [Reference calculation](../../experiments/static_clock_and_free_fall.py) · [Roura, quantum-clock redshift](https://arxiv.org/abs/1810.06744)

Integrate the geodesic equations independently and project the displacement of initially parallel nearby geodesics onto the central, parallel-transported spatial basis. The finite separation is halved as a check. A constant-gradient Rindler lapse $N=1+0.25x$ has zero tidal response even though the clocks at fixed $x$ have distinct rates. Adding $0.18x^2$ preserves the rate and its first derivative at the center and yields the limiting tidal coefficient $-0.36$. At the shortest tested proper duration the projected values are zero to $2\times10^{-6}$ and $-0.35999436$, respectively. The untransported Rindler coordinate separation gives $+0.06250184$ on the same sample. These are kinematic reference geometries for a local probe, with the lapse specified independently of any field equation.

Use two probe masses and two internal levels. For level $s=0,1$, put $M_s=m+s\omega$ and compare the autonomous Hamiltonians

$$
H_s^{\rm metric}=N(x)\sqrt{M_s^2+p^2},\qquad
H_s^{\rm clock}=\sqrt{M_s^2+p^2}+s\omega[N(x)-1].
$$

Both give the same static gap $\omega N(x)$ and the same dispersion where $N=1$. The rate gradient is reconstructed from the gaps and checked against the held-observer acceleration. Both Hamiltonian trajectories conserve their energy. For $m=0.8$, $\omega=0.1$ and $N'(0)=0.25$, the first Hamiltonian gives release accelerations near $(-0.25,-0.25)$, while the second gives $(0,-0.02778)$. The mismatch shows why spectroscopy and release must be predicted separately by a candidate using the same generator. [Reproduction](../../experiments/static_clock_and_free_fall.py)

🔴 [Later] Apply this control to a microscopic candidate after its regional algebra and low-energy modes are fixed. Calibrate the clock gaps, inertial dispersion, and ruler independently. With a single generator and a fixed physical source, compare the held-clock gradient, free release of two probes, and their transported relative acceleration over directions and resolutions. Require a flat accelerated control with a nonzero held-clock gradient and zero transported tidal response. Keep the measured tidal tensor distinct from information-transport speeds and entropy production. The existing comparisons of diffusion, mutual information, and retarded propagation already address the causal dynamics proposal. [Companion lattice controls](04_benchmarks_and_open_problems.md)
