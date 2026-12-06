# Clock replicas and separated slabs

[Roadmap index](../../roadmap.md)

### Punctured cone and the canonical tip condition

🟢 [Done] Matched the punctured-cone boundary to the finite-energy canonical gluing and exhibited an alternative tip prescription with a surviving entropy shift. Reproduce the most slowly converging radial sector with [punctured_cone.py](../../experiments/punctured_cone.py).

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

🟢 [Done] Defined a clock on the regulated spatial lattice and derived the canonical replica trace from its physical Hilbert space. Exact synchronization and conditioning give ordinary cyclic gluing without an extra clock-induced tip interaction. Reproduce the constraint and replica-wiring checks with [synchronized_clock_replica.py](../../experiments/synchronized_clock_replica.py).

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

🟢 [Done] Retained physical clock offsets, coupled them to a shell oscillator, and compared two regional algebras under the same reference-clock conditioning. Run [relative_clock_entropy.py](../../experiments/relative_clock_entropy.py).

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

🟢 [Done] Built a rotationally invariant Gaussian clock-tensor interaction. Found cutoff-dependent whole-shell entropy before introducing any spatial cut, and established that the continuum and infinite-clock-gap limits of its entropy per site do not commute. Run [clock_tensor_limits.py](../../experiments/clock_tensor_limits.py).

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

🟢 [Done] Implemented shell-only and joint slab traces with all local tensor components. The finite-lattice results show a nonzero difference between the two regional algebras after the bulk subtraction, consistent with a regulator-dependent area divergence. Run [clock_tensor_slab.py](../../experiments/clock_tensor_slab.py) with Python and NumPy.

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

🟢 [Done] Compared two spatial derivative stencils at fixed physical box size and three slab widths. An equal-area subtraction leaves a nonzero width-dependent signal consistent across the two regulators at the tested resolutions. Run [slab_finite_entropy.py](../../experiments/slab_finite_entropy.py) with Python and NumPy.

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

🟢 [Done] Varied slab width, normal box length, and transverse box size independently. Recomputed the uncoupled baseline at each configuration. Run [slab_width_decay.py](../../experiments/slab_width_decay.py) with Python and NumPy.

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

🟢 [Done] Computed disjoint-slab mutual information at fixed widths and varying separation. Checked two lattice spacings, two Hessian stencils, and independent changes of the normal and transverse box sizes. Run [disjoint_slab_information.py](../../experiments/disjoint_slab_information.py) with Python and NumPy.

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

🟢 [Done] Replaced the discrete transverse torus by direct integration over the transverse lattice Brillouin zone. Controlled the quadrature separately from the remaining periodic normal direction. Run [transverse_slab_integral.py](../../experiments/transverse_slab_integral.py) with Python and NumPy.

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

🟢 [Done] Replaced the normal periodic covariance by a direct Fourier integral, removing the periodic image from the disjoint-slab observable. Run [infinite_slab_information.py](../../experiments/infinite_slab_information.py) with Python and NumPy. The separate cutoff check uses the --refine-cutoff option.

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

🟢 [Done] Derived the continuum branch-point scale, located its counterpart for the actual lattice stencil, and compared the resulting information-decay prediction with larger separations. Run [slab_decay_scale.py](../../experiments/slab_decay_scale.py) with Python and NumPy.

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

🟢 [Done] Evaluated the quadratic information directly, separated the independent tensor sectors, and tested distances up to $36$ at two lattice spacings. Run [gaussian_information_response.py](../../experiments/gaussian_information_response.py) with Python and NumPy.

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

🔴 [Later] Use a Gaussian transverse profile as an independent Rényi-2 control. For one squared singular value of the normalized cross-covariance, $\rho(k_\perp)=\rho_0 e^{-\gamma |k_\perp|^2}$, integrate $-\log(1-\rho)/2$ over two transverse momenta to obtain $\operatorname{Li}_2(\rho_0)/(8\pi\gamma)$. Compare this expression with direct log-determinant quadrature, then measure the departure from the Gaussian profile for the clock-coupled and uncoupled sectors. Compare the Rényi-2 decay rate with the existing von Neumann benchmark using each observable's own normalization. [NIST DLMF, dilogarithms](https://dlmf.nist.gov/25.12)
