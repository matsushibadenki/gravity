# Curvature, moving collars and entropy response

[Roadmap index](../../roadmap.md)

### Curvature compensation across static wavelengths

🟢 [Done] Derived the curvature term that cancels the leading long-wavelength residual, and determined the obstruction to exact matching with a finite local curvature expansion. Reproduce the coefficient checks with [curvature_compensation.py](../../experiments/curvature_compensation.py).

Keep the matched normalization $4\eta_0G_0=1$. On the specified static slice let $\mathcal R_{ij}$ be the trace-free linearized spatial Ricci tensor. A boundary term proportional to $n^i n^j\mathcal R_{ij}$ is well defined at first order on the tracked sphere. The background curvature is zero, so the first-order integrand may be evaluated on the reference sphere. The massive-shell equation is $(M^2-v^2\nabla^2)b_{ij}=-g\mathcal R_{ij}$. Hence for a single source wave number the remaining entropy, after the matter-area cancellation, is

$$
\delta S_b=-\frac{\beta g}{M^2+v^2 k^2}\, I_{\mathcal R},
\qquad
I_{\mathcal R}=\int_{\partial B_r}n^i n^j\mathcal R_{ij}\,dA_0.
$$

For the cosine density mode, $I_{\mathcal R}$ is of order $k^2\rho_k r^4$ at fixed $k$ and small $kr$. Add a candidate geometric entropy term $\alpha I_{\mathcal R}$. A unique constant $\alpha=\beta g/M^2$ cancels the leading long-wavelength coefficient when $\beta g\ne0$. The remaining response is

$$
\delta S_{\rm gen}|_V
=\frac{\beta g\,v^2 k^2}{M^2(M^2+v^2 k^2)}\,I_{\mathcal R}.
$$

It is of order $k^4\rho_k r^4$ at long wavelength. It remains at order $r^4$ if the small-ball limit is taken at fixed nonzero $k$. A second geometric term proportional to the spatial Laplacian of $\mathcal R_{ij}$ can remove the next power of $k^2$. These are distinct derivative and small-ball expansions.

Within the static metric-only class of boundary terms obtained by applying a finite polynomial $P(-\nabla^2)$ to this trace-free Ricci tensor before contraction with the normal, exact matching on a continuum of wave numbers requires $(M^2+v^2 k^2)P(k^2)=\beta g$. For $v\ne0$ and $\beta g\ne0$ no finite polynomial satisfies this identity. Exact cancellation in this channel instead has kernel $\beta g(M^2-v^2\nabla^2)^{-1}$, with the same spatial boundary conditions as the massive field. This static metric response can be represented using a local expression while retaining the massive field explicitly. It corresponds on shell to a contribution $-\beta\int n^i n^j b_{ij}\,dA_0$. The calculation specifies the required contribution but gives no microscopic reason for its coefficient. It does not classify all independent boundary invariants or all possible microscopic entropy functionals.

### Wald curvature test for two action completions

🟢 [Done] Computed the binormal curvature response of two covariant interactions. The one that preserves the previous static response gives zero explicit Wald correction. The one with a nonzero correction changes the static equations. Reproduce the contractions with [wald_shell_response.py](../../experiments/wald_shell_response.py).

Introduce a scalar clock with timelike gradient and unit slice normal $u$. Take $b^{\mu\nu}$ to be spatial and trace free. The intrinsic interaction is $-g b^{ij} R^{(3)}_{ij}$ in the action, with the intrinsic Ricci tensor of the clock slice. It reproduces the static energy mixing $+g b^{ij}R^{(1)}_{ij}[h]$ of the comparison model.

In an orthonormal frame with $u=e_0$ and outward normal $n=e_1$, vary $t=R_{0101}$ and its symmetry-related components while keeping the other independent components and fields fixed. The explicit Wald density of a curvature-dependent Lagrangian scalar is $-2\pi\,\partial\mathcal L/\partial t$ in these conventions. The Einstein term gives $4\pi A_E=1/(4G_0)$ because $\partial R/\partial t=-2$. The intrinsic Ricci interaction gives zero: its Gauss expression projects the Riemann tensor entirely into the slice, and its extrinsic-curvature terms contribute nothing to this explicit curvature derivative. This interaction therefore supplies no term $-\beta b_{nn}$ through the tested curvature derivative. [Wald, Noether-charge entropy](https://arxiv.org/abs/gr-qc/9307038)

Replacing the interaction by $-g b^{\mu\nu}R_{\mu\nu}$ with the spacetime Ricci tensor produces a nonzero result. The curvature variation gives $\partial R_{00}/\partial t=1$ and $\partial R_{11}/\partial t=-1$. Since $b$ is spatial, the Wald density becomes $-2\pi g b_{nn}$. Its coefficient equals the previously required $-\beta$ precisely if $\beta=2\pi g$. Neither covariance nor the area matching fixes this equality.

The replacement also changes the static shell source because $R^{(1)}_{ij}=R^{(3,1)}_{ij}-\partial_i\partial_j\Phi$. The shell now responds to the trace-free Hessian of $\Psi-\Phi$ instead of that of $\Psi$. The lapse dependence adds a term proportional to $\partial_i\partial_j b^{ij}$ to the Hamiltonian constraint. The previous CFT matter-area cancellation used the original constraint and cannot be carried over. In the two-operator interpolation between intrinsic and spacetime Ricci, retaining the original off-shell static interaction for arbitrary $\Phi,\Psi,b$ requires the coefficient of the spacetime term to vanish. Its explicit Wald correction then vanishes as well.

This calculation isolates the explicit curvature derivative. A preferred clock need not be regular and invariant at a bifurcation surface, and a fixed-volume ball is not such a horizon. Clock, boundary, replica, and generalized-volume contributions are outside this test. [Bueno et al., generalized volume in causal-diamond equilibrium](https://arxiv.org/abs/1612.04374)

### Static equilibrium with spacetime Ricci mixing

🟢 [Done] Recomputed the static equations and the fixed-volume CFT entropy balance with the same spacetime-Ricci interaction. The explicit Wald contribution cancels the change in the matter-area balance produced by that interaction. An independent shell entropy remains. Run [spacetime_ricci_balance.py](../../experiments/spacetime_ricci_balance.py) to check the field equations and the sphere integrals.

Use the static scalar sector on the clock slice with $g_{00}=-1-2\Phi$, $h_{ij}=-2\Psi\delta_{ij}$, and the action interaction $-g b^{ij}R_{ij}^{(1)}$. The shell is spatial and traceless, has static stiffness $M^2-v^2\nabla^2$, and vanishes on the reference background. Let $A_E=1/(16\pi G_0)$ and denote the spatial stress trace by $P=\delta\langle T^i{}_i\rangle$. Varying lapse and spatial trace, respectively, gives

$$
4A_E\nabla^2\Psi+g\,\partial_i\partial_j b^{ij}=\rho,\qquad
4A_E\nabla^2(\Phi-\Psi)-g\,\partial_i\partial_j b^{ij}=P.
$$

The first equation contains the lapse term missing from the intrinsic-Ricci comparison. Their sum gives $4A_E\nabla^2\Phi=\rho+P$. For the static Weyl state in the previous test, the stress tensor is traceless at this order, so $P_k=\rho_k$. The coefficient of $\rho+P$ is the usual Einstein coefficient. Inferring a force coupling from $\rho$ alone for this relativistic source would introduce a factor of two from its pressure. A pressureless external perturbation has $P=0$, $\Phi=\Psi$, and no induced shell in this sector.

For the cosine scalar mode, write $b_{ij}=b_k(\hat z_i\hat z_j-\delta_{ij}/3)\cos(kz)$, $D=M^2+v^2k^2$, and $\sigma_k=\Phi_k-\Psi_k$. The static shell equation and the trace equation give

$$
b_k=-\frac{g k^2\sigma_k}{D},\qquad
\sigma_k=-\frac{P_k}{4A_E k^2+2g^2 k^4/(3D)}.
$$

Fix the physical volume of the ball in the matter metric $g_{\mu\nu}$. Use the same vacuum-subtracted CFT state contribution and the same boundary tracking as before. With $w=(r^2-|x|^2)/(2r)$ and $I_b=\int_{\partial B_r} n_i n_j b^{ij}dA_0$, integration by parts gives

$$
\int_{B_r} w\,\partial_i\partial_j b^{ij}dV_0=I_b.
$$

Here $w=0$ and $\partial_n w=-1$ on the sphere, and the bulk Hessian of $w$ is pure trace, so its contraction with $b$ vanishes. Applying the modified lapse constraint to the modular response yields the exact first-order identity

$$
\delta S_{\rm matter}=-4\pi A_E\,\delta A|_V+2\pi g I_b.
$$

The explicit Wald entropy from this same action is $-2\pi g I_b$. In the comparison functional with area coefficient $\eta_0$, matter entropy, explicit Wald entropy, and independent shell contribution $\beta I_b$, the balance is therefore

$$
\delta S_{\rm gen}|_V=(\eta_0-4\pi A_E)\,\delta A|_V+\beta I_b.
$$

The cancellation holds before the small-ball expansion and for any smooth $b$ in this static scalar calculation. Choosing $\beta=2\pi g$ does not remove the full residual when the equations of motion and Wald entropy are changed together. At $\eta_0=4\pi A_E$, nonzero $\beta g P_k k^2$ gives a remaining small-ball term $-(8\pi/45)\beta b_k k^2r^4+O(r^6)$. The numerical experiment checks the scalar equations exactly and integrates the entropy terms at three wave numbers.

A separate check follows from the linear metric shift $h^{E}_{ij}=h_{ij}+(g/A_E)b_{ij}$. The first variation of the Einstein action generates $-g b^{ij}R_{ij}^{(1)}$ with this shift, up to boundary terms and terms quadratic in $b$ needed in the transformed shell action. The volume shift vanishes at first order by tracelessness. The area shift is $-(g/2A_E)I_b$, so the Einstein area density evaluated on the shifted metric gives precisely the explicit Wald correction. This check does not change the metric to which the matter CFT is coupled.

The result applies to the stipulated linear static sector and entropy functional. It does not calculate possible additional clock, boundary, or regulator contributions on the sphere, and $\beta$ is still independent of the action coefficients.

### Microscopic entropy of a linearly driven Gaussian shell

🟢 [Done] Quantized the massive sector with a spatial oscillator regulator and evaluated its independent state entropy. For a positive quadratic Hamiltonian with a linear static drive, its boundary entropy has no source-dependent contribution. Separately checked that the classical curvature term survives shell elimination once. Run [gaussian_shell_entropy.py](../../experiments/gaussian_shell_entropy.py).

Use independent spatially local canonical variables for the massive shell on a fixed clock slice. At fixed background metric and cut, regulate the theory as a tensor product of oscillator Hilbert spaces. On this regulated space the stable Hamiltonian is

$$
H[J]=\tfrac12 p^{\mathsf T}p+\tfrac12 b^{\mathsf T}K b+J^{\mathsf T}b,
\qquad K>0.
$$

The static force represents the curvature source, and the mean is $\bar b=-K^{-1}J$. Completing the square, the ground state is $|\Omega_J\rangle=D(\bar b)|\Omega_0\rangle$, with $D(\bar b)=\exp(-i\bar b^{\mathsf T}p)$. Since the generator is a sum of local momenta on disjoint oscillator sites, $D=D_B\otimes D_{\bar B}$ for every regulated region $B$. This factorization holds even when the stiffness couples across the cut and $K^{-1}J$ has support on both sides. Partial trace then gives

$$
\rho_B(J)=D_B\rho_B(0)D_B^\dagger,\qquad S_B(J)=S_B(0).
$$

The equality holds at finite regulator and to all orders in the linear force for a fixed stiffness and cut. Consequently the coefficient of an independent state-entropy term $\beta\int_{\partial B}n_i n_j\bar b^{ij}dA$ is zero in this microscopic realization of the shell sector. The same source-only result holds if the background or cut is varied in both the forced and unforced comparisons using the same geometry and stiffness at each step. It leaves the vacuum entropy variation due to changing the geometry, stiffness, or cut undetermined. [Katsinis et al., entanglement in harmonic coherent states](https://arxiv.org/abs/2206.05781)

The two-site verification has nonzero vacuum entanglement because the symmetric and antisymmetric normal modes have different stiffnesses. It checks that the entropy is constant for three different means. Varying a stiffness at zero mean gives a nonzero entropy derivative in the same regulator. Thus a covariance-changing response can carry independent entropy that cannot be inferred from the mean alone. The earlier bond-qubit perturbation changes Schmidt coefficients and is outside the displacement calculation. Imposing a gravitational constraint that changes the regional algebra is also outside this proof.

For the action comparison, eliminate the shell at its classical stationary point, keeping the metric and any prescribed linear source as independent variables before variation. In a presentation where the shell operator is $K$ and its linear source is $J$, the saddle action contains the quadratic response in $J$ obtained by completing the square. The chain rule at the saddle gives $\partial_t S_{\rm eff}=(\partial_t S)|_{\bar b}$ for an independent variation of the normal-plane curvature $t$, since the shell equation removes the term proportional to $\partial_t\bar b$. Applied to the explicit spacetime-Ricci vertex of the preceding section, this reproduces the same $-2\pi g\bar b_{nn}$ curvature contribution, with $\bar b$ now expressed using its Green function. This is a check on that vertex, not a local Wald formula for a nonlocal action. It also follows from the preceding linear metric shift. Adding both versions of the vertex contribution would count it twice. The Gaussian fluctuation determinant and changes in the vacuum entropy with geometry require their own calculation.

With $\beta=0$ for the source-dependent shell entropy in this regulator and $\eta_0=4\pi A_E$, the previously calculated matter, area, and explicit curvature terms cancel at first order in the static comparison. This does not derive $\eta_0=4\pi A_E$ from the same microscopic vacuum. Nor does it settle the geometry-dependent contribution or the definition of regions in the coupled constrained system.

### One-loop vacuum entropy and Newton coupling in the same regulator

🟢 [Done] Matched the leading vacuum area term and the Einstein-action renormalization for a massive Gaussian scalar in four dimensions. This is a regulator benchmark for the shell calculation. Reproduce the coefficient and quadrature checks with [heat_kernel_matching.py](../../experiments/heat_kernel_matching.py).

Use a real scalar with Euclidean operator $\mathcal D=-\nabla^2+M^2+\xi R$ and the same proper-time lower bound $\epsilon^2$ in the smooth determinant and replica calculations. Define

$$
I(M,\epsilon)=\int_{\epsilon^2}^{\infty}\frac{ds}{s^2}e^{-M^2s}.
$$

On a smooth background the heat trace has the linear curvature coefficient $(1/6-\xi)sR$ multiplying $(4\pi s)^{-2}$ and the mass factor. In the one-loop effective action $W=-\frac12\int ds\,\operatorname{Tr}(e^{-s\mathcal D})/s$, this gives
$-\frac{1/6-\xi}{32\pi^2}I\int\sqrt g\,R$. The Einstein action in Euclidean signature is $-(16\pi G)^{-1}\int\sqrt g\,R$ in these conventions. Therefore,

$$
\Delta(1/G)=\frac{1-6\xi}{12\pi}I(M,\epsilon).
$$

For minimal coupling, use the planar replica cone of opening angle $2\pi n$ times the flat surface. The portion of the heat trace beyond $n$ copies of the smooth trace is $(n^{-1}-n)A e^{-M^2s}/(48\pi s)$. Applying $(n\partial_n-1)W_n$ at $n=1$ gives

$$
S_{\rm plane}=\frac{A}{48\pi}I(M,\epsilon)
=\frac{A}{4}\Delta(1/G)\quad(\xi=0).
$$

The area term is local, so its variation for a tracked smooth surface at fixed proper cutoff and mass is $I\,\delta A/(48\pi)$. A locally planar short-distance expansion suffices for this term. Curvature-dependent logarithms and finite entropy terms on a ball are separate. In the generalized entropy one may use the bare Einstein area coefficient and include the scalar contribution explicitly, or absorb this same area term into the renormalized coefficient. The equality also holds for any common finite proper-time band, by linearity in $I$. [Solodukhin, conical heat kernel and entropy renormalization](https://arxiv.org/abs/1104.3712)

Nonminimal coupling is a diagnostic for the regional prescription. The flat-space canonical plane entropy is unchanged because $R=0$ in the unreplicated Hamiltonian. A regulated geometric cone that includes the curvature at its tip instead adds
$S_{\rm contact}=-2\pi\xi A\langle\phi^2\rangle_\epsilon$, where the flat coincident function is $\langle\phi^2\rangle_\epsilon=I/(16\pi^2)$. With that addition, $S_{\rm plane}+S_{\rm contact}=A\Delta(1/G)/4$ also for $\xi\ne0$. For example, at $\xi=1/6$ the smooth Einstein coefficient has zero shift in this regulator even though the canonical plane entropy is positive. The contact term is part of the gravitational replica response; it is not a change of the flat reduced density matrix. [Solodukhin, nonminimal one-loop renormalization](https://arxiv.org/abs/hep-th/9504022)

The shell in the earlier model is a spatial traceless tensor with a preferred clock, not a minimally coupled covariant scalar. This benchmark does not justify multiplying the scalar result by five. It also does not fix the finite Einstein coefficient or predict $G_0$. Its operational consequence is that the shell comparison must use the same quadratic operator and regularization on smooth and replicated geometries, with any contact terms included once.

### Clock regularity and the planar tensor replica

🟢 [Done] Identified an obstruction to smoothing the replicated clock in the normal plane. Computed the flat canonical Rényi trace and the smooth ultrastatic curvature coefficient for a specified spatial tensor operator. Run [clock_replica.py](../../experiments/clock_replica.py) for the winding and normalization checks.

On the flat slice take a real unconstrained spatial symmetric traceless tensor with five components. For an ultrastatic Euclidean metric $d\tau^2+h_{ij}dx^idx^j$ and clock $T=\tau$, use the positive quadratic operator
$\mathcal D_b=-\partial_\tau^2+v^2\nabla_h^*\nabla_h+M^2$ on the spatial symmetric traceless bundle. Here $\nabla_h^*\nabla_h$ is the nonnegative Bochner Laplacian and $v>0$. There is no curvature endomorphism in this comparison. The regional algebra on the flat slice is the tensor product of the five oscillator components at each regulated site. This specifies the massive shell sector, with no gravitational constraint or fluctuating clock included in its regional algebra.

For the canonical replica trace, cyclically glue the flat components across the cut in their original Cartesian frame. With $x'=x/v$ this is five scalar Gaussian planar replicas. The physical surface has area $A$ and the rescaled surface area is $A/v^2$. Using the same operator proper-time bound $\epsilon^2$ as in the smooth determinant, the area coefficient is

$$
\frac{S_{\rm can}}{A}=\frac{5}{48\pi v^2}\,I(M,\epsilon).
$$

This canonical gluing computes the specified regional trace without constructing a smooth geometric replica of the clock. The smooth ultrastatic heat trace has volume prefactor $v^{-3}(4\pi s)^{-2}$ and curvature term $5s v^2R[h]/6$ inside that prefactor. The one-loop curvature term in the Euclidean action is

$$
W_R=-\frac{5I(M,\epsilon)}{192\pi^2 v}\int d\tau\,d^3x\,\sqrt h\,R[h].
$$

An ultrastatic calculation only fixes the displayed combination: the spacetime and spatial Ricci scalars agree there. Treating this coefficient as an Einstein coefficient of the original metric would yield an area density $5I/(48\pi v)$, which differs from the canonical density when $v\ne1$. This comparison does not identify a Newton coupling. Both factors are consistent with the effective metric $d\tau^2+v^{-2}h_{ij}dx^idx^j$ on this background: its integrated curvature is $v^{-1}$ times the displayed integral and its area is $A/v^2$. The comparison at $v=1$ alone cannot distinguish geometric completions.

To test the missing geometric replica, use a transverse cap disk with smooth polar angle $\theta$ of period $2\pi$. On its outer circle the angular coordinate of the copied plane is $n\theta$ for integer replica index $n$. Take the pullback of the same flat Euclidean Cartesian clock direction on every sheet, and require the clock to stay in the normal two-plane. Relative to a Cartesian frame on the cap, the polar basis rotates by $\theta$ while the copied clock components in that basis have angle $\pi/2-n\theta$. The clock winding is $1-n$. A continuous nowhere-zero planar vector on a disk restricts to a degree-zero boundary map into the circle. Hence this clock cannot extend smoothly with nonzero norm for $n>1$ under the stated boundary condition.

A second proof for an invariant clock scalar is local. At the fixed surface, the replica group rotates the normal plane by $2\pi/n$. Invariance forces the normal components of $dT$ to vanish there. If the clock also preserves translations along the planar surface, its tangential derivatives vanish too. The projector built from $u=dT/|dT|$ is then undefined at the tip. This proof assumes a real Euclidean clock and the stated replica and tangential symmetries. A clock that tilts along the surface and breaks that symmetry, or an extension whose norm may vanish, is outside the obstruction and needs its own operator and measure. [Lewkowycz and Maldacena, smooth replica covers](https://arxiv.org/abs/1304.4926)

### Tensor vacuum determinant on non-ultrastatic backgrounds

🟢 [Done] Specified a minimal smooth completion of the Gaussian tensor operator and extracted independent spatial-curvature and kinetic coefficients. Compared them with the canonical planar entropy from the same proper-time band and the same physical metric. Run [tensor_gravity_matching.py](../../experiments/tensor_gravity_matching.py).

Fix a smooth reference foliation and use a positive constant shell speed $v$ in units where the matter limiting speed is one. The physical Lorentzian metric has lapse $N$, shift $N^i$, and spatial metric $h_{ij}$. Choose the shell effective metric $\widetilde g$ with the same lapse and shift and spatial metric $\widetilde h_{ij}=v^{-2}h_{ij}$. On the Euclidean continuation use a metric-compatible connection on the rank-five spatial traceless tensor bundle and a pure Bochner Laplacian of $\widetilde g$, with mass $M$ and no curvature endomorphism. This is an explicit extension of the ultrastatic operator. The foliation is a prescribed background in this calculation, and other choices of endomorphism or clock couplings can change the result.

The smooth heat trace at linear curvature contains $5\widetilde R/6$. The connection curvature first affects higher heat coefficients in this minimal operator. The positive coefficient multiplying the induced Lorentzian Einstein term of $\widetilde g$ is therefore

$$
C=\frac{5}{192\pi^2}\int_{\epsilon^2}^{\infty}\frac{ds}{s^2}e^{-M^2s}.
$$

The same comparison can be made on a finite proper-time band. The zeroth-derivative term is assumed subtracted by matching the flat background. [Vassilevich, smooth Laplace-type heat coefficients](https://arxiv.org/abs/hep-th/0306138)

The spatial scalar curvature rescales as $\widetilde R^{(3)}=v^2R^{(3)}$, and $\sqrt{\widetilde h}=v^{-3}\sqrt h$. With $v$ constant, the mixed extrinsic curvature $\widetilde K^i{}_j$ equals $K^i{}_j$ because the lapse and shift are unchanged. Dropping the usual bulk total divergence in the ADM decomposition yields

$$
\Gamma_{\rm ind}^{(2)}
=C\int dt\,d^3x\,N\sqrt h\left[
v^{-1}R^{(3)}+v^{-3}(K_{ij}K^{ij}-K^2)\right].
$$

A curved ultrastatic background isolates the first coefficient. A spatially flat time-dependent background can isolate the second. This resolves the ambiguity in the earlier ultrastatic comparison for this chosen completion. [Arnowitt, Deser, and Misner, canonical Einstein action](https://arxiv.org/abs/gr-qc/0405109)

Add a bare two-derivative Einstein term for the matter metric with positive coefficient $A_0$. In the sector with a flat reference, no additional clock terms, and minimal matter coupling to that metric, define

$$
A_R=A_0+C/v,\qquad A_K=A_0+C/v^3,\qquad
\frac{\eta_{\rm can}}{4\pi}=A_0+C/v^2.
$$

The third expression combines the bare Einstein entropy with the canonical planar shell entropy evaluated using the physical area. In the static lapse equation, $K_{ij}=0$, so the linear spatial curvature response to a prescribed nonrelativistic source defines $G_{\rm static}=1/(16\pi A_R)$. The TT kinetic and gradient terms give $c_T^2=A_R/A_K$ relative to matter, and the entropy normalization predicts $4\eta_{\rm can}G_{\rm static}=(A_0+C/v^2)/(A_0+C/v)$. For $C>0$, both quantities equal one only at $v=1$ in this minimal completion. The pure induced limit gives $c_T=v$, as expected from the effective metric. The canonical area discrepancy is fixed in sign by $C(v^{-2}-v^{-1})$. If the only geometric entropy term kept is the area term, an additional area density $4\pi C(v^{-1}-v^{-2})$ would be required to match the static coefficient. The calculation does not derive such a term.

This is a smooth determinant and canonical planar comparison, with the same shell operator on the flat slice. It does not use a smooth clock replica at the cone tip or calculate all curvature-dependent entropy terms on a ball. No finite Einstein coefficient is predicted, and no counterterm is set by the static response. For $v\ne1$ it identifies two necessary mismatches in the specified minimal completion, before a full entropy-response gate is attempted. At $v=1$ the leading coefficients agree in this calculation, while the nonuniform ball, replica prescription in curved geometry, and constraint closure of a dynamical clock remain open.

### Curvature-squared benchmark for the luminal tensor completion

🟢 [Done] Isolated the curvature-squared response fixed by the rank part of the smooth tensor heat coefficient. Evaluated its spherical entropy at fixed physical volume and tested the generalized-volume cancellation in the corresponding local $f(R)$ theory. Run [curvature_squared_ball.py](../../experiments/curvature_squared_ball.py).

Set $v=1$ in the smooth minimal Bochner completion. In four dimensions the connection-independent part of the next heat coefficient, per component and up to a total derivative, is

$$
\frac{1}{180}(R_{\mu\nu\rho\sigma}^2-R_{\mu\nu}^2)+\frac{1}{72}R^2
=\frac{1}{120}C_{\mu\nu\rho\sigma}^2-\frac{1}{360}E_4+\frac{1}{72}R^2 ,
$$

where $C_{\mu\nu\rho\sigma}$ is the Weyl tensor and $E_4$ is the Euler density. The full bundle coefficient also includes $\operatorname{tr}(\Omega_{\mu\nu}\Omega^{\mu\nu})/12$ for the projected connection curvature $\Omega_{\mu\nu}$. Isolate the $R^2$ term of the rank contribution. For a shared proper-time band $s\in[s_1,s_2]$ its Lorentzian coefficient is

$$
B_R=\frac{5}{2304\pi^2}\int_{s_1}^{s_2}\frac{ds}{s}\,e^{-M^2s}.
$$

This is an induced local coefficient in the band. It is not the finite renormalized $R^2$ coupling of an unspecified microscopic theory. For a local short-distance entropy comparison the band satisfies $\sqrt{s_2}\ll r$ and the curvature varies slowly on this scale. A small-ball extrapolation at fixed band cannot extend through $r\sim\sqrt{s_2}$. [Vassilevich, smooth heat-kernel coefficients](https://arxiv.org/abs/hep-th/0306138)

Use first an ultrastatic reference perturbed by constant spatial sectional curvature $\mathcal K$. The full scalar curvature is $6\mathcal K$, the spacetime Weyl tensor vanishes, and the geodesic sphere in its spatial slice is umbilic. For the metric-curvature part of the usual squashed-cone geometric entropy, the Weyl surface term therefore vanishes and the Euler term has zero first change at fixed sphere topology. The $R^2$ interaction gives $8\pi B_R\int_{\partial B_r}R\,dA$. At fixed physical volume its first change is $8\pi B_RA_0\,\delta R$, where $A_0=4\pi r^2$, so it is proportional to $r^2\delta R$. The area shift is $\delta A|_V=-4\pi r^4\delta\mathcal K/5$. Hence the metric $R^2$ contribution by itself is of lower order in ball radius than the Einstein area response. This statement concerns the indicated geometric entropy term and does not identify the full canonical entropy of the clock-tensor replica. [Fursaev, Patrushev, and Solodukhin, quadratic invariants on squashed cones](https://arxiv.org/abs/1306.4000)

For a controlled comparison take the local action $A_E R+B_R R^2$ and a flat reference, with $A_E$ the matched Einstein coefficient. Its independently defined $f(R)$ generalized volume is $W=V+(3B_R/A_E)\int_B R\,dV$ to first order. At fixed $W$, the volume displacement changes the Einstein area entropy by $-(24\pi B_R/r)\int_B\delta R\,dV_0$. This removes the constant-curvature entropy term exactly and leaves

$$
8\pi B_R\left(\int_{\partial B_r}\delta R\,dA_0
-\frac3r\int_{B_r}\delta R\,dV_0\right)
=\frac{32\pi^2B_R}{15}r^4\Delta\delta R(0)+O(r^6)
$$

for a smooth profile. This is a change of the fixed geometric quantity in a specified higher-derivative model, not a correction obtained by fitting the original area test. [Bueno et al., generalized volume for $f(R)$, Appendix B](https://arxiv.org/abs/1612.04374)

For the isolated static scalar sector of this $f(R)$ comparison, the linear lapse equation is $2A_E\delta G_{00}-4B_R\Delta\delta R=\delta\langle T_{00}\rangle$. The same CFT modular weight $w=(r^2-|x|^2)/(2r)$ takes the $B_R$ part of the source to minus the displayed surface-minus-volume term, by integration by parts. Thus the curvature correction and its matter modular response cancel at fixed $W$ in this static comparison, including nonconstant $\delta R$. The numerical check uses a cosine curvature profile, tests the constant part separately, and reproduces the $r^4$ term at four radii.

The projected-connection test below supplies a canonical comparison on the same regulated cut. Testing the complete tensor determinant still requires the remaining base-metric response and a regional prescription for a dynamical clock.

### Projected connection entropy on the two ball prescriptions

🟢 [Done] Computed the smooth projected-connection coefficient and the first variation of its canonical replica contribution with the same proper-time band. Checked both fixed physical volume and the previously specified $f(R)$ generalized volume. Run [projected_connection_entropy.py](../../experiments/projected_connection_entropy.py) and [curvature_squared_ball.py](../../experiments/curvature_squared_ball.py).

Use the luminal minimal Bochner operator and compare it with the same base metric, cut, and regulator but a trivial connection on five internal components. The reference is a flat slice with a constant clock, trivial internal frame, and cyclic gluing by the identity on the fiber. The connection on an ultrastatic curved background is the spatial Levi-Civita connection acting on symmetric traceless tensors. For an orthonormal spatial rotation generator $J$ of unit angle, the generator $J_{(2)}$ on the five tensor components has weights $-2,-1,0,1,2$, and $\operatorname{tr}J_{(2)}^2=-10=5\operatorname{tr}J^2$. Rotational invariance fixes the trace of the product for arbitrary spatial generators. In particular, on an ultrastatic slice,

$$
\operatorname{tr}(\Omega_{\mu\nu}\Omega^{\mu\nu})
=-5\,R^{(3)}_{ijkl}R^{(3)ijkl}.
$$

The smooth one-loop coefficient of this spatial Riemann-square term in the Lorentzian effective action is $-5J/(384\pi^2)$, where $J=\int_{s_1}^{s_2}e^{-M^2s}\,ds/s$. This follows from the bundle heat coefficient $\operatorname{tr}\Omega^2/12$ in the same band as the preceding rank calculation. The term can affect the spatial field equations even though its contribution to the static linear lapse equation about flat space vanishes. On static slices with zero shift the spatial connection curvature is independent of the lapse, and the lapse multiplies an expression already quadratic in the perturbation. [Vassilevich, Laplace-type heat coefficients](https://arxiv.org/abs/hep-th/0306138)

For the canonical replica use the pulled-back spatial connection on every sheet and no separate rotation at the seam. At the flat reference the replicated operator is $D_{n,0}=D^{\rm scalar}_{n,0}\otimes I_5$. The variation due only to the connection is a sum of scalar differential operators times traceless internal generators. The fiber trace of each such term vanishes, so the first variation of the heat trace at each proper time is

$$
\delta_\Omega\operatorname{Tr}e^{-sD_n}
=-s\,\operatorname{Tr}\!\left(e^{-sD_{n,0}}\delta_\Omega D_n\right)=0.
$$

This holds before the proper-time integral, on each regulated replica, for an arbitrary cut and a smooth metric perturbation about the flat trivial connection. It can also be obtained directly for the von Neumann entropy: the reference state and the component-blind regional algebra are invariant under simultaneous constant internal rotations. The only first-order entropy functional of the connection perturbation is its group average, and the average of each rotation generator is zero. This check does not require analytic continuation of the integer identities alone. Variations of the base metric and displacement of the cut enter both comparison operators equally at first order; the response isolated here is their difference. A finite Gaussian replica graph verifies the linear cancellation for one through four sheets and exhibits a nonzero change at quadratic order.

For the same static sector the explicit geometric Wald test also gives zero for the projected-connection term. Its curvature derivative is fully spatial when the clock and its projections are held fixed, so contraction with the normal-plane binormal vanishes. Likewise its explicit contraction with $u_a u_d h_{bc}$ in the metric curvature generalized-volume formula vanishes. These are checks of the spatial operator, not a derivation of a full generalized volume for a dynamical clock. A geometric cap that rotates the fiber already on the flat replicas, or that changes the regional algebra, is a different prescription and is not covered by the canonical trace argument. [Wald, curvature entropy](https://arxiv.org/abs/gr-qc/9307038) · [Bueno et al., generalized volume](https://arxiv.org/abs/1612.04374)

The first-order difference due to the connection is consequently zero through $r^4$ at both fixed $V$ and the independently specified $f(R)$ fixed $W$ of the previous benchmark, because the identity holds cut by cut. For the sum of the isolated $R^2$ term and the projected-connection response, the fixed-volume entropy still has the $8\pi B_R A_0\delta R(0)$ term at $r^2$. With $W$ held fixed it loses that leading term and retains the $r^4\Delta\delta R$ term for a nonuniform profile. The latter cancels the matter modular contribution in the tested static $f(R)$ comparison; the projected connection adds no new term or linear lapse source to that check. Constant curvature gives no such term at fixed $W$. This comparison keeps a finite proper-time band within its local curvature regime.

🟠 [Next] Match any tip prescription beyond identity gluing on nonuniform curved backgrounds. The following section tests the Weyl term in the static metric-sector comparison. A covariant generalized volume for the complete clock theory and the full tensor entropy filter remain open.

### Weyl entropy and the nonuniform static ball balance

🟢 [Done] Computed the Weyl-squared entropy from the same finite proper-time band as the scalar curvature term. Tested the geometric and CFT modular terms against the lapse constraint on nonuniform balls. Run [weyl_ball_balance.py](../../experiments/weyl_ball_balance.py).

Keep the luminal minimal Bochner operator. For the rank part of the smooth heat coefficient, the $C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}$ term in the Lorentzian action has coefficient

$$
B_C=\frac{5}{3840\pi^2}\int_{s_1}^{s_2}\frac{ds}{s}\,e^{-M^2s}.
$$

The same band and scale separation $\sqrt{s_2}\ll r$ apply on the ball. Use the local comparison action $A_E R+B_R R^2+B_C C^2$ and keep the Euler term as a separate topological entropy constant for spheres, with its topological completion. The generalized volume below is the one for the displayed dynamical action. The previous identity-glued connection test gives no additional linear entropy term. This calculation isolates the metric-curvature sector and does not define an alternative clock-cap or tip prescription. [Vassilevich, heat coefficients](https://arxiv.org/abs/hep-th/0306138)

Let $E_{ij}=\delta C_{0i0j}$ in the orthonormal rest frame of the reference ball. It is symmetric and traceless. The metric squashed-cone entropy contains an extrinsic term quadratic in the trace-free extrinsic curvatures. Both trace-free parts vanish on a round sphere in the flat reference, so that term has no first variation even when the perturbed sphere is not umbilic. The first-order Weyl contribution is therefore the binormal curvature term

$$
\delta S_C=-16\pi B_C\int_{\partial B_r} n^i n^j E_{ij}\,dA_0.
$$

The normalization uses the Lorentzian binormal with squared norm $-2$. A spatially constant $E_{ij}$ averages to zero; odd angular terms also vanish. For a smooth nonuniform profile,

$$
\delta S_C=-\frac{64\pi^2B_C}{15}r^4\,\partial_i\partial_jE_{ij}(0)+O(r^6).
$$

The geometric sphere displacement gives no additional Weyl term at first order because the reference Weyl tensor is zero. [Fursaev, Patrushev, and Solodukhin, Weyl term on a squashed cone](https://arxiv.org/abs/1306.4000)

For a static scalar perturbation with $g_{00}=-1-2\Phi$ and $h_{ij}=-2\Psi\delta_{ij}$, one finds $E_{ij}=\tfrac12\operatorname{ST}(\partial_i\partial_j(\Phi+\Psi))$ and $\delta R=4\nabla^2\Psi-2\nabla^2\Phi$. Here $\operatorname{ST}$ removes the spatial trace. Take $\Psi=\psi_k\cos(kz)$ and $\Phi=2\Psi$. Then $\delta R=0$ and $E_{ij}$ is nonuniform and nonzero. The static linear stress tensor inferred from the covariant metric action is conserved and traceless in this scalar mode; its transverse pressures add to its density and its modulated longitudinal pressure vanishes. The previously constructed rotationally averaged Weyl-fermion density mode has this stress structure and may be normalized to the source amplitude.

Using the same action, the flat-reference linear lapse equation in this sector is

$$
2A_E\delta G_{00}-4B_R\nabla^2\delta R
  +8B_C\,\partial_i\partial_jE_{ij}
=\delta\langle T_{00}\rangle .
$$

For the CFT vacuum modular weight $w=(r^2-|x|^2)/(2r)$, two integrations by parts give
$\int_{B_r}w\,\partial_i\partial_jE_{ij}\,dV_0
=\int_{\partial B_r}n^i n^jE_{ij}\,dA_0$.
The interior term is zero because the Hessian of $w$ is pure trace. The Weyl part of $\delta S_{\rm matter}=2\pi\int w\,\delta\langle T_{00}\rangle$ cancels $\delta S_C$ exactly at this order, before the small-radius expansion. The Weyl term in the generalized volume vanishes since its curvature derivative is trace free and $h_{bc}=g_{bc}+u_bu_c$. Thus the pure-Weyl example has no residual at either fixed physical volume or fixed generalized volume. [Casini, Huerta, and Myers, ball modular flow](https://arxiv.org/abs/1102.0440) · [Bueno et al., generalized volume and linear constraints](https://arxiv.org/abs/1612.04374)

When the scalar-curvature sector is also varied, the constraint-level comparison gives

$$
\left.\delta S_{\rm gen}\right|_V=\frac{24\pi B_R}{r}\int_{B_r}\delta R\,dV_0,\qquad
\left.\delta S_{\rm gen}\right|_W=0,\quad
W=V+\frac{3B_R}{A_E}\int_B R\,dV .
$$

The formulas use the matched Einstein density $4\pi A_E$, the metric entropy of the displayed action, and the state modular response. At fixed $V$ there is generally an $r^2$ term. Even when $\delta R(0)=0$, a nonzero $\Delta\delta R(0)$ leaves $(16\pi^2 B_R/5)r^4\Delta\delta R(0)$ at fixed $V$. This residual is from $R^2$, while the Weyl contribution has already canceled. Holding $W$ removes the scalar term through the Einstein area change. The mixed numerical profile $\delta R=q(\cos(kz)-1)$ is a test of the lapse and entropy identities, not a claim that this scalar mode solves all field equations with a traceless CFT source. The numerical test integrates the surface terms and modular response separately at four radii.

🟠 [Next] The next section extends the linear constraint identity to time-dependent geometry for an aligned clock. A full regulated variational identity still requires the clock regional algebra and its boundary terms.

### Time-dependent metric response and clock energy on the ball

🟢 [Done] Extended the linear constraint comparison to time-dependent metric perturbations on a clock-aligned slice. Identified the missing modular term for a specified classical clock action and checked that the lapse argument depends on observer alignment. Run [clock_aligned_ball.py](../../experiments/clock_aligned_ball.py).

Let the clock scalar be $T=t+\chi$ around the flat reference. Take $u_\mu=-\partial_\mu T/\sqrt{-g^{\alpha\beta}\partial_\alpha T\partial_\beta T}$ and let $P$ project onto its spatial subspace. Extend the shell connection as the projected spacetime Levi-Civita connection on the spatial traceless tensor bundle. The curvature of the projected connection on the spatial vector bundle consists of the spacetime curvature projected on its two internal indices, plus a term quadratic in $\nabla P$. Since $R_{\mu\nu\rho\sigma}$ and $\nabla P$ are zero in the reference, the linear curvature is just the representation of $\delta R_{\mu\nu ij}$ with spatial internal indices in the unperturbed clock frame. A perturbation of the clock projector contributes only at higher order. This derivation uses the chosen projected connection and does not require a static metric.

Through quadratic order in the perturbations the connection-induced action is proportional to $\delta R_{\mu\nu ij}\delta R^{\mu\nu ij}$. It includes time derivatives of the spatial metric and shift, but no linearized lapse field $h_{00}$ appears in $\delta R_{\mu\nu ij}$. Consequently this term makes no contribution to the linear lapse constraint in the clock frame, even when the metric evolves. The same first-order component-trace argument as for the static canonical replica gives zero connection entropy for the clock-aligned cut with a trivial reference fiber frame and identity sewing. The numerical check evaluates all projected curvature components of a lapse perturbation and exhibits a nonzero time-dependent curvature component from a spatial metric perturbation.

On the clock-aligned round reference ball the linear Gauss relation is $\delta G_{uu}=\delta R^{(3)}/2$ because the reference extrinsic curvature is zero. In the metric part of the linear lapse equation the $R^2$ derivative term reduces to a spatial Laplacian and the Weyl term to the spatial double divergence of $\delta C_{uiuj}$. Antisymmetry removes temporal derivatives in the contracted Weyl term. Thus the previous integrations by parts apply at each reference time, with the same flat reference ball modular weight. At fixed $W=V+(3B_R/A_E)\int_B R\,dV$, the geometric entropy variation is

$$
\delta S_{\rm geom}|_W
=-2\pi\int_{B_r}w\,\delta\rho_{\rm total}\,dV_0,\qquad
w=\frac{r^2-|x|^2}{2r},
$$

when the aligned linear lapse constraint holds for the displayed effective metric theory. Here $\delta\rho_{\rm total}$ includes any independent clock stress in that constraint. This identity refers to each reference slice and does not assume time independence of the metric profiles. [Arnowitt, Deser, and Misner, constraint decomposition](https://arxiv.org/abs/gr-qc/0405109) · [Bueno et al., ball variational identity](https://arxiv.org/abs/1612.04374)

As an explicit classical clock convention, use an irrotational dust action
$S_T=\tfrac12\int\sqrt{-g}\,\lambda(X-1)$ with $X=-g^{\mu\nu}\partial_\mu T\partial_\nu T$. Its multiplier fixes $X=1$, and its stress tensor on that constraint is $\lambda\,\partial_\mu T\partial_\nu T$. Around $T=t$, $\lambda=0$, the clock energy variation is $\delta\rho_T=\delta\lambda$. The norm constraint gives $\dot\chi=\Phi$ for $h_{00}=-2\Phi$, and the linear clock equation gives $\partial_t\delta\lambda=0$. The clock can therefore carry a spatially varying density in the linear lapse constraint. This is a classical stress and synchronization prescription, not a quantum clock vacuum or regional algebra. [Husain and Pawlowski, dust time and the gravitational Hamiltonian](https://arxiv.org/abs/1108.1145)

If only the CFT modular response is included, the difference at fixed $W$ is

$$
\delta S_{\rm geom}|_W+\delta S_{\rm CFT}
=-2\pi\int_{B_r} w\,\delta\rho_T\,dV_0
=-\frac{8\pi^2}{15}\delta\rho_T(0)r^4+O(r^6).
$$

This is the response missing from a CFT-only entropy accounting, not a derivation of the dust entropy. A smooth static density Fourier component verifies the coefficient by direct quadrature. It may be treated as the modulated part of a nonnegative density profile if that restriction is imposed on the classical dust. Whether quantum clock entropy or a change in the physical regional prescription supplies the required contribution remains undecided.

The alignment restriction is essential to the lapse argument. In an observer frame tilted relative to the clock, a clock-spatial basis vector can have a nonzero observer-time component. A lapse perturbation of the tilted observer can then enter the projected curvature. The script gives an explicit nonzero component for such a boost. Therefore the aligned cancellation does not establish an observer-independent variational identity for this clock theory.

🟠 [Next] The next section tests the proposed clock-energy response in an independent quantum scalar probe. The coupled clock state and the tilted geometric response still require their own calculation before the full tensor gate can be applied.

### Quantum clock stress versus its modular response

🟢 [Done] Computed an exact clock-state modular response in a regulated quantum reference model and compared it with the local energy variation. Identified why it cannot supply a universal clock term in the ball identity. Run [quantum_clock_modular.py](../../experiments/quantum_clock_modular.py).

The preceding dust action does not select a clock vacuum by itself. Its quadratic clock-sector expansion about $T=t$ and $\lambda=0$ on a prescribed metric is $\int\delta\lambda(\dot\chi-\Phi)\,d^4x$. At fixed flat metric this has symplectic term $\delta\lambda\dot\chi$ and no restoring Hamiltonian. Thus it supplies a conjugate pair and the required stress variation but no distinguished Gaussian clock state or regional modular generator. Coupling it to the metric constraints could change the physical state space; this observation concerns the isolated quadratic clock sector. [Husain and Pawlowski, deparametrization with dust](https://arxiv.org/abs/1108.1145)

To test the proposed modular response independently, use a free minimally coupled real scalar clock $\varphi$ quantized with a spatial oscillator regulator, and remove any homogeneous oscillator zero mode by the infrared prescription. Use a local coherent background with $\partial_t\bar\varphi=q\ne0$ and $\nabla\bar\varphi=0$ on the test slice. Smooth finite-volume or compactly supported initial data can realize that profile on a ball. The scalar is an explicit quantum clock probe, with its normalization set by $q$. Its coherent background carries nonzero stress, so this test holds the geometry fixed and does not identify it with the zero-density flat dust solution. The regional algebra contains the scalar canonical variables on the chosen cut; it does not postselect on scalar field values.

Perturb the initial data by $\delta\langle\varphi\rangle=0$ and $\delta\langle\pi_\varphi\rangle=f(x)$, using a coherent displacement of amplitude $\epsilon$. In the locally homogeneous background the minimally coupled stress responses are $\delta T_{00}=q f$, $\delta T_{ij}=q f\delta_{ij}$, and $\delta T_{0i}=0$ on that slice. They are linear in $\epsilon$, with $\delta$ denoting the coefficient. The displacement is generated by local scalar coordinates and factorizes across the spatial cut. If $\rho_{B,0}$ is the regional coherent reference and $K_{B,0}=-\log\rho_{B,0}$, then

$$
\rho_{B,\epsilon}=D_B(\epsilon f)\rho_{B,0}D_B^\dagger(\epsilon f),
\qquad
S(\rho_{B,\epsilon})=S(\rho_{B,0}),\qquad
\left.\frac{d}{d\epsilon}\langle K_{B,0}\rangle_\epsilon\right|_0=0 .
$$

The reference modular operator is the undisplaced one conjugated by the reference displacement. Its quadratic form uses centered momenta, so its expectation begins at order $\epsilon^2$. In contrast, the physical scalar energy uses uncentered momenta and has a nonzero linear cross term with the clock background. This resolves the difference without invoking entropy from a replica-tip insertion. The exact two-site test uses an entangled Gaussian reference with nonzero regional entropy and checks the distinct orders in $\epsilon$. [Katsinis and Pastras, coherent-state Gaussian modular operators](https://arxiv.org/abs/2206.05781)

In a region with smooth $f$ and $f(0)\ne0$, the energy moment that the aligned ball comparison would require is
$2\pi\int_{B_r}w\,\delta T_{00}\,dV_0=(8\pi^2/15)qf(0)r^4+O(r^6)$.
The independent scalar-state entropy computed here supplies none of it. Substituting the vacuum CFT ball weight for the modular Hamiltonian of this clock reference would give a spurious linear response. This is a counterexample to that substitution, not an application of the flat-dust gravity identity to the stressed scalar background.

For an observer of four-velocity $v^\mu=(\gamma,\gamma\mathbf u)$ the local density variation in the same scalar probe is $\delta T_{\mu\nu}v^\mu v^\nu=(2\gamma^2-1)qf$ at the specified point. A fixed tilted flat slice also admits the free-field displacement test for its own regional canonical algebra. This compares the observer dependence of local stress with the probe's state-entropy variation. It does not compute the gravitational lapse, geometric entropy, or dynamical clock selection of that tilted boundary.

🟠 [Next] The following section tests an aligned physical clock state in a coupled Einstein-scalar background. The higher-derivative and tilted clock tests remain open.

### A coupled quantum clock on an expanding reference slice

🟢 [Done] Solved the linear Einstein and scalar-clock constraints on a backreacting background. Defined a regulated regional algebra of the reduced scalar mode and computed its modular response for a physical momentum perturbation. Run [coupled_clock_ball.py](../../experiments/coupled_clock_ball.py).

Use the two-derivative action $\int\sqrt{-g}[M_{\rm Pl}^2 R/2-(\partial\varphi)^2/2]$, with $M_{\rm Pl}^2=(8\pi G)^{-1}$ and no extra matter. The spatially flat expanding solution has $3M_{\rm Pl}^2H^2=\dot{\bar\varphi}^{\,2}/2$ and $\varepsilon_H=-\dot H/H^2=3$. The monotone scalar is the clock. The slice is defined by its value, and coordinates are fixed in comoving scalar gauge $\delta\varphi=0$ with the scalar spatial shear in $h_{ij}$ set to zero. Use the Einstein generalized volume, which equals the physical volume $W=V$ in this action. This is the leading two-derivative comparison, so the $R^2$ and Weyl generalized-volume terms of earlier sections are outside this calculation.

Write $h_{ij}=a_{\rm FLRW}^2(1+2\zeta)\delta_{ij}$, $N=1+\alpha$, and $N_i=\partial_i\psi$. The linear momentum and Hamiltonian constraints for nonhomogeneous scalar modes give

$$
\alpha=\frac{\dot\zeta}{H},\qquad
\psi=-\frac{\zeta}{H}+\sigma,\qquad
\Delta\sigma=a_{\rm FLRW}^2\varepsilon_H\dot\zeta .
$$

An infrared boundary convention fixes the homogeneous solutions of the elliptic equation. The reduced scalar quadratic action is
$M_{\rm Pl}^2\int a_{\rm FLRW}^3\varepsilon_H
[\dot\zeta^2-a_{\rm FLRW}^{-2}(\nabla\zeta)^2]\,dt\,d^3x$,
with canonical momentum $\pi_\zeta=2M_{\rm Pl}^2a_{\rm FLRW}^3\varepsilon_H\dot\zeta$. Both coefficients are positive on the specified background. The tensor perturbations are held in their reference state. [Maldacena, comoving-gauge constraints and scalar action](https://arxiv.org/abs/astro-ph/0210603)

Select a reference clock reading and a center on a marked integral curve of the clock normals. The physical region is the geodesic ball of fixed physical volume in its uniform-clock slice at that reading. In the regulated linear comparison, use the local canonical algebra of the reduced $\zeta,\pi_\zeta$ variables in the fixed spatial gauge anchored at the center and at the infrared boundary. Choose the Gaussian state of the instantaneous positive reduced Hamiltonian in a Dirichlet box, which removes the zero oscillator without deleting a local canonical variable. This is an initial-state prescription at the chosen clock reading. It does not assume an invariant vacuum throughout the expansion.

Displace only the reduced momentum, with $\delta\zeta=0$ and smooth $\delta\dot\zeta\ne0$, for instance a nonzero cosine mode in the infinite-volume test. The intrinsic spatial geometry and the ball boundary do not shift at this reading to first order. The displacement operator is the exponential of a sum of local $\zeta$ coordinates. It factorizes between the ball and the complement of the regulated reduced algebra. Hence the clock and scalar-geometry regional state is unitarily equivalent to its reference, with $\delta S_{\rm red}=0$ and $\delta\langle K_{B,0}\rangle=0$ at first order. The script obtains $K_{B,0}$ from the restricted covariance on a finite three-dimensional Dirichlet lattice. For a momentum displacement it finds a nonzero modular expectation at quadratic order and no linear term. The exact first-order statement follows from the factorized displacement, not from a fixed-site approximation to a changing cut. An exact nonlinear relational algebra and gravitational edge data are not fixed by this prescription.

The clock energy still changes. With $K=3H$ on the reference and the convention $K_{ij}=\mathcal L_u h_{ij}/2$, the solved initial data give

$$
\delta\rho_\varphi=-\dot{\bar\varphi}^{\,2}\alpha,\qquad
\delta K=-\varepsilon_H\dot\zeta,\qquad
\delta R^{(3)}=0 .
$$

The linear Hamiltonian constraint on the expanding slice is

$$
\delta R^{(3)}+4H\delta K=\frac{2}{M_{\rm Pl}^2}\,\delta\rho_\varphi.
$$

Thus $\delta\rho_\varphi=2 M_{\rm Pl}^2 H\delta K$ for the specified perturbation. In contrast to the earlier flat spacetime reference, the background extrinsic curvature here is nonzero. The variation seen by the intrinsic area formula is the energy combination $\delta\rho_\varphi-2M_{\rm Pl}^2H\delta K$, not the clock energy density alone. At the chosen reading the area at fixed $W=V$ and the reduced entropy are both unvaried. Applying the flat-background ball formula only to the clock density would have generated a spurious term. In the constraint rewritten in ball form, the two weighted moments

$$
2\pi\int_{B_r}w\,\delta\rho_\varphi\,dV_0,\qquad
-2\pi\int_{B_r}w\,2M_{\rm Pl}^2H\delta K\,dV_0
$$

cancel exactly. Each would separately scale as $r^4$ for a nonzero density at the center. The free clock-mode modular energy does not supply this cancellation. The numerical experiment solves the constraints with rational parameters for a mode and integrates the two moments at four radii.

🟠 [Next] The next section tests a constrained perturbation with nonzero intrinsic curvature and a moving relational cut. Higher-derivative matching follows after the moving-cut vacuum response is controlled. The present result is an aligned momentum test in the coupled Einstein-scalar model, not the full entropy gate for the clock-tensor candidate.

### Intrinsic curvature and a moving clock-defined boundary

🟢 [Done] Solved a second physical perturbation of the coupled Einstein-scalar model, tracked its fixed-volume geodesic ball, and separated the reduced-state modular response from reference entropy due to the moving cut. Run [moving_clock_ball.py](../../experiments/moving_clock_ball.py).

Keep the expanding scalar-clock reference and the initial-state and regional prescriptions of the preceding section. Normalize $a_{\rm FLRW}=1$ at the selected clock reading. In the reduced physical phase space, displace the configuration with $\delta\zeta=f(\varrho)=\sin(k\varrho)/(k\varrho)-1$ and keep $\delta\dot\zeta=0$ on this slice, where $\varrho$ is the coordinate distance from the marked center. A smooth envelope can be chosen equal to one over the test balls, or the test can be made with the indicated local profile and a distant infrared boundary. The constant term sets the perturbation to zero at the center and can be included in a local test profile with an envelope. It need not be treated as an independent homogeneous oscillator.

The solved nonhomogeneous constraints give $\delta\alpha=0$ and $\delta\psi=-f/H$, with the infrared convention for the homogeneous part. Consequently

$$
\delta\rho_\varphi=0,\qquad
\delta K=\Delta f/H,\qquad
\delta R^{(3)}=-4\Delta f.
$$

In particular $\delta R^{(3)}(0)=4k^2$ while $\delta R^{(3)}+4H\delta K=0$. The two constraints admit these configuration initial data. The reference is still an expanding clock background, so a nonzero intrinsic curvature variation is compatible with zero instantaneous energy-density variation.

The spatial metric on the slice is conformal to the original coordinates. Spherical symmetry makes the physical geodesic ball a coordinate sphere with a varying coordinate radius $R(\epsilon)$. At fixed $W=V$ and reference physical radius $r$, let $A_0=4\pi r^2$ and denote the surface and volume averages on the reference sphere by $f_\Sigma$ and $f_B$. Varying the volume and area gives

$$
\delta R=-r f_B,\qquad
\delta A|_V=2A_0(f_\Sigma-f_B)
=-\frac{8\pi}{15}k^2r^4+O(r^6).
$$

The geometry is also checked by solving the fixed-volume condition for the finite conformal metric $e^{2\epsilon f}\delta_{ij}$ at positive and negative amplitudes and differentiating at zero. At the finest tested radius the area coefficient approaches its $r^4$ limit. The weighted expansion contribution satisfies
$\delta(A/4G)|_V=2\pi\int w\,2M_{\rm Pl}^2H\delta K\,dV_0$ for this profile, using the same weight as before. This sign and normalization follow from the solved constraint with zero clock-density change and are checked by independent radial quadrature.

The configuration displacement is generated by the reduced momentum. On any one fixed coordinate region it factorizes across that region and preserves its reference entanglement spectrum. Thus the first-order modular energy and the state entropy relative to the undisplaced Gaussian on the **same** coordinate region vanish. This statement also applies to comparing the two states on the moved coordinate region at each $\epsilon$. The total first variation of the reduced entropy is a separate shape response:

$$
S_{\rm red}(\rho_\epsilon,B_\epsilon)-S_{\rm red}(\rho_0,B_0)
=S_{\rm red}(\rho_0,B_\epsilon)-S_{\rm red}(\rho_0,B_0).
$$

Here $B_\epsilon$ denotes the coordinate representation of the tracked physical ball. At a finite site regulator this identity holds for each selected set of sites; a continuous shape variation requires a continuum or smoothed-cut prescription. Keeping only the Einstein area and same-cut state entropy gives a nonzero $r^4$ response. This is a diagnostic of that comparison, not the total renormalized generalized entropy of the moving ball.

The instantaneous reference Gaussian for the massless reduced scalar is equivalent on the flat reference slice to the free scalar vacuum after constant canonical rescaling. For example, at fixed coordinate cutoff its round-sphere logarithmic term is $-(1/90)\log(R/\epsilon_{\rm coord})$. This piece changes under the coordinate displacement by $-\delta R/(90r)$, even though the same-cut state entropy is unchanged. A cutoff fixed in proper distance, or a matched gravitational entropy counterterm, must be handled with the spatial metric variation as well. The coordinate-cut example cannot fix the renormalized shape contribution in the physical comparison. [Casini and Huerta, scalar sphere logarithm and concentric-sphere mutual information](https://arxiv.org/abs/1512.06182)

🟠 [Next] The following section evaluates the vacuum shape response with a fixed proper-distance collar. The full microscopic matching and higher-derivative generalized volume still require an independent calculation.

### Proper-distance collar and the moving vacuum contribution

🟢 [Done] Computed the collar contribution from the area and logarithmic terms of the reduced scalar reference vacuum. Matched the power divergence to a local Einstein area subtraction with the same collar scale. In this specified comparison the fixed-volume $r^4$ term does not cancel. Run [proper_distance_collar.py](../../experiments/proper_distance_collar.py).

Keep the clock-aligned Einstein-scalar configuration perturbation $f(\varrho)=\sin(k\varrho)/(k\varrho)-1$. The spatial metric at the selected clock reading is $e^{2\epsilon f}\delta_{ij}$ and the central geodesic sphere has coordinate radius $R(\epsilon)$ fixed by its physical volume. Define the inner and outer cuts $R_\pm$ at signed radial proper distances $\pm d/2$ from this sphere, with $d$ fixed. Take the spatial continuum at nonzero $d$ and then $d/r\to0$ at fixed $r$ before extracting the small-ball coefficient. The first variations are

$$
\delta R_\pm=\delta R-\int_r^{r\pm d/2}f(\varrho)\,d\varrho,
\qquad \delta R=-r f_B .
$$

Use half the mutual information of the interior of $R_-$ and the exterior of $R_+$ as the regulated entropy. The state is a displacement of the instantaneous flat reference Gaussian, and the displacement factorizes for both regions and their union. Only the change of the cuts enters this mutual information. The reference scalar vacuum uses $\xi=(R_++R_-)/[2(R_+-R_-)]$. Its area and logarithmic contributions are $s_2\xi^2+s_{\log}\log\xi$ with $s_2=4\pi(0.0055351600)$ and $s_{\log}=-1/90$. This calculation uses the established short-collar coefficients. Any additional remainder with vanishing logarithmic derivative as $\xi\to\infty$ has zero limiting first variation here. The script checks the geometry and the variation of these terms without recomputing the full mutual information spectrum. [Casini and Huerta, concentric-sphere scalar coefficients, Section 4.2](https://arxiv.org/abs/1512.06182)

The logarithmic scale varies as

$$
\delta\log\xi
=f(r)-f_B+d^2\left[\frac{f''(r)}{24}-\frac{f'(r)}{8r}\right]+O(d^4)
$$

at fixed $r$. The leading area divergence in the entropy variation is $(s_2/4\pi d^2)\delta A|_V$. The $O(d^2)$ shape correction also matters because it multiplies $d^{-2}$. Subtracting the divergent local area term leaves

$$
\delta S_{\rm vac}^{\rm sub}
=s_{\log}\,[f(r)-f_B]
+\frac{s_2r^2}{12}\left(f''(r)-\frac{3f'(r)}r\right).
$$

The second term belongs to the specified symmetric proper-distance collar.

The local Einstein action coefficient $A_E(d)$ gives conical entropy density $4\pi A_E(d)$. Hold the renormalized coefficient $A_{E,R}=M_{\rm Pl,R}^2/2$ fixed and use the same $d$ to impose $4\pi A_E(d)=4\pi A_{E,R}-s_2/(4\pi d^2)$. This local renormalization condition cancels the collar power divergence. It does not supply an independent calculation of the smooth gravitational determinant regulated by the collar. In particular, additive local surface functionals cancel in the separated-region mutual information, so independent finite gravitational counterterms cannot be extracted from it alone.

For this profile, $f(r)-f_B=-k^2r^2/15+k^4r^4/210+O(r^6)$. The $r^4$ coefficient of the finite $s_2$ term is zero because the derivative combination annihilates the $r^4$ monomial in $f$. Including the renormalized Einstein area and the unchanged same-cut state entropy gives

$$
\delta S_{\rm comparison}|_V
=k^2\left(\frac{s_2}{18}+\frac1{1350}\right)r^2
-\left(\frac{16\pi^2M_{\rm Pl,R}^2}{15}k^2+\frac{k^4}{18900}\right)r^4
+O(r^6).
$$

The two displayed $r^4$ contributions have the same sign for positive $M_{\rm Pl,R}^2$ and nonzero $k$. The numerical check uses four collar widths and four ball radii. The result is for the calculated reduced vacuum terms and the Einstein area matching, with no additional finite geometric terms specified. The full coupled gravitational response remains open until the smooth determinant and finite boundary terms are derived in a physically matched regulator.

🟠 [Next] The following section evaluates the usual local metric curvature-squared entropy on the moving-ball data. The common microscopic regulator and finite clock-dependent terms still require independent derivation.

### Local curvature-squared matching on the moving clock data

🟢 [Done] Tested the ordinary covariant curvature-squared entropy terms on the solved Einstein-scalar initial data. Used two nonuniform profiles to separate them from the collar logarithm. Run [clock_curvature_counterterms.py](../../experiments/clock_curvature_counterterms.py).

Keep the two-derivative expanding scalar-clock solution and the configuration displacement at the selected clock reading, with $a_{\rm FLRW}=1$, $\delta\zeta=f$, $\delta\dot\zeta=0$, $\delta\alpha=0$, and $\delta\psi=-f/H$. The constraint gives $\delta R^{(3)}=-4\Delta f$ and $\delta K=\Delta f/H$. These are generally nonzero. The spacetime curvature that enters a covariant local entropy term is different. The trace-reversed Einstein-scalar equation gives $R_{\mu\nu}=M_{\rm Pl}^{-2}\partial_\mu\varphi\,\partial_\nu\varphi$. In the uniform-clock frame this gives $R_{ij}^{(4)}=0$ and $R^{(4)}=-\dot{\bar\varphi}^{\,2}/(M_{\rm Pl}^2N^2)$. Because the lapse is unperturbed on this slice, $\delta R^{(4)}=0$ there.

To compute the electric Weyl tensor, use the spatially projected Gauss equation in the clock frame:

$$
E_{ij}=\left[R^{(3)}_{ij}+K K_{ij}-K_i{}^k K_{kj}-\tfrac12 R^{(4)}_{ij}\right]^{\rm TF}.
$$

Here the trace-free part of the intrinsic Ricci perturbation is $-(\partial_i\partial_j f)^{\rm TF}$. The linear extrinsic-curvature combination gives $H\delta K^{\rm TF}_{ij}=(\partial_i\partial_j f)^{\rm TF}$ from the solved shift. Thus $\delta E_{ij}=0$ throughout the slice. The linear magnetic Weyl tensor vanishes as well because the shear is a spatial Hessian and its symmetrized curl is zero. This cancellation does not require spherical symmetry. The test uses a nondiagonal Hessian as well as an isotropic Hessian. [Arnowitt, Deser, and Misner, constraints and spatial geometry](https://arxiv.org/abs/gr-qc/0405109)

Consider a local entropy functional from metric terms $A_E R+B_R R^2+B_C C^2+B_E E_4$, at fixed physical volume, using the same collar definition as in the previous section. In the usual metric replica prescription on a spherical cut, the $R^2$ entropy changes by $8\pi B_R\bar R^{(4)}\,\delta A$ because $\delta R^{(4)}=0$ on the slice. This has the same area dependence as the Einstein term; it can be included once in a reference entropy-area density $\eta_{\rm ref}=4\pi A_E+8\pi B_R\bar R^{(4)}$. The Weyl entropy has zero first variation: both the spacetime Weyl perturbation and the background trace-free extrinsic curvatures vanish for this sphere. The Euler entropy depends only on the sphere topology and has zero first variation. Thus this metric curvature-squared sector provides no separate shape term at fixed physical volume when evaluated on the specified initial data. It does not fix $\eta_{\rm ref}$ from an independent static measurement. [Fursaev, Patrushev, and Solodukhin, curvature-squared replica terms](https://arxiv.org/abs/1306.4000)

For a radial profile $f=c_2 r^2+c_4r^4+O(r^6)$ at the center, the half-mutual-information collar comparison gives the following $r^4$ coefficient after the leading $r^2$ term is accounted for:

$$
\left[\delta S_{\rm comparison}|_V\right]_{r^4}
=\frac{16\pi}{5}\eta_{\rm ref}c_2+\frac47s_{\log}c_4.
$$

The finite power-collar term annihilates the $r^4$ monomial. In addition to the original profile, take
$f=(\mathrm{sinc}(kr)-1)-(\mathrm{sinc}(2kr)-1)/16$, with $\mathrm{sinc}(x)=\sin(x)/x$. It has $c_2=-k^2/8$ and $c_4=0$. This removes the logarithmic $r^4$ contribution without removing the geometric area response. For positive independently matched $\eta_{\rm ref}$ the nonzero coefficient is then $-2\pi\eta_{\rm ref}k^2/5$. The script checks the two profiles over four radii.

The calculation evaluates the curvature-squared entropy terms on the leading Einstein-scalar initial data. If the higher-derivative operators are included in the field equations, their corrections to the constrained geometry and to a possibly different fixed geometric quantity must also be computed at the same order. This result therefore classifies the local metric entropy terms on these data. It does not exclude clock-dependent operators, higher derivatives of curvature, edge contributions, or a different vacuum selected in a completed microscopic theory.

🟠 [Next] The following section tests a specified induced action that couples to both intrinsic curvature and clock expansion. More general clock operators and higher-derivative corrected constraints remain open.

### Induced clock-foliation terms on the moving ball

🟢 [Done] Added a specified induced action that couples directly to intrinsic spatial curvature and clock expansion. Re-solved the scalar constraints with those coefficients and tested the fixed-volume $r^4$ response using the area entropy of the same heavy-field proper-time band. Run [clock_induced_ball.py](../../experiments/clock_induced_ball.py).

Use the clock-defined effective metric of the Gaussian tensor determinant, with $\widetilde h_{ij}=v^{-2}h_{ij}$, unchanged lapse and shift, and $v>0$ constant. Fix a finite proper-time band $[s_1,s_2]$ in the effective metric, with $\sqrt{s_2}\ll r$ and both metric and clock smooth at that scale away from the cut. Let $C=5(192\pi^2)^{-1}\int_{s_1}^{s_2}e^{-M^2s}\,ds/s$. Retain the two-derivative part and match away the zeroth-derivative term. Combine the induced $\widetilde R$ term with the bare physical Einstein term and a minimally coupled massless scalar clock. The gravity action in clock-adapted coordinates is

$$
\Gamma_{\rm grav}^{(2)}
=\int N\sqrt h\left[A_R R^{(3)}
  +A_K(K_{ij}K^{ij}-K^2)\right]\,dt\,d^3x,\qquad
A_R=A_0+C/v,\quad A_K=A_0+C/v^3.
$$

Both coefficients are positive for $A_0,C>0$. The two induced pieces are linked by the specified determinant; their coefficients are not fit to a ball. The calculation uses the usual smooth ADM decomposition, including the same convention for its discarded bulk total divergence as in the earlier matching. [Vassilevich, Laplace-type heat coefficients](https://arxiv.org/abs/hep-th/0306138) · [Arnowitt, Deser, and Misner, canonical decomposition](https://arxiv.org/abs/gr-qc/0405109)

The lapse constraint is $A_RR^{(3)}+A_K(K^2-K_{ij}K^{ij})=\rho_\varphi$. The homogeneous reference obeys $\bar\rho_\varphi=6A_K H^2$. In uniform-clock scalar gauge, the nonhomogeneous momentum constraint still gives $\alpha=\dot\zeta/H$, since $A_K$ is constant and the scalar momentum density normal to the slice vanishes. For $\delta\zeta=f$, $\delta\dot\zeta=0$, at a reference reading with $a_{\rm FLRW}=1$, the solution is

$$
\alpha=0,\qquad \psi=-\frac{A_R}{A_K}\frac{f}{H},\qquad
\delta K=\frac{A_R}{A_K}\frac{\Delta f}{H},\qquad
\delta R^{(3)}=-4\Delta f,\qquad \delta\rho_\varphi=0 .
$$

This changes the shift and expansion of the earlier data when $v\ne1$, while the intrinsic conformal geometry at the chosen reading is still set by $f$. To obtain the reduced quadratic scalar action, rescale the lapse by $\widehat N=c_gN$ with $c_g^2=A_R/A_K$. The smooth gravity action is then Einstein with coefficient $\widehat A=\sqrt{A_R A_K}$ in the rescaled metric. In uniform-clock gauge the massless clock kinetic term takes the standard comoving form after $\widehat\varphi=\sqrt{c_g}\varphi$. The resulting $\zeta$ action has time-kinetic coefficient $2A_Ka_{\rm FLRW}^3\varepsilon_H$ and spatial gradient coefficient $2A_Ra_{\rm FLRW}\varepsilon_H$ in the physical time convention. Here $\varepsilon_H=3$ for the homogeneous massless clock. The instantaneous vacuum on the flat slice has the same regional entropies as the massless scalar after a constant local canonical rescaling. The configuration displacement preserves the same-cut state entropy. [Maldacena, uniform-field constraint reduction](https://arxiv.org/abs/astro-ph/0210603)

For the heavy determinant's entropy use canonical fiber gluing and retain its local leading cone area term, with the same $s_1,s_2$ used in $C$. The area in its effective metric is $A_h/v^2$. Therefore its entropy is $4\pi C A_h/v^2$, and including the physical Einstein term gives the density $\eta_{\rm band}=4\pi(A_0+C/v^2)$. This derives the area contribution used here from the regulated heavy sector. Neither the coefficient of $R^{(3)}$ by itself nor the smooth lapse rescaling is an independent prescription for sewing the physical cut. The reduced scalar keeps its separate proper-distance collar and its previously specified local area subtraction. Here $A_0$ includes any matched reference contribution used for that subtraction, and the heavy band is counted only once. A common microscopic matching of the complete light and heavy entropy, including their finite boundary terms, is outside this leading-area calculation. [Solodukhin, proper-time cone entropy](https://arxiv.org/abs/1104.3712)

At fixed physical volume use the two-sinc profile of the previous section, with $c_2=-k^2/8$ and $c_4=0$ in its central expansion. The area is $\delta A|_V=-(2\pi/5)k^2r^4+O(r^6)$. The area-subtracted light vacuum collar has no $r^4$ coefficient on this profile, and the same-cut light state entropy is unchanged. Thus the retained response is

$$
\left[\delta S_{\rm comparison}|_V\right]_{r^4}
=-\frac{2\pi}{5}\,\eta_{\rm band} k^2\ne0.
$$

The time- and space-curvature couplings change the constraint coefficients without producing cancellation in this comparison. The script checks three speeds, including the luminal reference, and solves the updated lapse equation before testing the entropy. Its proper-time band is shorter than the squared radii in the numerical window. The calculation is a two-derivative and leading-area test, rather than a strict small-ball limit through the proper-time scale or a proof for arbitrary foliation-dependent operators. Additional local curvature or clock terms and their entropy may contribute beyond the retained order.

🟠 [Next] The next section computes the four-derivative terms of the luminal member, solves the corrected constraints, and tests the retained local entropy. The nonluminal member and independent finite clock terms remain open.

### Four-derivative shell terms and the corrected moving-ball constraint

🟢 [Done] Derived the four-derivative terms from the same heavy-tensor proper-time band and solved the corrected scalar lapse and momentum constraints for the luminal member. Recomputed the local boundary entropy on that data. Run [higher_derivative_clock_ball.py](../../experiments/higher_derivative_clock_ball.py).

Set $v=1$, so the matter and shell effective metrics agree. Write $A=A_0+C$ for the matched two-derivative coefficient and define
$J=\int_{s_1}^{s_2}e^{-M^2s}\,ds/s$ in the same band that gives $C=5(192\pi^2)^{-1}\int_{s_1}^{s_2}e^{-M^2s}\,ds/s^2$. The Lorentzian higher-derivative Lagrangian from the minimal rank-five Bochner operator is

$$
\frac{J}{32\pi^2}
\left[5\left(\frac{R^2}{72}+\frac{C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}}{120}
-\frac{E_4}{360}\right)
+\frac{\operatorname{tr}(\Omega_{\mu\nu}\Omega^{\mu\nu})}{12}\right].
$$

Here $C_{\mu\nu\rho\sigma}$ is the Weyl tensor, distinct from the coefficient $C$. Denote the scalar and Weyl couplings by $B_R=5J/(2304\pi^2)$ and $B_C=5J/(3840\pi^2)$. Use the same treatment of the integrated total derivative and the topologically completed Euler term as in the curved-ball calculation. Use identity fiber gluing for the heavy regional trace and the usual metric cone prescription for the rank part. Work on the perturbative branch continuously connected to the Einstein-scalar solution. In a constraint term already proportional to a four-derivative coefficient, evaluate the higher time derivatives using the leading equations, rather than keeping extra modes of a truncated action. [Vassilevich, four-derivative heat coefficient](https://arxiv.org/abs/hep-th/0306138) · [Fursaev, Patrushev, and Solodukhin, geometric cone curvature terms](https://arxiv.org/abs/1306.4000)

Choose the positive-expansion reference and the initial comoving scalar data $\zeta=f$, $\dot\zeta=0$ at $a_{\rm FLRW}=1$. This notation refers to the perturbation coefficient. At zeroth order in $B_R,B_C$, $\bar R=-6H^2$, $\dot{\bar R}=-6H\bar R$, $\delta K_0=\Delta f/H$, and $\delta R$ and the electric and magnetic Weyl tensors vanish on the test slice. They need not remain zero in time. In particular, $\delta\dot R=-2\bar R\,\Delta f/H$ follows from the clock trace equation and the leading scalar evolution $\ddot\zeta=\Delta f$ at the chosen time. The clock-projected spatial bundle has a trivial reference connection on flat FLRW slices in a comoving orthonormal frame. At linear order its spatial connection is that of the spatial metric, and the temporal internal rotation from a scalar shift is zero. Thus the quadratic connection-curvature action in this scalar calculation is independent of lapse and longitudinal shift. It does not correct these two constraints. Its canonical entropy variation also vanishes by the component trace under the stipulated gluing.

Let $U^{R}_{\mu\nu}$ and $U^{C}_{\mu\nu}$ be the metric Euler tensors of $R^2$ and Weyl-squared, so the field equation reads $2(A G_{\mu\nu}+B_R U^{R}_{\mu\nu}+B_C U^{C}_{\mu\nu})=T_{\mu\nu}$ in the metric sector. Work with projections onto the normalized clock normal $n$ and the slice. The $R^2$ tensor is $2R R_{\mu\nu}-g_{\mu\nu}R^2/2+2(g_{\mu\nu}\Box-\nabla_\mu\nabla_\nu)R$. The nonzero contributions to the order-reduced constraint at the chosen reading are

$$
\delta U^R_{nn}=-24\bar R\,\Delta f,\qquad
\delta U^R_{ni}=\frac{4\bar R}{H}\partial_i\Delta f,\qquad
\delta U^C_{ni}=-8H\partial_i\Delta f,\qquad
\delta U^C_{nn}=0.
$$

For the Weyl momentum contribution, the Weyl-squared variation is conformally covariant on the four-dimensional conformally flat background. In the flat conformal frame at the chosen reading the nonzero term is $4\partial_j\delta\dot E_{ij}$, where $\delta\dot E_{ij}=-3H(\partial_i\partial_j f)^{\rm TF}$. The lapse contraction contains only spatial derivatives of $E_{ij}$ and vanishes on this slice. [Bueno et al., curvature-action variation](https://arxiv.org/abs/1612.04374) · [Conformal weight of the Bach tensor](https://link.springer.com/article/10.1140/epjc/s10052-024-13168-9)

The corrected homogeneous lapse equation at fixed $H$ is $\bar\rho_\varphi=6AH^2+324B_RH^4$ at this order. In the linear density variation, use $\delta\rho_\varphi=-12AH^2\alpha$ because the lapse perturbation $\alpha$ is already of first order in the higher-derivative coefficients. The momentum equation fixes $\alpha$ and the lapse equation then fixes $\psi$, with the same infrared convention as before:

$$
\alpha=\frac{12B_R+4B_C}{A}\Delta f,\qquad
\psi=-\frac{f}{H}\left(1+\frac{12B_R\bar R}{A}\right),\qquad
\delta K=-3H\alpha-\Delta\psi .
$$

The correction induces a nonzero clock energy variation even though it was zero in the two-derivative comparison. The script checks both updated constraints exactly for the example Fourier amplitude.

For the boundary calculation the intrinsic slice data $f$ are held fixed by the initial-data choice, so the physical fixed-volume area variation is the same geometric functional of $f$. The $R^2$ entropy shifts the reference area density by $8\pi B_R\bar R$. Its additional term proportional to $B_R\delta R$ is second order in four-derivative coefficients, since $\delta R$ vanished at leading order. Likewise the Weyl entropy is zero at the retained order, even though the Weyl momentum contribution changed the lapse. The connected fiber heat trace has no linear contribution on the specified replica. The local geometric result is $\eta_{\rm ref}\delta A|_V$, with $\eta_{\rm ref}=4\pi(A+2B_R\bar R)$.

For a one-loop comparison, retain the leading reduced scalar vacuum collar response of the previous section. In a loop expansion a heavy one-loop change of the light vacuum determinant is a mixed higher-loop correction. The regional algebra, clock conditioning, and collar subtraction are those specified earlier. For the two-sinc profile with no central quartic monomial the retained light collar has zero $r^4$ coefficient. Therefore the retained fixed-volume coefficient is

$$
\left[\delta S_{\rm comparison}|_V\right]_{r^4}
=-\frac{2\pi}{5}\eta_{\rm ref}k^2 .
$$

It is nonzero in the perturbative regime with $\eta_{\rm ref}>0$. The numerical check uses a common band $[10^{-6},2\times10^{-6}]$ for the heavy induced Einstein coefficient and both curvature-squared couplings. It verifies the coefficient over four radii in the local band regime. This test includes solved higher-derivative constraints and the corresponding local entropy, at fixed physical volume, for $v=1$. It does not derive the finite terms of a unified microscopic collar prescription, evaluate additional clock interactions, or establish the result at $v\ne1$.

🟠 [Next] The next section supplies a common proper-time Gaussian benchmark and an action-derived fixed volume. The physical inhomogeneous light determinant still has to be computed.

### Shared proper-time band and the Einstein-frame volume test

🟢 [Done] Matched a light and heavy Gaussian comparison in a common proper-time band, derived its local boundary terms and a fixed generalized volume from the retained action, and tested the corrected constraints. The actual inhomogeneous reduced clock determinant remains open. Run [shared_regulator_clock_ball.py](../../experiments/shared_regulator_clock_ball.py).

Stay in the luminal member and use the expanding clock-aligned reference. At leading order the reduced scalar on homogeneous flat FLRW has constant $\varepsilon_H=3$. Its quadratic action on that reference becomes the massless minimally coupled scalar action after a constant canonical normalization. This equivalence fixes the homogeneous operator. To conduct a shared-regulator benchmark, **choose** its off-reference extension to be the minimal covariant scalar operator $D_l=-\nabla^2$. For the five heavy components use the previously specified projected Bochner operator $D_h=-\nabla_\Omega^2+M^2$. Take a single finite proper-time band on the same metric, with identity gluing for the internal bundle, and the metric cone prescription for the rank terms. This defines a common Gaussian comparison. It is not yet a derivation of the physical light Hessian on the inhomogeneous constrained background. [Maldacena, reduced scalar dynamics](https://arxiv.org/abs/astro-ph/0210603) · [Vassilevich, Laplace-type coefficients](https://arxiv.org/abs/hep-th/0306138)

Write $I_l,I_h$ for $\int_{s_1}^{s_2}ds\,e^{-m^2s}/s^2$ at masses $0,M$, and $J_l,J_h$ for the integrals with $ds/s$. After matching the cosmological term, the smooth coefficients are

$$
A_E=A_0+\frac{I_l+5I_h}{192\pi^2},\qquad
B_R=\frac{J_l+5J_h}{2304\pi^2},\qquad
B_C=\frac{J_l+5J_h}{3840\pi^2}.
$$

The Euler coefficient is $-(J_l+5J_h)/(11520\pi^2)$ and the projected connection contributes $J_h\operatorname{tr}\Omega^2/(384\pi^2)$ in the action. Use the topologically completed Euler contribution and the same total-derivative convention as before. The cone area response is $(I_l+5I_h)/(48\pi)$ per unit area, exactly $4\pi(A_E-A_0)$. The band contributions are accounted for once through the matched action and its boundary terms; the separate light mutual-information collar is not added to this benchmark. For fixed band bounds these contributions are finite, but this is not a claim about all finite terms of the renormalized theory. [Solodukhin, proper-time entropy and coupling renormalization](https://arxiv.org/abs/1104.3712)

For a specified generalized volume use the Einstein-frame volume of the $F(R)=A_E R+B_R R^2$ sector. This is defined from the action by its auxiliary scalar $F'(R)$, not by imposing stationarity on the test ball. Normalize the conformal transformation to the spatially homogeneous reference at the chosen clock reading. For $F'(\bar R)>0$ this gives

$$
W_E=\int_B\left[\frac{F'(R)}{F'(\bar R)}\right]^{3/2}dV,\qquad
\delta W_E=\delta V+\frac{3B_R}{A_E+2B_R\bar R}\int_B\delta R\,dV_0 .
$$

This coincides at first order with the normalized curvature-derivative expression of the $f(R)$ comparison. The Weyl curvature derivative is trace free and has zero volume-projection contribution, while the explicitly spatial projected connection has zero contraction with the clock normal in that projection. The Euler term is treated topologically. This defines a fixed geometric quantity in the specified local action. It does not assert that the maximally symmetric causal-diamond first law already holds on expanding FLRW with a fluctuating clock. [Bueno et al., $f(R)$ generalized volume](https://arxiv.org/abs/1612.04374)

Re-solve the luminal expanding-background constraints of the preceding section with the total $A_E,B_R,B_C$. At $\zeta=f,\ \dot\zeta=0$ on the chosen reading, the corrected lapse is $(12B_R+4B_C)\Delta f/A_E$ and the shift potential is $-f(1+12B_R\bar R/A_E)/H$. The scalar energy changes through this lapse, and the checked normal and momentum constraints include these corrections. On the leading constrained data $\delta R=\delta C_{\mu\nu\rho\sigma}=0$ on the slice. The corrected scalar curvature perturbation enters $\delta W_E$ multiplied by $B_R$ and the corrected Weyl perturbation enters the entropy multiplied by $B_C$. Both effects are beyond first order in the four-derivative couplings for this profile. Thus fixed $W_E$ gives the same ball displacement as fixed $V$ at the retained order.

The finite $R^2$ boundary response in the band is $8\pi B_R\bar R\,\delta A|_V$. The Weyl and Euler variations and the identity-sewn projected-connection term add no first-order response on these data. For the two-sinc profile in the previous section the retained result is therefore

$$
\left[\delta S_{\rm band+local}|_{W_E}\right]_{r^4}
=-\frac{8\pi^2}{5}(A_E+2B_R\bar R)\,k^2 .
$$

The same-cut displacement has zero linear state modular response in the Gaussian comparison. This nonzero coefficient is verified with the corrected constraints and four ball radii in the short proper-time regime. There is also a perturbative obstruction independent of the numerical band: with a nonzero bare Einstein term and quantum and finite curvature corrections treated as loops, the leading coefficient is $-8\pi^2 A_0 k^2/5$. A candidate cancellation order by order would need another term at that same classical order, or a different leading fixed-quantity prescription. This observation does not apply to a purely induced theory with no tree Einstein term.

The result leaves open the actual shared microscopic clock-tensor question. To replace $D_l$ by the true reduced light operator, expand the coupled action to quadratic order in quantum fluctuations about the spatially inhomogeneous constraint solution, include the measure from eliminating lapse and shift, and derive the branched regional trace. Agreement of homogeneous covariances alone does not fix that operator or its finite boundary terms. The remaining long proper-time and possible clock-dependent contributions are also outside this local band result.

🟠 [Next] The following sections derive the inhomogeneous bulk scalar block and its canonical Gaussian measure. The common regulated boundary trace remains to be evaluated.

### Reduced light Hessian on inhomogeneous clock data

🟢 [Done] Derived the first-order-in-background scalar bulk Hessian by constraint elimination and the induced configuration measure of the reduced canonical theory. Found an explicit kinetic response that differs from the minimal scalar extension used in the shared-band benchmark. The branched determinant and its finite boundary coefficient remain open. Run [inhomogeneous_clock_hessian.py](../../experiments/inhomogeneous_clock_hessian.py).

Work at the leading Einstein-scalar order for the light one-loop operator. In uniform-clock gauge put $h_{ij}=a_{\rm FLRW}^2e^{2\zeta}\delta_{ij}$ in the scalar sector, keeping the original metric variable that specifies the cut. Let $A=M_{\rm Pl}^2/2$, $N_i$ be the covariant shift, and $E_{ij}=(\dot h_{ij}-2D_{(i}N_{j)})/2$. With the ordinary Einstein boundary convention the scalar-gauge bulk ADM action is

$$
S=\int dt\,d^3x\,\sqrt h
\left[N A R^{(3)}+
\frac{A(E_{ij}E^{ij}-E^2)+\dot{\bar\varphi}^{\,2}/2}{N}\right].
$$

The inhomogeneous background profile is $\zeta=\epsilon f(t,x)$, with $f$ evolving by the leading equation and with $\dot f=0$ at the test reading. Write the fluctuation as $z$, and use the fixed infrared inverse of the coordinate Laplacian in
$\alpha[q]=\dot q/H$ and $\psi[q]=-q/H+a_{\rm FLRW}^2\varepsilon_H\Delta^{-1}\dot q$.
The complete scalar-to-scalar quadratic **bulk form through first order in $\epsilon$** has the following coefficient-extraction representation:

1. In the ADM action substitute $\zeta=\epsilon f+t z$, $N=1+\alpha[\epsilon f+t z]$, and $N_i=\partial_i\psi[\epsilon f+t z]$.
2. Expand to total degree three and extract the coefficient of $t^2$, retaining $\epsilon^0$ and $\epsilon^1$. Polarize this form in $z$ to define the Hessian. Time and space derivatives act before the coefficient extraction. This definition preserves the original field variable and avoids integrating by parts across the future replica cut.

The representation eliminates the lapse and shift for the bulk scalar block to the stated order. Corrections to their homogeneous linear solution multiply a constraint already zero on that solution and first affect the substituted cubic action only at higher degree. Equivalently this is the first derivative of the auxiliary Schur complement. A background scalar can mix the reduced scalar and tensors at quadratic order. A mixed insertion has zero first trace against a block-diagonal reference operator with independent sewing, but block-diagonal sewing must be checked for the constrained regional algebra. The extraction here gives the scalar diagonal block and makes no assertion of full regional factorization. [Maldacena, constraint substitution through cubic order, Section 3.2](https://arxiv.org/abs/astro-ph/0210603)

The auxiliary lapse stiffness illustrates why the homogeneous extension fails. At fixed $h$, set $\delta N=\bar N\alpha$, $e_{ij}=\delta E_{ij}$, and $Q_0=A(\bar E_{ij}\bar E^{ij}-\bar E^2)+\dot{\bar\varphi}^{\,2}/2$. The quadratic terms in these auxiliary variables are

$$
\frac{\sqrt h}{\bar N}\left[
Q_0\alpha^2-2A\alpha(\bar E^{ij}-\bar Eh^{ij})e_{ij}
+A(e_{ij}e^{ij}-e^2)\right].
$$

On the leading constrained background $Q_0=\bar N^2 A R^{(3)}$, so the first term vanishes in flat FLRW and is generally present on the perturbed slice. The reduced kinetic form $\mathcal M_f$ is the velocity-velocity Hessian of the extracted action. At the test reading, an independent expression for its quadratic form is obtained by setting $z=0$, $\dot z=w$, $e_{ij}=h_{ij}w-D_{(i}s_{j)}$, and $s_i=3\partial_i\Delta^{-1}w$ at $a_{\rm FLRW}=1$. Insert these in the displayed form with $\alpha=w/H$. The script differentiates the result at zero background amplitude. For an explicit noncollinear Fourier test $f=\cos z_{\rm coord}$ and $w=\cos x_{\rm coord}(1+\cos z_{\rm coord})$, the variation of the velocity-quadratic action density divided by $A$ is $31.75$ in the chosen units. A minimal scalar with the same homogeneous kinetic normalization on the perturbed metric gives $9.00$. Both agree at zero background amplitude. This is a bulk operator comparison, not a new curvature coefficient inferred from entropy.

### Reduced measure and the remaining replica calculation

In the reduced scalar phase-space convention the canonical momentum is conjugate to the original $\zeta$ variable, as follows from the trace part of $\pi^{ij}\delta h_{ij}$. Use the canonical Liouville measure in these variables at a finite time-sliced regulator. Gaussian integration of the reduced momentum multiplies the configuration measure by $(\det\mathcal M_f)^{1/2}$ on each time step, up to a common normalization. At first order its log variation is $\tfrac12\operatorname{Tr}(\mathcal M_0^{-1}\delta\mathcal M)$. This is the measure of the reduced scalar canonical model. It is not permission to discard the determinants from an unreduced gauge-fixed covariant integral if that integral is used instead.

On a finite bulk regulator where $\mathcal O_f$ is the Euclidean quadratic form and $\mathcal M_f$ the measure metric, the normalized determinant is that of $\mathcal M_f^{-1/2}\mathcal O_f\mathcal M_f^{-1/2}$ with its induced domain. Since the inverse spatial Laplacian enters the reduced kinetic form, normalizing the field this way need not commute with restricting it to a ball. Consequently the canonical cyclic sewing of the original variables cannot just be reused as scalar identity sewing for the normalized field. The lapse and shift Green functions, the physical regional algebra, and the induced measure must be implemented on the sewn regulator before taking the shared proper-time trace.

If that replica operator is $D_n$ with the canonical measure included, the needed first variation in the same band would be $\tfrac12\int_{s_1}^{s_2}ds\,\operatorname{Tr}(e^{-sD_{n,0}}\delta D_n)$ before taking the replica derivative. The bulk Hessian above determines inputs to this trace but does not determine the sewn domains and boundary operators. A scalar Laplace-type coefficient from the earlier minimal extension is therefore not a calculation of the finite boundary term for the true reduced clock. No full fixed-generalized-volume $r^4$ cancellation is decided here. The previous nonzero classical coefficient for a separate bare Einstein term remains a perturbative check, with the same limitations on the leading boundary prescription. [Vassilevich, operator and boundary dependence of heat coefficients](https://arxiv.org/abs/hep-th/0306138)

The domain transformation can be fixed at finite time spacing. If the original configuration variable obeys $z^+=P_Bz^-$ across the seam, with $P_B$ the cyclic permutation of the retained sites, then $y^\pm=\mathcal M_\pm^{1/2}z^\pm$ obeys

$$
y^+=\mathcal M_+^{1/2}P_B\mathcal M_-^{-1/2}y^- .
$$

The two measures need not be the same if the data differ on the two sides. Even with the same mass matrix on both sides, this transformation does not reduce to $P_B$ if the mass matrix mixes sites across the cut. A finite coupled Gaussian transfer comparison in [reduced_clock_sewing.py](../../experiments/reduced_clock_sewing.py) implements both domains with the same proper-time band. The one-sheet response agrees; at two sheets the linear band-action responses are $-0.046293670$ for the transported canonical seam and $+0.015549479$ if the permutation is left unchanged. This benchmark isolates the change in replica domain. It is not a numerical estimate of the finite sphere coefficient of the constrained clock.

🟠 [Next] The next section evaluates the transported seam insertion of the inhomogeneous ADM kinetic operator on a lattice ball. The complete sewn trace and the finite ball coefficient remain to be extracted.

### Induced replica seam of the reduced clock on a spherical cut

🟢 [Done] Applied the transported sewing rule to the actual first-order ADM kinetic block for a radially inhomogeneous clock profile on a spatial lattice. Evaluated the seam insertion in a common finite proper-time band for the light block and the heavy reference. The full ball determinant and generalized-volume coefficient remain open. Run [reduced_clock_ball_seam.py](../../experiments/reduced_clock_ball_seam.py).

To isolate this term, freeze the clock data at the test reading. Use the constrained velocity form of the preceding section, divide by the homogeneous coefficient, and write the normalized mass metric $\mathcal M=I+\epsilon M_1+O(\epsilon^2)$. Construct $M_1$ from the spatial derivative matrices, the fixed inverse Laplacian on nonconstant modes, and the chosen profile $f$. At $a_{\rm FLRW}=1$, the fields used in the velocity form are $w=\dot z$, $s_i=3\partial_i\Delta^{-1}w$, and $\alpha=w/H$. The implemented matrix reproduces the prior noncollinear Fourier test of the bulk kinetic form. The test relative to the physical region uses a sampled radial sinc-minus-one profile tapered outside the ball. Its periodic spectral regulator projects out the homogeneous part of the *mass variation*, while a positive reference oscillator regulator retains a full local site algebra. The ball is the set of lattice sites inside the clock-slice sphere at the reference amplitude. For small enough variation no site changes membership. This construction evaluates the sewing insertion at that set of sites; it does not approximate the moving-cut derivative by that fact.

For $n$ integer sheets let $P_B$ be the canonical cyclic permutation. Its first transported variation is $\delta\widetilde P_B=[M_1,P_B]/2$, with $M_1$ repeated across sheets. In the replica Fourier basis the unperturbed seam in branch $j$ is $I+(e^{2\pi i j/n}-1)\Pi_B$, where $\Pi_B$ is the spatial projector onto the sites in the ball. The normalizations use the same frozen mass metric on each side. Each Euclidean time-link action is a squared difference of adjacent normalized variables. Vary the final link by the transported seam, leaving the bulk Hessian fixed to extract the domain contribution. For each branch this gives an explicit Hermitian operator insertion $\delta D_{\rm seam}$ and a band variation

$$
\delta W_{\rm seam}(n)
=\frac12\int_{s_1}^{s_2}ds\,
\operatorname{Tr}(e^{-sD_{n,0}}\delta D_{\rm seam}).
$$

In the finite numerical test use the same dimensionless band $[0.02,0.04]$ and time lattice for the two reference field operators. With 125 spatial sites and four temporal steps the results are:

| Reference radius | Sites in ball | $\delta W_{\rm seam}(1)$ | $\delta W_{\rm seam}(2)$ | $\delta W_{\rm seam}(3)$ |
|---:|---:|---:|---:|---:|
| 0.27 | 7 | 0 | +0.280214 | +0.423390 |
| 0.38 | 19 | 0 | -0.087399 | -0.134431 |

The two-sheet trace insertion agrees with a separate central difference that transports the seam by the exact square root of the perturbed mass matrix. The heavy reference has a site-local mass metric from the volume element, which commutes with the site projector. Its transported-seam contribution is zero in this same band. This heavy statement is only about the domain change from kinetic normalization. The heavy field can still have a bulk curvature response and the ordinary cone entropy.

The contrast establishes that the original-variable sewing can change the light proper-time replica response even when the reference is a local Gaussian. The displayed entries are **integer-replica action variations from one insertion**, not von Neumann entropies or finite coefficients of $r^4$. Two radii on one coarse lattice do not resolve a small-ball expansion. A replica derivative at one requires the normalized physical replica family, not an interpolation of these entries alone. The full regulated calculation also needs the remaining inhomogeneous time and spatial Hessian insertion, smooth-background subtraction, the continuum moving-cut response at fixed generalized volume, and any scalar-tensor regional constraint contribution. None of these is determined by the isolated insertion. Consequently no full fixed-generalized-volume cancellation is decided here.

🟠 [Next] The next section implements the full frozen-reading quadratic transfer matrix. The time-dependent and continuum moving-cut traces remain open.

### Frozen-reading transfer matrix and the canonical replica derivative

🟢 [Done] Constructed the finite transfer Hamiltonian of the reduced scalar, including its position, velocity, and mixed forms. Evaluated the canonical $n=1$ derivative and compared separate integer-replica band traces with the heavy field at the same regulator. Run [reduced_clock_transfer.py](../../experiments/reduced_clock_transfer.py).

At the selected clock reading use $a_{\rm FLRW}=1$, $\dot f=0$, and freeze the background coefficients for a transfer comparison. Compute the scalar quadratic fluctuation form from the cubic ADM action by subtracting the constant term and extracting the term quadratic in the fluctuation around the nonuniform $f$. The implementation retains the intrinsic spatial-curvature terms, clock kinetic energy, longitudinal shift, and all velocity-position cross terms. Its velocity block agrees with the independent kinetic extraction used in the seam test. Use the standard reduced quadratic-action convention at the homogeneous reference and the direct cubic ADM extraction for the change. This is a specified canonical convention at one reading. It does not evolve the background or determine a boundary prescription for the full time-dependent path integral.

In original reduced clock variables $z,p$ write the quadratic Lagrangian as
$\dot z^{\mathsf T}\mathcal M\dot z/2+\dot z^{\mathsf T}Bz-z^{\mathsf T}Kz/2$. Its canonical momentum is $p=\mathcal M\dot z+Bz$ and the frozen Hamiltonian is

$$
H_{\rm fr}=\tfrac12(p-Bz)^{\mathsf T}\mathcal M^{-1}(p-Bz)+\tfrac12z^{\mathsf T}Kz .
$$

Use symmetric operator ordering and the canonical Hilbert space of the finite oscillator sites. The background perturbation is small enough that the Hamiltonian is positive. The transfer operator is $e^{-\Delta\tau H_{\rm fr}}$. Integrating over $p$ in the short-step kernel gives the configuration measure proportional to $(\det\mathcal M)^{1/2}$ and gives an imaginary mixed derivative in the Euclidean action. This kernel sews the original variables on the sites inside the cut. A change to normalized variables transports the seam as in the preceding section.

For the canonical Gaussian transfer trace use the ground-state limit of the frozen Hamiltonian. Obtain the regional occupation numbers $b_j=\nu_j-\tfrac12$ from its restricted covariance. They determine the normalized fractional trace for real $n$ near one:

$$
W_n^{\rm can}=-\log\operatorname{Tr}\rho_B^n
=\sum_j\log[(1+b_j)^n-b_j^n].
$$

The derivative at one is the Gaussian entropy and is checked directly against the derivative of the fractional trace, without fitting integer replicas. A two-sided change of the inhomogeneous background gives first variations $-0.377703421$ and $-0.505796764$ for the seven-site and nineteen-site balls. They are unbanded finite-regulator state comparisons on fixed sets of sites. They are not finite gravitational boundary coefficients.

Independently, put the full change of the frozen quadratic form on a four-step Euclidean time regulator, using midpoint links and the canonical measure. Include the transported seam in both the velocity and potential terms. Compare the heavy reference on the same regulator and proper-time band $[0.02,0.04]$. For the heavy test include the base-metric kinetic, gradient, and mass variations. The identity-sewn connection has zero first trace at the trivial reference. For both fields subtract $n\delta W_1$ from the integer-replica band variation. The resulting first variations are:

| Reference radius | Light, $n=2$ | Light, $n=3$ | Heavy rank five, $n=2$ | Heavy rank five, $n=3$ |
|---:|---:|---:|---:|---:|
| 0.27 | -0.075035 | -0.112641 | +0.003127 | +0.004884 |
| 0.38 | -0.017884 | -0.043499 | +0.003657 | +0.005753 |

The band-restricted determinant is a different observable from the complete normalized canonical fractional trace. An analytic continuation of the partial band contributions must be tied to a common physical prescription; the canonical formula for the complete transfer trace does not give that continuation by itself. In particular, the finite one-sheet subtraction cancels the replicated smooth contribution for the same time regulator but does not prove that any remaining number is a universal continuum surface term.

Both calculations use a $3^3$ spatial grid with a fixed set of sites at each radius and a positive infrared oscillator convention. The data do not control the change in site membership when the physical ball moves, the time evolution of the clock background, or possible scalar-tensor sewing from the constrained regional algebra. The two radii therefore do not isolate an $r^4$ coefficient. No conclusion about the cancellation of the finite fixed-$W$ residual follows from these checks.

🟠 [Next] The next section implements time-dependent canonical transfer on a shared spatial regulator and tests boundary tracking. The common renormalized continuum response remains open.

### Evolving clock transfer and a moving-boundary lattice diagnostic

🟢 [Done] Implemented time-dependent Gaussian transfer operators for the light and heavy sectors in original canonical variables, computed their normalized canonical $n=1$ derivatives on a common spatial regulator, and separated the reference shape response of the moving ball. The continuum entropy matching remains open. Run [evolving_clock_transfer.py](../../experiments/evolving_clock_transfer.py).

Use the luminal Einstein-scalar reference with $a_{\rm FLRW}(t)=t^{1/3}$ between $t=0.9$ and $1$ in the chosen units. Evolve the leading inhomogeneous clock-slice background by its linear scalar equation, with a radially tapered sinc profile and $\dot f=0$ at the final clock reading. Use the same periodic box of length $1.8$ and the same spatial spectral regulator for both sectors. The spatially constant scalar mode has the infrared convention of the transfer comparison; a lattice mean is removed from the sampled deformation. The light Hessian is extracted from the constrained cubic ADM form at each time step, including the background rate $\dot f$ in the lapse and shift. At $a_{\rm FLRW}=1$ and $\dot f=0$ the implementation agrees with the independent frozen-reading Hessian.

The heavy field is a rank-five Gaussian bundle on the same leading geometry. Its kinetic, potential, and mixed matrices include the volume-element, lapse, and shift variations. In the trivial comoving reference frame the five component covariances agree, and the terms linear in the internal projected connection have zero first-order entropy trace with component-blind regional sewing. The rank-five results below use five times the base-metric response. All reported entropy variations are first order in the prescribed background deformation.

For each sector take a specified initial Gaussian, namely the homogeneous instantaneous vacuum at $t=0.9$, and use it in all perturbed evolutions. Propagate the centered covariance by midpoint symplectic transfer with $JH(t)$ in the original canonical variables. Each discrete step is checked to preserve the canonical symplectic form. The momentum measure is the canonical phase-space one; converting to a configuration kernel would again require the kinetic determinant and the transported domain. At the final reading compute the normalized fractional trace from the restricted Gaussian covariance of the physical site algebra. The numerical $n=1$ derivative agrees with the direct Gaussian entropy. This common-regulator calculation uses a spatial cutoff and the complete canonical trace, not an interpolation of a truncated proper-time determinant. The common initial state on the finite regulator has not been shown to have the required ultraviolet behavior on the inhomogeneous continuum background.

Track the physical sphere using the previously defined action-based $W_E$. At the retained order for these data $\delta R^{(4)}=0$ at leading order, so the radius variation at fixed $W_E$ is the fixed-volume result $\delta R_{\rm coord}=-r f_B$. On all three tested lattices the two displaced sphere radii select the same sites as each other. Thus the canonical state variation at that fixed center has no contribution from changes in site membership. It is unsafe to treat this zero discrete crossing count as the physical shape derivative.

As a separate shape calculation, average the center of the **homogeneous reference** over one lattice cell. Let $S_0(B)$ be its regional entropy and let $B_{\mathbf n}$ be the set of sites strictly inside the radius-$r$ sphere centered at $r\mathbf n$, excluding the origin. A boundary crossing adds the origin, and translation invariance relates all lattice sites to this one. The first shape variation of the center-averaged reference entropy is then

$$
\delta S_{\rm shape}
=\frac{r^2\,\delta R_{\rm coord}}{a^3}\int_{S^2}
\left[S_0(B_{\mathbf n}\cup\{0\})-S_0(B_{\mathbf n})\right]d\Omega .
$$

The integral keeps the regulator dependence of the finite reference entropy. This is a shape diagnostic under the declared center average. It cannot simply be added to a state derivative taken at only the centered cut. A common averaged observable must also average perturbed states with the same translation prescription.

At the larger radius $r=0.67$ the numerical results are:

| Spacing | Light state response, centered | Heavy state response, centered | Light reference shape response | Heavy reference shape response |
|---:|---:|---:|---:|---:|
| 0.600 | -3.240375 | +0.790005 | +0.015113 | +0.047269 |
| 0.360 | -11.944221 | +3.371235 | +0.046972 | +0.192904 |
| 0.257 | +232.207971 | +14.560293 | +0.107227 | +0.479072 |

The small-radius case $r=0.46$ is also evaluated. Halving the time step at $a=0.36$ changed the centered state responses by at most about $0.0431$ in absolute value, much smaller than the spatial refinement changes. The sphere quadrature was varied on the coarser two spatial grids. There is no controlled continuum plateau. The raw entropies have not been matched to the gravitational determinant in this common spatial scheme, and the spatial dependence may include regulator and initial-state effects. These observations neither prove nor rule out cancellation of the renormalized $r^4$ term at fixed generalized volume.

🟠 [Next] The next section implements a first-adiabatic-order state and a common center average. Independent gravitational matching and a controlled continuum response remain open.

### Adiabatic initial data and a common average of the moving cut

🟢 [Done] Replaced the common homogeneous initial state by a background-matched first-adiabatic-order Gaussian. Evaluated the state and moving-boundary terms with the same cell-center average on three spatial cutoffs. Tested why the known first-order reduced operator is insufficient for matching the smooth gravitational counterterms. Run [adiabatic_clock_ball.py](../../experiments/adiabatic_clock_ball.py) and [lattice_counterterm_identifiability.py](../../experiments/lattice_counterterm_identifiability.py).

At the initial clock reading diagonalize each positive, inhomogeneous phase-space Hamiltonian $H$ and construct its instantaneous pure covariance $V_0$. The first adiabatic correction $V_1$ in the tangent space of pure Gaussian covariances solves

$$
\dot V_0=(JH)V_1+V_1(JH)^{\mathsf T}.
$$

In the basis that diagonalizes $i H^{1/2}JH^{1/2}$, the off-diagonal pure tangent connects the opposite frequency signs. Solve those entries by dividing the transformed $\dot V_0$ by $-i(\omega_i-\omega_j)$, where the eigenvalues $\omega_i$ are signed. In particular the denominators are frequency sums in absolute value for the mixing of positive and negative frequencies. Set the other entries to zero, then project the positive candidate covariance to the pure Gaussian manifold so the regulator obeys the uncertainty relation exactly. This projection changes the construction beyond the linear adiabatic term. The numerical evolution checks $VJV=J/4$ at the initial and final readings and checks the first-order transport equation in the paired spectral block. The prescription matches the finite-lattice background and its first time derivative. A first-order construction alone does not prove a continuum Hadamard property or sufficient ultraviolet control for the renormalized entropy.

For the region at the final clock reading, average the actual retained site set over centers $c$ in one lattice cell, with the same fixed inhomogeneous profile for both parts of the response. The geometry is the conformal perturbation $f$ of the final slice. Define $f_B(c)$ as its average over the unperturbed radius-$r$ ball about $c$, and let

$$
L(c,n)=\int_0^r f(c+s n)\,ds .
$$

The coordinate displacement of the geodesic boundary at fixed volume is
$\delta R(c,n)=\langle L(c,n)\rangle_{S^2}-r f_B(c)-L(c,n)$.
A first-order geodesic length can be evaluated on the reference radial segment; path deflections first enter at higher order for fixed endpoints. The mean displacement satisfies the physical volume constraint including the conformal metric variation. As above, fixed $W_E$ and fixed $V$ give this same geometry at the retained order in four-derivative couplings for these data.

Evaluate the state part by averaging its entropy derivative on the unperturbed site sets centered at $c$. Evaluate the shape part by integrating the entropy increment of the site that crosses the cut, with the same center-cell prescription and with the directional displacement $\delta R(c,n)$ inside the integral. Translation invariance is used only to evaluate the *reference* entropy increment at the origin. In the displacement weight the center is mapped back into the original cell and the actual inhomogeneous profile is evaluated there. Thus the measured combination uses one cell average for both parts, unlike the preceding centered-state comparison. The calculation retains the prescribed physical site algebra and normalized canonical fractional traces. Center and angular quadratures are varied separately within two combined numerical settings.

At $r=0.67$ the sums of the state and shape derivatives, with the finer quadratures, are:

| Spatial spacing | Light clock | Heavy rank five |
|---:|---:|---:|
| 0.600 | -0.599132 | +0.124442 |
| 0.360 | -0.104221 | +1.201198 |
| 0.257 | +43.610937 | +2.990797 |

At $r=0.46$ the light results are approximately $0.346415$, $2.444661$, and $7.417648$. These are bare finite-lattice derivatives. They differ from the earlier experiment in both the initial state and the cut average, so the change cannot be attributed to either modification alone. There is still no controlled spatial-cutoff plateau. The run does not fit an $r^4$ coefficient.

### What is needed for the lattice gravitational subtraction

A same-lattice entropy subtraction requires an independent smooth-action match, including its response at second order in a metric perturbation. The spatial integral of the scalar curvature has zero first variation about a flat periodic slice. In a fixed proper-time band the second variation of a smooth determinant contains both a two-insertion term from $\delta D$ and a single insertion of $\delta^2D$. For example, taking $D_\epsilon=D_0+\epsilon V+\epsilon^2 Q$, changing $Q$ leaves every first-order replica insertion unchanged but changes the smooth determinant's second derivative by $\int_{s_1}^{s_2}ds\,\operatorname{Tr}(e^{-sD_0}\Delta Q)$. The numerical check uses the same type of spatial spectral lattice and a gradient-squared $Q$, and verifies that the change survives at both tested spacings while the first variation is unchanged. This is an identifiability test, not an added term in the proposed theory.

For the physical reduced light operator, this second insertion requires the metric dependence of the constrained Hessian to second order, including the corresponding measure. The cubic bulk reduction supplies the first insertion only. Assigning a lattice Newton counterterm from the first-order entropy or importing its value from the continuum proper-time comparison would bypass the required independent match. Thus the gravitational divergence subtraction in this spatial regulator and the continuum fixed-$W_E$ cancellation are not yet established.
