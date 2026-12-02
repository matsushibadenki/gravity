# Research and reproducibility priorities after the review

[Roadmap index](../../roadmap.md)

## Finite-radius entropy and effective gravity

🟠 [Next] Carry the fixed-generalized-volume test forward after the vacuum gluing and microscopic matching checks. Use one declared action, field basis, regulator, regional algebra and state prescription. In that basis determine the local couplings on independent smooth bulk probes. Derive the constraint, the replica surface entropy and the fixed functional \(W\) from that action. Use the existing \(R^2\) and Weyl calculations as controls with independently fixed coefficients. Include clock-specific operators where the action and cutoff permit them. Report the signed \(r^4\) coefficient and its error across profiles after the continuum limit at each fixed \(r\). [Existing comparison models](03_collar_and_entropy_response.md) · [Limit protocol](01_theory_foundations.md#order-of-limits-for-a-curvature-measurement) · [Bueno et al., higher-order gravity](https://arxiv.org/abs/1612.04374)

The conditional Einstein response and the controlled bond-family failure have distinct hypotheses. The latter gives a nonzero \(r^4\) response for the stated allowed perturbations and area prescription. Several local EFT comparison terms already cancel in their specified sectors. A dynamical, clock-defined ball still requires a matched regional entropy calculation. The Noether-charge result and the higher-curvature holographic entropy formula provide separate checks within their respective domains, including surface extrinsic-curvature terms where applicable. [Iyer and Wald](https://arxiv.org/abs/gr-qc/9403028) · [Dong](https://arxiv.org/abs/1310.5713)

🔴 [Later] Add an independent null test beginning with a flat, locally stationary null cut. Match the affine parameter and transverse area, evaluate the diagonal second null shape derivative of the renormalized entropy, and compare it with \(2\pi\langle T_{kk}\rangle\) in units with \(\hbar=1\). This tests a different variation from the first fixed-\(W\) ball response. For a twist-free congruence in four spacetime dimensions, focusing obeys \(d\theta/d\lambda=-\theta^2/2-\sigma_{ab}\sigma^{ab}-R_{kk}\). On a shear-free reference the shear-squared term starts at second order in the perturbation amplitude. It therefore cannot cancel the linear \(r^4\) residual in that reference. Use a finite light-sheet and its matched vacuum subtraction for a subsequent quantum Bousso test. [QNEC proof](https://arxiv.org/abs/1509.02542) · [Quantum Bousso bound](https://arxiv.org/abs/1404.5635)

## Curved collar action and determinant

🟢 [Done] Check Einstein and radial Gibbons–Hawking–York terms on a static warped spherical collar. The Euclidean reference uses periodic time and proper radial coordinate \(x\), with \(ds^2=N(x)^2d\tau^2+dx^2+f(x)^2d\Omega_2^2\). Suppress the common Einstein coupling, angular integral and coordinate time period. The bulk density and outward face trace are

$$
Nf^2R=2N(1-f'^2)-4Nff''-4N'ff'-2N''f^2,
\qquad
K_\pm=\pm\left(\frac{N'}{N}+\frac{2f'}{f}\right).
$$

The bulk plus radial Dirichlet face action reduces to \(\int dx\,[2N(1+f'^2)+4N'ff']\). Its interior lapse variation is \(2(1-f'^2)-4ff''=f^2R^{(3)}\). The two oriented radial endpoint momenta conjugate to \((N,f)\) are \(\pm(4ff',4Nf'+4N'f)\). A symbolic Christoffel calculation checks the scalar curvature independently. A curved polynomial profile gives a normalized action of \(2.37466893204\), with zero split-to-uncut action defect at the recorded precision. The four thin-collar errors in the action divided by thickness are \(1.590\times10^{-3}\), \(3.989\times10^{-4}\), \(9.981\times10^{-5}\) and \(2.496\times10^{-5}\) under successive width halvings. Independent variations check the lapse constraint and the two boundary momenta. [Curved collar control](../../experiments/curved_collar_action.py)

### Tilted finite time caps

🟢 [Done] Use the static Lorentzian metric $ds^2=-N^2dt^2+dx^2+f^2d\Omega_2^2$ on $a\leq x\leq b$ and $T_-(x)\leq t\leq T_+(x)$. The faces at fixed $x$ have outward sign $s=-1,+1$. The caps have outward time sign $c=-1,+1$. Define $v_c=NT_c'$, $D_c=1-v_c^2>0$ and $\beta_c=\operatorname{arctanh}v_c$. The normals are $n_s=s\partial_x$ and $u_c=c(N^{-1}\cosh\beta_c\,\partial_t+\sinh\beta_c\,\partial_x)$. With the common $1/(16\pi G)$ and solid angle factored out, use a positive Einstein bulk term, $2\epsilon\sqrt{|h|}K$ on each smooth face, and the real boost joint $2sc f^2\beta_c$. The real joint is normalized to zero at orthogonality. [Hayward, nonsmooth boundaries](https://doi.org/10.1103/PhysRevD.47.3275) · [Hawking and Hunter, nonorthogonal boundaries](https://arxiv.org/abs/gr-qc/9603050) · [Jubb et al., oriented corner terms](https://arxiv.org/abs/1612.00149)

Write $F=N'f^2+2Nff'$, $\Delta T=T_+-T_-$, $B=\beta_+-\beta_-$ and $L_0=2N(1+f'^2)+4N'ff'$. The radial face density is $2s\Delta T F$, the cap density is $-2c(f^2\beta_c'+T_c'F)$, and the bulk is $\int dx\,\Delta T\,Nf^2R$. The cap formula follows from $\sqrt{|h|}=f^2/\cosh\beta_c$ per unit solid angle and $K_c=c(Nf^2)^{-1}\partial_x(Nf^2\sinh\beta_c)$. A separate symbolic control obtains the cap density from the unit normal and its divergence. Integrating the radial and cap divergences cancels the explicit joints and gives the regular reduced density

$$
\mathcal L=\Delta T\,L_0+4ff'B.
$$

The radial endpoint coefficients, before multiplication by $s$, are

$$
\Pi_N=4\Delta T\,ff',\qquad
\Pi_f=4\Delta T(Nf'+N'f)+4fB,\qquad
\Pi_{T_c}=4cNff'/D_c.
$$

The angle-derivative part of the cap variation supplies $-2sc f^2\delta\beta_c$. The joint variation cancels it and leaves $2sc\beta_c\delta(f^2)$ in the corner potential. Restoring the solid angle and coupling gives $\Theta_{sc}=sc\beta_c\,\delta A/(8\pi G)$ and $\delta\Theta_{sc}=sc\,\delta\beta_c\wedge\delta A/(8\pi G)$. On a smooth common radial seam the two sides have the same area and boost and opposite $s$. The corner two-forms and the radial endpoint variations then cancel.

🟢 [Done] Compare the bulk, wall, cap and joint sum with the reduced action and test its first variation under independent lapse, radius and cap-shape changes on an off-shell curved profile. At collar half-width $1/8$, both smooth sewing prescriptions give the action $1.66788068451$. On the larger asymmetric interval the full action is $3.61295502218$, the split defect is below $5\times10^{-14}$, and the first-variation defect is $1.62\times10^{-11}$. The first variation agrees with the independent Euler and endpoint-momentum calculation. A top-cap slope variation at fixed corner times and areas gives a joint contribution of $-3.30135003$. Removing the joint leaves an error of that magnitude in the variation. The static-cap limit, time reversal and radial reflection all pass. Under smooth width halving the normalized thin-collar errors decrease from $3.013\times10^{-3}$ to $7.492\times10^{-4}$, $1.871\times10^{-4}$ and $4.675\times10^{-5}$. [Tilted collar calculation](../../experiments/tilted_collar_action.py)

🟢 [Done] Break smoothness separately while preserving the cap intersection time and sphere area. When the two slopes at the seam differ, the cap carries the angle term $2c f_s^2(\beta_{c,L}-\beta_{c,R})$, which is $-0.65187922$ in the top-cap example. A smooth cubic cap segment matches the exterior values and slopes and gives a reference with no cap-cap joint at the seam. Its action converges to the sharp split action, with errors $1.607\times10^{-3}$, $8.460\times10^{-4}$, $4.337\times10^{-4}$ and $2.195\times10^{-4}$ under successive halvings of the segment width. This separates smooth orientation cancellation from the finite angle of a crease. [Rounded-cap control](../../experiments/tilted_collar_action.py)

### Euclidean wall symbol before determinant matching

🟢 [Done] Evaluate the frozen de Donder boundary symbol on a smooth wall before attempting the metric and ghost heat trace. Use inward coordinate $x$ and a decaying mode $e^{-\mu x+i k\cdot y}$, with bulk parameter $\lambda=|k|^2-\mu^2$. For fixed induced metric, the tangential amplitude $h_{ij}$ vanishes. Setting $h_{xx}=a$ and $h_{xi}=b_i$ gives

$$
F_x=-\mu a/2+i k\cdot b,\qquad F_i=-\mu b_i-i k_i a/2.
$$

The decaying amplitude $b_i=-i k_i a/(2\mu)$ gives $F_x=\lambda a/(2\mu)$. At $\lambda=0$ and $k\ne0$ there is a boundary-symbol kernel, and the normalized bound degenerates as $\lambda$ tends to zero from the negative real axis. The mode comes from a normal diffeomorphism with boundary value $\xi_x=-a/(2\mu)$, which lies outside the Dirichlet ghost domain. The calculation reproduces the known strong-ellipticity obstruction for this choice of local data. A separate comparison that fixes the tangential conformal class and the linearized mean curvature has full symbol rank at zero parameter. In the stated amplitude basis the largest normalized minimum singular value for induced-metric data is $1.20\times10^{-16}$ and the smallest in the conformal comparison is $0.31955$ across three tangential momenta. [Boundary-symbol calculation](../../experiments/euclidean_boundary_symbol.py) · [Avramidi and Esposito](https://arxiv.org/abs/hep-th/9708163) · [Witten](https://arxiv.org/abs/1805.11559)

### Normal wall embedding and displacement momentum

🟢 [Done] Extend the zero-parameter wall calculation by the normal embedding $\chi$ and its shape momentum, with the tangential reparametrization held fixed. In the inward normal convention the induced metric perturbation is $H_{ij}=h_{ij}+2K_{ij}\chi$. A normal diffeomorphism acts as $\delta h=\mathcal L_\xi g$ and $\delta\chi=-\xi_x$. The reference plane has $K_{ij}=0$, so its induced-metric boundary row is still $h_{ij}=0$. On the decaying de Donder branch with $\mu=|k|\ne0$, write $a=-2\mu q$ and $b_i=i k_i q$. Here $q$ is the boundary value of the normal diffeomorphism that generates the metric. For $w=q+\chi$, the physical curvature variation is

$$
\kappa=\tfrac12\partial_x h_{ii}-\partial_i h_{xi}-\Delta_\parallel\chi=|k|^2w.
$$

With the normal ghost trace admitted there is one residual gauge direction and it preserves $w$. The frozen symbol, including the plane shape-momentum relation described below, has two coordinate null directions. Either $\chi=0$ or $q=0$ removes the common translation and leaves one invariant bending direction. The former gauge imposes a zero normal ghost trace on gauge-preserving transformations. In the latter, fixing $h_{xx}$ gives the normal derivative condition at principal order. The boundary-symbol calculation treats the nonzero-$k$ harmonic normal sector. The complete ghost domain still requires the curved-wall and corner calculation. [Embedding control](../../experiments/embedded_euclidean_wall.py) · [Donnelly and Freidel, extended phase space](https://arxiv.org/abs/1601.04744)

🟢 [Done] In the normal-displacement sector, obtain the reduced momentum from the action dependence on the invariant wall graph $w$. The chain rule gives $p_q=p_\chi=p_w$ when the representative split between metric and embedding is redundant. In the extended canonical form $p_q\,\delta q+p_\chi\,\delta\chi=p_w\,\delta w+(p_\chi-p_q)\,\delta\chi$, the difference generates the common translation up to choice of gauge parameter sign. Both gauge sections retain the same symplectic form and unit absolute Faddeev–Popov factor in the displacement coordinates. Fixing the invariant curvature, or equivalently the trace of the linearized Brown–York momentum on the plane, removes the surviving symbol direction. This is an extra condition on the physical wall data. With it the smallest normalized singular value is $0.287421260$ across the tested directions and both gauge choices. [Canonical and rank checks](../../experiments/embedded_euclidean_wall.py) · [Brown and York, boundary stress](https://arxiv.org/abs/gr-qc/9209012)

🟢 [Done] Calculate the shape momentum independently by varying the Einstein and GHY action on shell in the tested background family. Use the plus-$x$ normal as outward in the separate graph benchmark. The induced metric variation under proper displacement $\delta w_n$ is $2K_{ij}\delta w_n$. In the positive-action convention and suppressing $1/(16\pi G)$, the coefficient per unit induced area is $2(K^2-K_{ij}K^{ij})$. In the periodic plane graph the conversion $\delta w_n=\delta w/\sqrt{1+|\nabla w|^2}$ cancels the area factor, so this is also the momentum density for the coordinate height. For the flat graph the GHY integrand starts with a tangential divergence, and its integrated correction starts at cubic order. The shape momentum starts at quadratic order. Centered variation of an independent mixed Fourier profile agrees with this momentum to $1.94\times10^{-13}$. Under amplitude halving the action ratio tends to $1/8$ and the momentum-norm ratio to $1/4$. A single Fourier direction has zero shape momentum even at finite amplitude in this graph control because its second fundamental form has rank at most one. The plane momentum relation therefore supplies no linear equation for $w$ beyond the zero momentum itself. [Graph action and variation](../../experiments/embedded_euclidean_wall.py)

🟢 [Done] Separate two effects of curved wall data. For a static Schwarzschild shell, the normal momentum per unit time and solid angle is $4\sqrt{1-2M/r}=3.277629806$ at $M=0.23$, $r=1.4$. Varying the radial GHY action in proper distance gives this value with second-order error. For a periodic spherical cylinder in flat bulk with radius $r_0+w(t)$, the linearized coordinate shape momentum is $-8r_0 w''$. A direct GHY action variation gives the normalized Hessian $50.4$ for $w=\epsilon\cos(3t)$ at $r_0=1.4$. Both variations hold the bulk metric fixed and allow changes of the induced wall data. In a separate frozen curved-wall induced-metric test, minimizing the pure bending strain over tangential reparametrizations leaves $2\|P_\perp K P_\perp\|/|k|$ at normalized displacement $|k|w=1$, where $P_\perp$ projects perpendicular to $k$. For the spherical cylinder it is nonzero for all sampled directions and halves with momentum doubling. This tests the curvature term in the boundary row for a pure bending trial family. The following section adds the coupled metric and embedding equations in the finite spherical sector. [Curved wall controls](../../experiments/embedded_euclidean_wall.py)

### Coupled finite-collar boundary equations

🟢 [Done] Compare a planar collar and a spherical collar of proper half-width $1/8$ in flat Euclidean bulk. Keep the linearized vacuum sector, induced wall and cap metrics, and joint data fixed under the two embedding gauge choices. The spherical walls have reference principal curvatures $(0,1/r,1/r)$ in the plus-$r$ convention. Use orthogonal reference caps at $t=0,\pi/k$ for each real $k>0$. The test concerns the kernel at zero bulk spectral parameter.

Write the spherical metric amplitudes as $A=h_{tt}$, $B=h_{tr}$, $R=h_{rr}$ and $S=h_{\hat\theta\hat\theta}=h_{\hat\phi\hat\phi}$. The mixed component $B$ multiplies $\sin kt$ and the other components multiply $\cos kt$. A wall at $r_i$ moves by $\chi_i\cos kt$. Fixed pullback and de Donder gauge give four rows on each wall.

$$
\begin{aligned}
0&=A,&0&=S+2\chi_i/r_i,\\
0&=B'+2B/r_i+\tfrac{k}{2}(R+2S-A),&
0&=kB+R'+2(R-S)/r_i-\tfrac12(A'+R'+2S').
\end{aligned}
$$

The zero-parameter tensor Laplacian separates into scalar, vector, scalar and spin-two radial equations for $A,B,C,D$, where $R=C+2D/3$ and $S=C-D/3$. Each radial solution is a combination of modified spherical Bessel functions of degree $0,1,0,2$, respectively. The planar comparison replaces $1/r$ by zero and uses independent radial exponentials. On a spherical cap the radial relabeling $v=-rS/2$ fixes the angular pullback and implies $R-(rS)'=0$ from the radial pullback. Its values coincide with $\chi_i$ at the corners, with all cosine amplitudes taking their cap values. On the planar cap the conditions are $S=0$ and $\chi_{\mathrm{out}}-\chi_{\mathrm{in}}+\tfrac12\int R\,dr=0$. The time parity gives $h_{tr}=\partial_t\chi_i=0$ at the caps, so the first variation of the corner angle vanishes. The angular wall row fixes the corner area.

The harmonic ghost has components $\xi_t=U(r)\sin kt$ and $\xi_r=V(r)\cos kt$. The two radial degrees are $0$ and $1$ for the spherical collar. The tangential wall condition is $U=0$ on both walls. The normal ghost induces $\delta h=\mathcal L_\xi g$, $\delta\chi_i=-V(r_i)$ and the matching cap relabeling. The gauge sections $\chi_i=0$ and $h_{rr}(r_i)=0$ impose $V(r_i)=0$ and $V'(r_i)=0$, respectively, on gauge-preserving ghosts. At the caps the normal ghost vanishes by parity. The radial equations have a positive potential $k^2+\ell(\ell+1)/r^2$, so homogeneous Dirichlet or Neumann data at both walls give a trivial harmonic ghost kernel. The corresponding finite Faddeev–Popov maps are invertible in the tested harmonic sector.

The shape momentum follows from the on-shell metric variation contracted with $2K_{ij}\delta\chi$. With the Einstein coupling suppressed, the curvature variations and the resulting momentum density per unit reference wall volume are

$$
\begin{aligned}
\delta K^t{}_t&=A'/2-kB+k^2\chi_i,\\
\delta K^\theta{}_\theta&=S'/2-R/(2r_i)-\chi_i/r_i^2,\\
\delta P&=\frac{2}{r_i^2}\big[A+2(S+2\chi_i/r_i)\big]
          +\frac{8}{r_i}\big(\delta K^t{}_t+\delta K^\theta{}_\theta\big).
\end{aligned}
$$

The cap and joint angle variations obey the fixed corner prescription above. The wall Dirichlet equation fixes the pullback, so a change of embedding is accompanied by a change of metric. The bare shape momentum is a response under a separate variation of embedding with metric held fixed. Imposing a prescribed value of it would add a wall condition. The code checks that both $\delta P$ and the linearized mean curvature annihilate the gauge lifts on both walls. [Brown and York](https://arxiv.org/abs/gr-qc/9209012)

There is an independent rank argument in the spherical sector. The zero-parameter metric equation and the wall de Donder rows imply $F=0$ in the bulk by uniqueness for its harmonic vector equation. For a spherical Ricci-flat perturbation the warped-product equations then give constant mass $m=\rho(1-|\nabla\rho|^2)/2$, where $\rho$ is the areal radius. The amplitude of $\delta m$ is $r[R-(rS)']/2$. Its time wave has $k>0$, so $\delta m=0$. This fixes the radial metric perturbation to $R=(rS)'$, and the spherical perturbation generated by $V=rS/2$ accounts for $R$ and $S$. After subtracting this Lie derivative, the angular Ricci equation gives $A'/2-kB=0$. The remaining metric is generated by $U=A/(2k)$. The wall condition forces this harmonic $U$ to vanish, and de Donder gauge makes the remaining $V$ harmonic. The angular wall row also gives $\chi_i=-V(r_i)$. The two independent radial harmonic ghosts therefore span the spherical kernel before gauge selection.

On the plane the wall Dirichlet rows imply $A=S=0$ by uniqueness. The condition $F_t=0$ then gives $R=2V'$ for $V=-B/k$, so the entire metric comes from a harmonic radial diffeomorphism. The cap condition reduces to equality of the two wall displacements $\chi_i+V(r_i)$ in a representative with zero metric perturbation. This common displacement changes the invariant mean curvature by $k^2[\chi_i+V(r_i)]$. Its two gauge representatives give the same curvature and zero linear shape momentum.

The finite calculation finds one planar kernel direction in both gauges and a trivial spherical kernel in both. With each nonzero row normalized to unit Euclidean norm and wall variables scaled as $k\chi_i$, the planar minimum singular values at $k=3$ are $5.36\times10^{-17}$ and $2.71\times10^{-17}$. Over $r_{\mathrm{mid}}=1.4,3,10$ and $k=1,3,8$ the smallest spherical values are $8.32\times10^{-3}$ and $1.93\times10^{-2}$. These finite-mode diagnostics give no uniform spectral gap. [Finite-collar calculation](../../experiments/curved_collar_boundary_domain.py)

### Dipole and quadrupole sectors with orthogonal caps

🟢 [Done] Solve the $\ell=1,2$ even- and odd-parity sectors of the zero-parameter boundary problem at proper half-width $1/8$. Keep the same homogeneous linearized vacuum data, wall and cap pullbacks, and joint metric and angle in both gauges. Use the same time reflection sector as the monopole control. The time-space components are proportional to $\sin kt$ and the other metric components and normal wall displacements to $\cos kt$, with $k>0$ and caps at $t=0,\pi/k$. Rotational invariance makes the $m=0$ calculation representative of each $m$.

In an orthonormal angular frame the even amplitudes are $A,B,E,R,J,S,L$ for $h_{tt},h_{tr},h_{tA},h_{rr},h_{rA}$, the angular trace per dimension and the angular trace-free tensor. Use a scalar harmonic $Y$, its gradient $D_A Y$ and the trace-free Hessian. The odd sector uses $E,J,L$ with the axial vector and its symmetrized derivative. The dipole has no trace-free angular tensor, so its $L$ amplitude and boundary row are absent. Write $q=\ell(\ell+1)$. At radius $r_i$ the even induced rows are $A=E=L=0$ and $S+2\chi_i/r_i=0$. The odd induced rows are $E=L=0$. The nonzero de Donder rows in the even sector are

$$
\begin{aligned}
 F_t &= B'+(2B-qE)/r+k(R+2S-A)/2,\\
 F_r &= kB+(R'-A'-2S')/2+[2(R-S)-qJ]/r,\\
 F_A &= kE+J'+[3J+(2-q)L/2-(A+R)/2]/r .
\end{aligned}
$$

Only the $F_A$ amplitude with $A=R=0$ is present in odd parity. Project the Cartesian tensor components onto scalar orbital degrees with the spherical addition theorem. Each orbital degree then has two exact modified spherical Bessel solutions in the radial interval. The code verifies the orbital projectors and repeats the angular projection with a higher quadrature order. [Harmonic conventions](https://arxiv.org/abs/gr-qc/0502028) · [Angular collar solver](../../experiments/curved_collar_angular_domain.py)

The spatial cap relabeling has radial amplitude $vY$ and tangential amplitude $w_cD_A Y$ or $w_cX_A$. The corner conditions are $v(r_i)=\chi_i$ and $w_c(r_i)=0$, with the cosine amplitude evaluated at the cap. For the even quadrupole the angular cap equations give $w_c=-rL/2$ and $v=(-r S+q w_c)/2$. The remaining rows are $R+2v'=0$ and $J+w_c'+(v-w_c)/r=0$. For the odd quadrupole the angular row gives the same $w_c$ and the remaining row is $J+w_c'-w_c/r=0$. For the even dipole the angular pullback gives $v=w_c-rS/2$, so the remaining conditions are $R-2J-rS'=0$ and $\int(S/2-J)\,dr=0$. For the odd dipole the corresponding condition is $\int J/r\,dr=0$. The wall angular rows ensure the corner metric, and the vanishing of $h_{tr}$ and $\partial_t\chi_i$ at both caps preserves the corner angle. Thus the exceptional dipole uses its own corner matching equation without a fictitious tensor harmonic.

The harmonic ghost has temporal amplitude $U$ and spatial amplitudes $V,W$ in the even sector. In the odd sector it has the axial amplitude $W$. Its tangential wall trace vanishes. In the even sector the metric and wall lift sends $\chi_i$ to $\chi_i-V(r_i)$, and the two gauge sections impose $V(r_i)=0$ or $V'(r_i)=0$ on the corresponding homogeneous ghost problem. The lifted vectors obey the wall and cap rows and preserve the invariant bend

$$
\chi_i+\frac{A'(r_i)/(2k)-B(r_i)}{k}.
$$

The linearized angular trace of extrinsic curvature is $S'+(qJ-R)/r+(q-2)\chi_i/r^2$. Together with the temporal curvature it gives the linear shape-momentum response from the Einstein–GHY action. The code checks that both response rows vanish on the allowed ghost lifts. The displacement momentum is a response to a separate shape variation and supplies no extra boundary data in this calculation.

The rank also follows from the field equations. The harmonic de Donder vector vanishes by its homogeneous wall data, so the bulk perturbation is Ricci-flat to first order. The homogeneous cap pullback at $t=0$ makes its spatial metric a spatial Lie derivative. In the stated cosine sector this gives $\delta R_{ijkl}=0$ throughout the collar. Linearized vacuum then yields $\delta R_{titj}=0$. Choose $\xi_t=U\sin kt$ and $\boldsymbol\xi=\boldsymbol X\cos kt$ with $U=A/(2k)$ and $\boldsymbol X=(\nabla U-\boldsymbol B)/k$, where $\boldsymbol B$ is the time-space metric amplitude. Subtracting the resulting Lie derivative removes $h_{tt}$ and $h_{ti}$. For the remainder $\delta R_{titj}=k^2 h^{\rm rem}_{ij}/2$, which removes the remaining metric. The fixed wall data give $U=\boldsymbol X_\parallel=0$ there and $\chi_i+X_r(r_i)=0$ from the spherical angular pullback. This excludes a physical bend independently of a numerical singular-value cutoff. The generator is harmonic by de Donder gauge. The energy identity for $\Delta_{\boldsymbol x}-k^2$ kills the homogeneous ghost in both sections. Its wall term vanishes with either the normal Dirichlet trace or the normal derivative, together with the tangential Dirichlet trace.

For $r_{\mathrm{mid}}=1.4,3,10$ and $k=1,3,8$, the wall rows already have full row rank in all four angular sectors. Adding the matched cap rows leaves exactly two gauge directions in each even sector and none in odd parity. The table gives the smallest singular value across the tested radii and waves after unit row normalization and scaling the wall columns by $k\chi_i$. The odd matrix is shared by both gauges because it has no normal displacement.

| Sector | Nullity before gauge fixing | Wall position fixed | Radial metric fixed |
| --- | ---: | ---: | ---: |
| $\ell=1$ even | 2 | $1.2931\times10^{-2}$ | $1.6223\times10^{-2}$ |
| $\ell=1$ odd | 0 | $2.2547\times10^{-1}$ | $2.2547\times10^{-1}$ |
| $\ell=2$ even | 2 | $1.1678\times10^{-2}$ | $1.0366\times10^{-2}$ |
| $\ell=2$ odd | 0 | $7.7810\times10^{-2}$ | $7.7810\times10^{-2}$ |

🟠 [Next] Test the complementary time sector and static modes, and extend to tilted caps with the physical endpoint-state measure and curved bulk backgrounds. Check the large tangential momentum behavior of the metric and ghost domains before computing a determinant. The lower-order wall curvature term leaves the frozen principal-symbol question open. Test the Ward identities and the heat trace before using the determinant in the fixed-generalized-volume $r^4$ subtraction. [Euclidean Dirichlet boundary problem](https://arxiv.org/abs/1805.11559)

## Relational clocks and closure

🔴 [Later] Use Brown–Kuchař dust as a separately specified deparametrized comparison. Include its stress and boundary terms and fix the relational region and state before varying the clock. Compare the continuum reduced evolution and the discretized smeared brackets on matched states, recording bulk and surface residuals as lapse, shift, radial resolution and time step are varied independently. The scalar clock remains the current benchmark. A local Page–Wootters construction is a further comparison once its subsystem algebra and conditional state have been defined. [Brown and Kuchař](https://arxiv.org/abs/gr-qc/9409001) · [Current ADM priorities](00_overview.md#current-research-decision)

## Code and publication

- 🟢 [Done] Index the roadmap by topic and register the analytic area, collar, master-seam and Gaussian controls with pytest. Push and pull-request workflows run the quick controls. Scheduled and manual workflows also run the independent multiprecision control.
- 🟠 [Next] Extract a shared routine once its conventions and independent callers are covered by tests. Begin with stable geometry or quadrature kernels and keep sign conventions, orientations, boundary data and units explicit at each call site.
- 🔴 [Later] Profile high-order ADM assembly before introducing generated kernels. Test a SymPy-generated NumPy evaluator against exact rational seam jets and high-precision values for \(p=3\) and \(p=8\), then time the production run. Choose a compiled backend after measuring the hot path and parity with the reference implementation.
- 🟢 [Done] Prepare a working manuscript draft around the area-response filter and the positive-hopping counterexample. The manuscript includes a reproducible derivation and states the limits of the claim. [Working draft](../area_response_filter_draft.md)
- ⭕️ [Pending] Verify the hosted GitHub Actions run after the workflow is present on the remote. The local pytest results alone verify the tests in the development environment.
