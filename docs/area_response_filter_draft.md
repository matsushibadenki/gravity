# An area-response filter for microscopic models of emergent geometry

Working manuscript draft

## Abstract

An area law in a reference state leaves open whether microscopic entropy responds to allowed perturbations with the same coefficient. We formulate a first-variation test for geodesic balls of fixed physical volume with independent geometry reconstruction and an independently defined low-energy perturbation class. An isotropic bond-product model obeys the flat reference area law. A positive local hopping generator admits a nonuniform one-excitation tangent for which the area and entropy responses differ at order \(r^4\). The area-response test rejects this realization under the Einstein area prescription. The calculation provides an explicit benchmark for proposed microscopic mechanisms of entanglement equilibrium.

## 1. Definition of the filter

Choose a microscopic vacuum, a regional algebra, a vacuum area coefficient \(\eta_0>0\), and a low-energy tangent space from the microscopic generator. Reconstruct a spatial metric \(h\) with the reference clock and ruler normalization fixed. For a ball of reference radius \(r\) centered at a specified physical point, define the residual

$$
R_{\rm UV}(r)=\delta S_{\rm UV}|_V-\eta_0\delta A_h|_V .
$$

Take a thermodynamic and continuum limit at fixed physical perturbation and ball, followed by the first variation and small-radius expansion along the declared limit protocol. A pass requires \(R_{\rm UV}=o(\eta_0 r^4/R_*^2)\) across the declared perturbation class, with at least one nonzero curvature-order response, where \(R_*\) is a fixed macroscopic length. A controlled nonzero \(r^2\) or \(r^4\) coefficient provides a rejection. The independently normalized semiclassical conformal-ball comparison motivates the Einstein target and gives \(G_{\rm N}=1/(4\eta_0)\) under the additional entanglement equilibrium assumptions. [Filter and limit protocol](roadmap/05_joint_response.md#entropy-response-filter) · [Jacobson, entanglement equilibrium](https://arxiv.org/abs/1505.04753)

## 2. A nonuniform tangent with a flat reference area law

Consider an isotropic family of independent equal-length entangled bonds. Rescale each bond entropy at its midpoint by \(\lambda(x)=1+\epsilon f(x)\). The leading continuum boundary entropy is \(\eta_0\int_{\partial B}\lambda\,dA_{\rm flat}\). The diffusion principal symbol is \(\lambda\delta^{ij}\), yielding \(h_{ij}=\lambda^{-1}\delta_{ij}\) and an induced area element \(\lambda^{-1}dA_{\rm flat}\). In the unperturbed state the local entropy-area residual vanishes, so the first variation of that residual receives no term from moving the boundary to hold physical volume fixed. It is

$$
R_{\rm UV}=2\eta_0\int_{\partial B_r^{(0)}} f\,dA_{\rm flat}.
$$

Choose \(f(x)=\cos(kz)-1\) and center the ball at \(z=0\). The spherical mean is \(\sin(kr)/(kr)-1\), and the fixed-volume area variation uses the difference of the ball and surface means of \(f\). Consequently,

$$
\delta A_h|_V=\frac{4\pi}{15}k^2r^4+O(k^4r^6),
\qquad
R_{\rm UV}=-\frac{4\pi}{3}\eta_0k^2r^4+O(\eta_0 k^4r^6).
$$

The reference area law and the nonzero geometric response therefore coexist with a limiting residual-to-area-response ratio of \(-5\). [Derivation and independent angular integration](roadmap/01_theory_foundations.md#nonuniform-fixed-volume-ball-test)

## 3. Low-energy admissibility

Each bond has vacuum \(|\phi\rangle\), normalized orthogonal tangent \(|\chi\rangle=\partial_\theta|\phi\rangle\), raising operator \(b_e^\dagger=|\chi\rangle_e\langle\phi|\), and excitation projector \(Q_e\). Connect neighboring cubic anchors within each bond direction. For degree six, choose

$$
H_a=(m+6J_a)\sum_e Q_e-J_a\sum_{\langle e,e'\rangle}(b_e^\dagger b_{e'}+b_{e'}^\dagger b_e),
\qquad J_a=\mathcal D/a^2,
$$

with \(m,\mathcal D>0\). The two-site hopping bound gives \(H_a\ge m\sum_e Q_e\), and the reference product state is the unique finite-volume ground state. The one-excitation sector is invariant and has dispersion \(m+4\mathcal D a^{-2}\sum_i\sin^2(q_i a/2)\). Choose the cutoff independently so \(m+\mathcal D k^2<E_{\rm cut}\). The curvature test tangent has support at \(0\) and \(\pm k\hat z\) and lies in the chosen spectral window on sufficiently fine commensurate boxes. Its norm per physical volume has a finite, nonzero continuum limit along the stated bond regulator path. The tangent specifies initial data. [Hamiltonian and regulator normalization](roadmap/01_theory_foundations.md#dynamical-admissibility-of-the-nonuniform-bond-perturbation)

## 4. Result, scope and reproduction

The positive-hopping realization fails the independently normalized Einstein area-response filter on the admitted cosine perturbation. The result concerns this bond family, this generator, and the fixed-volume Einstein target. The same-gauge gravitational collar matching and the fully coupled physical clock are separate open tests. Run the geometric and spectral controls from the repository root.

```sh
python3 -B experiments/curved_ball_entropy_filter.py
python3 -B experiments/low_energy_curved_ball.py
```
