# Relational position and emergent geometry

[Roadmap index](../../roadmap.md)

This companion program turns the position discussion into tests of observables, geometry, and dynamics. Its first benchmark extends the existing clock-chain calculation with a spatial reference system. The source-free ADM and constrained boundary calculations retain their priorities. A model that reaches the gravitational comparison must satisfy the existing [entropy-response filter](05_joint_response.md#entropy-response-filter) and [joint response checks](05_joint_response.md#joint-response-checks).

## Relational localization and the physical region

🟢 [Done] Compare a noisy spatial readout and its moving interval in the laboratory and measured-rod coordinates of the [Gaussian clock chain](04_benchmarks_and_open_problems.md#companion-lattice-benchmarks-from-the-research-review). The ruler is a trapped quantum origin \(R\) in a separate sector with a position probe \(P\). The laboratory instrument reads \(Y=R+\xi_R\) and \(D=P-R+\xi_D\), with independent Gaussian noises of standard deviations \(0.06\) and \(0.04\). In the rod coordinates the marker position map is \((R,P)\mapsto(R,u=P-R)\), with the inverse transpose applied to the momenta. The same instrument reads \(Y\) and \(u+\xi_D\). The uncoupled marker pair also gives an analytic conditional probability control. [Quantum reference frames](https://arxiv.org/abs/1712.07207)

### Moving-interval benchmark

Use the zero-reading conditional-mean clock slice of the propagating clock. The matter-clock vacuum has zero means on this slice, and the position covariance conditioned on the clock readout is the Gaussian Schur complement. The physical clock smearing has support width \(0.5\) and noise variance \(0.1\). For each realized spatial record \(y\), compare \([y,y+1)\) and \([y+0.5,y+1.5)\) on the same periodic ring. The laboratory calculation conditions the whole matter covariance and then restricts it to the moving sites. The rod calculation uses \(x'=x-y\), translates the clock smearing center to \(-y\), and conditions the selected covariance using the reordered prior and clock instrument. A lattice permutation and an unsnapped subcell offset implement this spatial change of coordinates. Periodic regions that cross the coordinate origin retain the same oriented site order. Reproduce with `python3 -B experiments/free_boson_clock_rod.py`.

Integrate the Gaussian probability of each record cell exactly. Both interval widths and their relative displacement are integer multiples of the mesh spacing, so the site masks are constant within each open cell. Taking the expectation of the branch entropies gives the record-conditioned von Neumann observable. To erase the spatial record, first identify each branch with the interval algebra ordered from its first site, then sum the two-copy overlaps of all Gaussian branches to obtain the mixture's second Rényi entropy. The overlap for zero-mean covariances \(V_i,V_j\) is \(\det(V_i+V_j)^{-1/2}\) in the convention where the vacuum variance of a unit-frequency oscillator is \(1/2\). The pointwise position CDF here is that of the noisy relative position \(D\) at fixed \(Y\). The boundary CDF compares the first selected site's position on the unwrapped grid with the continuous recorded origin. [Gaussian conditioning and symplectic conventions](https://arxiv.org/abs/1110.3234)

In the periodic box \(L=8\), differentiate the moved-minus-initial entropy with respect to the smooth mass-squared source using half-step \(0.005\). Each row gives the response reproduced in both frames.

| Lattice spacing | Record-conditioned von Neumann | Spatial-record-erased Rényi 2 | Boundary CDF distance |
| --- | ---: | ---: | ---: |
| \(1/16\) | 0.0255478094 | 0.0192566911 | 0.155351 |
| \(1/32\) | 0.0257659788 | 0.0200305824 | 0.078959 |
| \(1/64\) | 0.0258310606 | 0.0204218999 | 0.039612 |
| \(1/128\) | 0.0258501153 | 0.0206188806 | 0.019815 |

The largest between-frame conditional position CDF difference is \(1.0\times10^{-15}\). The largest absolute difference of the von Neumann response over individual record cells is \(6.7\times10^{-11}\), and the frame difference of the erased response is below \(2\times10^{-9}\). Both coordinates give the same boundary CDF, and its distance from the continuous recorded origin falls approximately in proportion to the spacing. The first-site bias is \(a/2\) on the tested meshes. The omitted Gaussian tail probability is below \(2\times10^{-19}\).

Linear fits to the three finest meshes and quadratic fits to all four give finite-box continuum estimates of \(0.02588266\) and \(0.02586349\) for the conditional von Neumann response, and \(0.02081454\) and \(0.02081644\) for the erased Rényi 2 response. Their spread measures fit sensitivity. At \(a=1/64\), halving the source step changes the two estimates at that spacing by \(2.0\times10^{-8}\) and \(1.9\times10^{-8}\), respectively. Increasing the box to \(L=12\) changes them by \(2.6\times10^{-6}\) and \(3.1\times10^{-6}\). At \(a=1/128\), an interval with a fixed laboratory origin gives \(0.02327210\), which distinguishes that physical interval from the rod-selected one. The calculation uses a separate spatial reference and a specified mean clock slice. The erased entropy comparison uses the stated ordered-site identification and the second Rényi entropy.

### Dynamical rod on a nonuniform clock slice

🟢 [Done] Add a third propagating Gaussian field for the spatial reference. Its speed is \(0.7\), its mass is \(1.6\), and its stiffness mixes locally with the matter field with amplitude \(0.55\) and smooth support of half-width \(0.75\) about \(x=-0.125\). The existing matter-clock mixing has amplitude \(0.6\). Measure a clock position smeared around \(x=0.25\) and a rod position smeared around \(x=-0.125\), both with support width \(0.5\). The rod reading is calibrated by multiplying the normalized field quadrature by \(0.35\) in length units. The baseline readouts at preparation are \((-0.12,-0.13)\), with clock noise variance \(0.1\) and rod noise standard deviation \(0.06\). Each smearing and calibration is held fixed in physical units. The relative position diagnostic uses a third smeared quadrature of the matter field, around \(x=0.35\), as a probe pointer in a separate measurement calculation.

On each run solve \(8t_*(x)+\langle T(t_*(x),x)\rangle=0.96\) with the jointly conditioned state. Transport the canonical fields to this conditional-mean slice with the three-field Hamiltonian, including the position Schur complement and the momentum backaction \(W^\mathsf{T}N^{-1}W/4\) from both Gaussian measurements. Here \(W\) is the two-row meter and \(N\) is its diagonal noise covariance. The lab and record-centered descriptions each construct the meter, solve for the slice, and evolve the canonical fields. A cyclic permutation maps the stiffness and the initial normal modes to the rod chart, with the measured subcell translation retained in the coordinate and smearing profiles.

The interval has proper width \(1\) and moves by proper distance \(0.5\) from the measured rod origin along the slice. For adjacent sites use proper link length \(\sqrt{a^2-(t_{i+1}-t_i)^2}\). Interpolate each continuous endpoint between neighboring link midpoints and evaluate the weighted expectation of the four corresponding interval entropies. This expectation resolves subcell endpoint motion and defines the finite-lattice observable. Track hard site selection as a separate placement diagnostic. For the traced reference, use the unmeasured vacuum restricted to the same outcome-selected slice and intervals. Reproduce with `python3 -B experiments/free_boson_dynamical_rod.py`.

The conditional probe CDF and the repeat-readout CDF are computed for the same Gaussian relative coordinate and independent detector noise of standard deviation \(0.04\). If the intrinsic variance after the clock and rod measurements is \(v\), a first probe result has predictive variance \(v+\sigma^2\) and a second immediate result conditioned on the first has variance \(\sigma^2+v\sigma^2/(v+\sigma^2)\). The rms difference of two simultaneous readouts after averaging over the first result is \(\sqrt{2}\sigma\). This is a detector repeatability control on the preparation slice.

At fixed \(L=8\), use eight midpoint transport steps and a mass-source half-step of \(0.005\). The entries are derivatives of the moved-minus-initial von Neumann entropy.

| Lattice spacing | Clock and rod conditioned | Unmeasured trace on the same slice | Conditioned minus trace |
| --- | ---: | ---: | ---: |
| \(1/16\) | 0.0171273421 | 0.0176251475 | \(-4.97805\times10^{-4}\) |
| \(1/32\) | 0.0172320192 | 0.0177259937 | \(-4.93974\times10^{-4}\) |
| \(1/64\) | 0.0172609693 | 0.0177549012 | \(-4.93932\times10^{-4}\) |
| \(1/128\) | 0.0172686694 | 0.0177625599 | \(-4.93891\times10^{-4}\) |

Both frames recover the same ordered sites and interpolation weights. Over these meshes the largest response discrepancy is \(2.9\times10^{-11}\) and the largest probe CDF discrepancy is \(4.5\times10^{-16}\). The clock slice spans about \(0.01486\) in time at the finest spacing, and the maximum link tilt is about \(0.035\). The projected canonical bracket differs from the standard symplectic form by at most \(7.3\times10^{-13}\). At the finest spacing the intrinsic probe variance is \(0.02283\) and the repeat predictive variance is \(0.003095\). The rms difference of immediate readouts is \(0.05657\).

Linear fits to the three finest meshes and quadratic fits to all four give gaps of \(-4.93869\times10^{-4}\) and \(-4.94487\times10^{-4}\). These are finite-box estimates for the fixed record and the interpolated interval prescription. The hard-cut response shows substantially larger placement shifts. For example, the first site remains at \(x=-0.125\) on all four meshes even though the physical origin is \(-0.13\). At \(a=1/128\) the interpolated conditioned response differs from the hard-cut value by \(-5.46\times10^{-5}\). An independent spacing of \(1/94\) shifts the first site to \(-12/94\). Its interpolated gap is \(-4.93899\times10^{-4}\), within \(2.3\times10^{-8}\) of both fits evaluated at that spacing. The conditioned response agrees with both fits within \(1.7\times10^{-7}\), while its hard-cut value shifts by \(-1.62\times10^{-4}\) relative to interpolation. Reproduce the held-out grid with `PYTHONPATH=experiments python3 -B -c 'from free_boson_dynamical_rod import response; print(response(1/94))'`.

At \(a=1/64\), refining the transport from 8 to 32 midpoint steps changes the gap by \(2.8\times10^{-9}\). The largest change in either response is \(1.3\times10^{-7}\). Halving the source step changes the gap by \(4.4\times10^{-10}\), and increasing the box from \(L=8\) to \(L=12\) changes it by \(5.4\times10^{-8}\). The inherited two-field transport matches the original implementation exactly in a separate tilted-slice replay. Direct constant-time matrix evolution checks the three-field transport, and a tilted piecewise-linear slice with known proper lengths checks the endpoint interpolation.

Doubling the rod noise standard deviation and doubling the clock noise variance in separate runs at \(a=1/64\) give gaps of \(-4.100\times10^{-4}\) and \(-4.308\times10^{-4}\). With the rod readout changed to \(+0.21\), the gap is \(-4.910\times10^{-4}\). Removing only the matter-rod coupling leaves a gap of \(-2.235\times10^{-4}\), and removing both couplings gives zero gap. Each control agrees between frames within \(7\times10^{-11}\) in the entropy response.

### Averaging and erasing the coupled records

🟢 [Done] Certify the spacelike domain, average the branch entropies, and compare record-erased density operators on a common canonical interval algebra. Reproduce the four-mode continuum study with `python3 -B experiments/free_boson_rod_records.py`.

For each source sign use the same two Gaussian instruments as in the fixed-record calculation. Write the outcome as \(y=C^{1/2}z\), with \(C=W V_{qq}W^\mathsf{T}+N\), a lower triangular factor for \(C^{1/2}\), and \(z\) a standard two-dimensional normal. The source changes the Born covariance and each sign uses its own Born weights. The retained domain \(|z|\leq8\) has exact omitted probability \(\delta=\exp(-32)\). Use the clock background rate \(64\) and target \(64\times0.12\). This retains the central time of the fixed-record benchmark and allows a uniform future spacelike certificate over the disk.

Let \(b_i(t)\) be the two-vector multiplying \(z\) in the conditional mean clock field at site \(i\). Bound \(|b_i(t)\cdot z|\), \(|\dot b_i(t)\cdot z|\), and \(|(b_{i+1}(t)-b_i(t))\cdot z|/a\) by \(A,B,D\), respectively. Taking the absolute spectral sum with the two-vector norm of each posterior modal coefficient gives bounds at all times, including between quadrature nodes. The root is unique if \(B<64\), lies in \([0.12-A/64,0.12+A/64]\), and its link tilt is at most \(D/(64-B)\). The link bound follows by comparing adjacent root equations at the same time and using the lower time derivative bound \(64-B\).

Identify the two proper intervals across records using canonical proper-distance modes. On each interval take \(\sin^2(\pi s)\sin(j\pi s)\) for fractional proper distance \(0<s<1\). Form lattice rows with the proper-length quadrature weights and orthonormalize them in order with a Cholesky solve. Applying the same rows to positions and momenta preserves their canonical brackets, and adding modes preserves the earlier rows. The reference time evolution to \(t=0.12\) uses exact normal-mode propagation, followed by midpoint transport for the relative tilt. Compute both the Gaussian branch mean and the full covariance with the two-meter momentum disturbance.

The record-conditioned von Neumann observable averages branch entropies with Born weights. For record erasure instead sum the Gaussian cross overlaps

$$
P=\sum_{ij}p_i p_j\frac{\exp[-(m_i-m_j)^\mathsf{T}(V_i+V_j)^{-1}(m_i-m_j)/2]}{\sqrt{\det(V_i+V_j)}} .
$$

Compute \(-\log P\) in each interval before taking the difference and the centered source derivative. In the traced comparison use the unmeasured matter covariance on each matched outcome-selected interval and clock surface, and mix it with the same Born weights. Frame agreement is checked for the canonical Gaussian means, covariances, and both responses. [Gaussian overlap conventions](https://arxiv.org/abs/1507.01941)

For any normalized completion of the omitted tail the full purity obeys \((1-\delta)^2 P\leq P_{\rm full}\leq (1-\delta)^2 P+2\delta-\delta^2\). Propagate the resulting logarithmic bounds through both intervals, source signs and preparations. For the branch-averaged von Neumann entropy specify a flat preparation-slice fallback for the omitted records. The conditional covariance of that fallback has a uniform bound from the vacuum frequencies and the instrument momentum disturbance. Its means can be unbounded without affecting branch entropy. The von Neumann bound applies to this stated fallback. Check quadrature error separately by refining the Gaussian rules inside the certified disk.

At \(L=8\), the retained disk is enclosed by \(0.0416<t_*<0.1984\) and \(|\Delta t_*|/a<0.42\) on the four-mode production grids. The guaranteed radius from these inequalities is at least \(12.25\) at rate \(64\). At the original rate \(8\), the radius is about \(1.53\). On the disk \(|z|\leq3\), the rate-eight clock is monotone, so a clock value above the target at preparation at even one site rules out a future surface. The largest site standard deviation of the conditional mean at preparation gives this event's one-sided normal probability. Subtracting the probability outside the radius-three disk gives a lower bound of \(0.03978\) for failure at \(a=1/32\) for both source signs. The rate choice therefore affects the future-slice domain.

The rate-64 omitted probability is \(1.2664\times10^{-14}\). For source half-step \(0.005\), the estimated tail allowance for the four-mode gap is \(2.03\times10^{-11}\) for erased Rényi 2 and at most \(2.15\times10^{-10}\) for branch-averaged von Neumann entropy on these grids.

The table reports the derivative of the moved-minus-initial entropy for the record ensemble. The gap is the measured preparation minus the matched unmeasured trace.

| Spacing | Averaged von Neumann gap | Erased Rényi 2 measured | Erased Rényi 2 traced | Erased Rényi 2 gap |
| --- | ---: | ---: | ---: | ---: |
| \(1/16\) | \(-4.73979\times10^{-4}\) | 0.021143675 | 0.021157902 | \(-1.42275\times10^{-5}\) |
| \(1/24\) | \(-4.71308\times10^{-4}\) | 0.021238107 | 0.021252256 | \(-1.41496\times10^{-5}\) |
| \(1/32\) | \(-4.70769\times10^{-4}\) | 0.021269643 | 0.021283795 | \(-1.41514\times10^{-5}\) |
| \(1/48\) | \(-4.70784\times10^{-4}\) | 0.021291112 | 0.021305292 | \(-1.41799\times10^{-5}\) |
| \(1/64\), order 12 holdout | \(-4.70803\times10^{-4}\) | 0.021298698 | 0.021312889 | \(-1.41908\times10^{-5}\) |

The four-mode frame differences are below \(10^{-11}\) in the tabulated responses and \(4.1\times10^{-14}\) in the branch means and covariances. Linear and quadratic fits in \(a\) and a linear fit in \(a^2\) to the first four grids give erased gaps from \(-1.432\times10^{-5}\) to \(-1.414\times10^{-5}\) at fixed box size. The averaged von Neumann gap fits range from \(-4.725\times10^{-4}\) to \(-4.699\times10^{-4}\). These ranges measure fit sensitivity. The held-out grid uses `python3 -B experiments/free_boson_rod_records.py --spacings 64 --hermite 12`.

At \(a=1/16\), independent 12-by-24 polar quadrature and order-12 tensor Hermite quadrature shift the order-10 Hermite erased gap by \(1.2\times10^{-9}\) and \(2.2\times10^{-9}\), respectively. The coarse 7-by-16 polar rule shifts it by about \(5.1\times10^{-6}\). At \(a=1/24\), the order-12 Hermite, doubled midpoint, halved source, and \(L=12\) checks change the erased gap by \(1.7\times10^{-9}\), \(3.8\times10^{-11}\), \(3.8\times10^{-11}\), and \(8.6\times10^{-9}\), respectively. The estimates isolate quadrature and cutoff effects from the record tail. Removing both couplings gives a zero gap in the decoupling test.

With eight smooth modes the erased gaps on the \(1/16,1/24,1/32,1/48\) grids are \(-1.9612,-1.9513,-1.9519,-1.9559\), in units of \(10^{-5}\). On the finest of these grids the two frames agree with order-12 Hermite quadrature. Keeping twelve smooth modes gives \(-2.1711\times10^{-5}\) at \(a=1/16\). Thus the nonzero sign persists on the tested fixed-rank algebras, with a magnitude that depends on the mode rank.

In untapered tests with \(a^{-1}-1\) modes per interval, the erased gap at Hermite order 10 ranges from \(-2.17\times10^{-5}\) to \(-3.12\times10^{-5}\) over the \(1/16,1/24,1/32,1/40\) grids. The two frames agree in the \(1/16\) and \(1/32\) tests. At \(1/24\), changing the Hermite order from 10 to 12 shifts the gap by \(5.8\times10^{-6}\). A common full-algebra continuum coefficient still requires tighter quadrature of the high-mode endpoint dependence and control of the last lattice modes. Reproduce a rank-growing check with `python3 -B experiments/free_boson_rod_records.py --spacings 32 --count 31 --taper 0`.

### Endpoint quadrature and increasing mode rank

Rotate the standardized record axes so that one axis is the physical rod reading divided by its standard deviation. At each node on the independent clock axis, integrate the rod variable inside the same certified radius-eight disk. Split the central rod range wherever any of the four proper endpoints crosses a lattice site. Locate each split by iterating the inverse proper-length map on the clock surface generated by that trial rod reading. Monitor the residual of this iteration. Integrate each panel with Gauss–Legendre nodes and its exact normal probability. Short panels between nearby crossings use a separately adjustable order, and the two outer panels retain the rest of the disk probability. [Gaussian quadrature](https://dlmf.nist.gov/3.5)

Precompute the spectral Taylor coefficients of the conditional clock mean around the common central time. If \(h\) is the certified half-width of the clock time band and \(A\) bounds the clock mean, truncation at degree \(p\) changes the clock equation by at most \(A(\omega_{\max}h)^{p+1}/(p+1)!\). Dividing by the lower time-derivative bound gives a clock-root truncation allowance. At \(a=1/32\), the bound is \(3.41\times10^{-17}\) before roundoff. A 40-record audit against direct spectral evolution gives a largest root difference of \(8.4\times10^{-17}\), with about 34 times less CPU time in the root solver. Each response calculation also audits one direct spectral root for each source sign.

Organize the canonical proper-distance rows in increasing mode order. The Cholesky construction preserves the lower-rank algebra within a higher-rank calculation. Compute multiple ranks from the same propagated covariance and the same records. For each rank, use the identical cutoff and interval map for the measured and traced ensembles, so the entropy subtraction compares their purities through \(-\log(P_{\rm measured}/P_{\rm traced})\). Compare fixed physical rank across lattices before increasing rank. Compare separately with the untapered sequence of \(a^{-1}-1\) modes to expose sensitivity to the last lattice modes. Evaluate purity with batched Gaussian pair overlaps and compare against the scalar implementation.

With the same smooth taper and fixed mode ranks, the erased Rényi 2 response gaps, in units of \(10^{-5}\), are as follows.

| Spacing | 8 modes | 12 modes | 16 modes |
| --- | ---: | ---: | ---: |
| \(1/24\) | -1.95082 | -2.16606 | -2.28278 |
| \(1/32\) | -1.95216 | -2.16797 | -2.28188 |
| \(1/48\) | -1.95585 | -2.17246 | -2.28742 |
| \(1/64\) | -1.95729 | -2.17422 | -2.28948 |

With the existing order-12 Hermite rule and \(L=8\), the 12-mode extrapolations range from \(-2.184\times10^{-5}\) to \(-2.175\times10^{-5}\), and the 16-mode extrapolations range from \(-2.307\times10^{-5}\) to \(-2.289\times10^{-5}\). The fit spread comes from linear fits in \(a\) and \(a^2\) and a quadratic fit in \(a\). Raising the Hermite order from 12 to 16 at \(a=1/24\) changes the 16-mode erased gap by \(1.9\times10^{-8}\). Independently translating the calculation into the rod chart at \(a=1/48\) changes that gap by \(2.3\times10^{-14}\). Reproduce the fixed-rank series with `python3 -B experiments/free_boson_rod_records.py --spacings 24 32 48 64 --count 16 --ranks 8 12 --hermite 12 --lab-only`.

For the untapered \(a^{-1}-1\) mode sequence, the endpoint rule starts with clock order 4, regular rod order 2, and narrow-panel order 1. At \(a=1/16\) its 476 nodes give an erased gap of \(-2.58283\times10^{-5}\) in both coordinate frames. Refinement to orders \((6,3,2)\), with 1,284 nodes, gives \(-2.57433\times10^{-5}\). The shift \(8.5\times10^{-8}\) is smaller than the \(7.1\times10^{-6}\) difference between the earlier unsplit order-8 and order-10 Hermite results at this spacing. Reproduce with `python3 -B experiments/free_boson_rod_records.py --spacings 16 --count 15 --taper 0 --split 6 3 2 --lab-only`.

At \(a=1/24\) the 23-mode gap is \(-2.6322968\times10^{-5}\) at the starting orders (684 nodes) and \(-2.6322842\times10^{-5}\) at orders \((6,2,1)\) (1,026 nodes). This checks the clock order at fixed rod orders, with a gap change of \(1.27\times10^{-10}\). The largest endpoint residual in those runs is \(9\times10^{-16}\) in spatial units. The initial 31-mode run at \(a=1/32\) stopped during the pair-overlap calculation. The completed run and rod-order checks are recorded below. Reproduce the independent clock-order check with `python3 -B experiments/free_boson_rod_records.py --spacings 24 --count 23 --taper 0 --split 6 2 1 --lab-only`.

### Overlap bounds and the final lattice modes

Use the positivity of the Hilbert–Schmidt Gram matrix \(K_{ij}=\operatorname{Tr}(\rho_i\rho_j)\). With a partial pivoted Cholesky factor \(L\), let \(R=K-LL^\mathsf{T}\). Since \(R\) is positive semidefinite, \(|R_{ij}|\leq\sqrt{R_{ii}R_{jj}}\). For normalized positive quadrature weights \(w\), the mixture purity therefore lies between

$$
\|L^\mathsf{T}w\|^2
\quad\text{and}\quad
\|L^\mathsf{T}w\|^2+\left(\sum_i w_i\sqrt{R_{ii}}\right)^2 .
$$

Evaluate only the pivot columns until the logarithmic bounds meet the requested width. Use a floating-point allowance and fall back to the full pair sum when the residual test fails or the target is too tight at the rank cap. The exact fallback reuses pairs already evaluated in pivot columns and sums the remaining block. Propagate the logarithmic half-width through the two intervals, two source signs and two preparations. Record-pair error and the previously controlled record tail enter separately. [Pivoted Cholesky approximation of positive kernels](https://edoc.unibas.ch/entities/publication/d4eba30a-9b48-45ca-a4cb-915bfe3a83ec)

For an independent interval identification, apply symmetric polar orthogonalization to the same unnormalized ordered sine profiles. If the Gram matrix is \(G=LL^\mathsf{T}\), the orthogonal change from Cholesky to polar rows is \(G^{-1/2}L\). At each fixed record the resulting canonical modes span the same subalgebra as the Cholesky modes. The orthogonal change of coordinates can depend on the record, so erasing the record can give a different mixture even though each branch entropy is invariant. Comparing the two pullbacks at increasing rank tests this distinction.

At fixed rank, the Gram matrix of the sampled profiles tends to the same continuum proper-distance integral for every record with a regular spacelike slice. The associated orthogonal rotation then tends to a record-independent map. This argument gives no uniform control when the rank grows in proportion to \(a^{-1}\), since the highest modes oscillate on the lattice scale.

With the 15-mode, 476-node record ensemble at \(a=1/16\), the overlap approximation changes the independently calculated direct gap by \(3.75\times10^{-10}\), inside the propagated \(3.24\times10^{-9}\) half-width. The two signs together require 458,626 overlap evaluations compared with 908,208 for the direct sum. The strict tolerance used in the 31-mode run triggers most direct fallbacks. The original implementation of the fallback used 99 percent of the direct count on that run. Large-rank speedup remains dependent on the kernel spectrum and the requested error tolerance.

At \(a=1/24\) and 23 modes, increasing the rod orders from \((2,1)\) to \((3,2)\) while keeping clock order six changes the gap from \(-2.6322842\times10^{-5}\) to \(-2.6145619\times10^{-5}\). The \(1.77\times10^{-7}\) shift exceeds the overlap allowance \(1.0\times10^{-9}\). At \(a=1/32\), clock and rod orders \((6,2,1)\) with 1,326 nodes give \(-2.6658272\times10^{-5}\) for 31 modes. The laboratory and rod frames agree to \(3.4\times10^{-14}\) in the gap. This run completes the third near-cutoff spacing. The overlap and omitted-record allowances there are \(9.95\times10^{-10}\) and \(2.21\times10^{-11}\), respectively. These allowances are separate from quadrature error. Reproduce the laboratory calculation with `python3 -B experiments/free_boson_rod_records.py --spacings 32 --count 31 --taper 0 --split 6 2 1 --purity-tol 5e-12 --lab-only`.

At \(a=1/24\), using rod orders \((4,2)\) gives \(-2.6521067\times10^{-5}\). Switching only the two exterior panels from order three to order four, while retaining the central orders \((3,2)\), gives \(-2.6145735\times10^{-5}\). The exterior-only shift is within the combined \(4.9\times10^{-9}\) overlap allowance. Holding the exterior order at four leaves a resolved central-panel change of \(3.75\times10^{-7}\). The sign survives these refinements, and the central rod rule still needs convergence. Reproduce the exterior check with `python3 -B experiments/free_boson_rod_records.py --spacings 24 --count 23 --taper 0 --split 6 3 2 --exterior-order 4 --purity-tol 1e-11 --lab-only`.

Compare both interval identifications with the same source, record rule \((4,2,1)\), and box \(L=8\). These are erased Rényi 2 gaps in units of \(10^{-5}\).

| Spacing | Mode count | Cholesky | Polar |
| --- | ---: | ---: | ---: |
| \(1/16\) | 15 | -2.58283 | -2.54572 |
| \(1/24\) | 23 | -2.63230 | -2.58625 |
| \(1/32\) | 31 | -2.66585 | -2.61392 |

Both identifications give negative gaps at all three spacings. Linear fits in \(a\) and \(a^2\) give descriptive intercepts of \(-2.7451\times10^{-5}\) and \(-2.6868\times10^{-5}\) for Cholesky, and \(-2.6789\times10^{-5}\) and \(-2.6311\times10^{-5}\) for polar. These fits combine the lattice and rank limits and use a common finite quadrature order. On the finest grid the map difference is \(5.19\times10^{-7}\). In the same Cholesky calculation, excluding the last interval mode gives \(-2.6374564\times10^{-5}\). The last mode changes the gap by \(-2.84\times10^{-7}\), with a combined overlap allowance below \(7.8\times10^{-9}\). Changing the clock order from four to six changes the 31-mode result by \(1.9\times10^{-10}\), within that numerical allowance. Reproduce the last-mode comparison with `python3 -B experiments/free_boson_rod_records.py --spacings 32 --count 31 --taper 0 --split 4 2 1 --ranks 30 --purity-tol 1e-11 --lab-only`.

### Central subdivisions and endpoint phase

Keep the proper-endpoint crossings, the narrow panels, and the exterior rule fixed. Split each regular central parent panel into equal parts at fixed Gauss order, and weight each subpanel by its own exact Gaussian probability. This gives a separate panel-width refinement from the earlier changes in Gauss order. The sum of the child weights is the exact parent probability. Use `--central-parts` with `--split` to reproduce the composite rule. [Composite Gauss quadrature conventions](https://dlmf.nist.gov/3.5)

A flat-slice control explains why rank growth needs an independent check. Sample the untapered modes \(\sqrt{2/N}\sin(\pi j(k+\theta)/N)\) for sites \(k=0,\ldots,N-1\) and modes \(j=1,\ldots,N-1\), with \(0<\theta<1\). The Gram matrix is \(G_{ij}=S_N(i-j)-S_N(i+j)\), where \(S_N\) is the mean cosine over those sites. The finite geometric sum gives \(S_N(0)=1\), vanishing nonzero even entries for \(|\ell|<2N\), and

$$
 S_N(\ell)=-\frac{\sin[\pi\ell(\theta-1/2)/N]}
                 {N\sin(\pi\ell/(2N))}
 \qquad(\ell\ \text{odd}).
$$

At half-cell placement the Gram matrix is exactly the identity. The uppermost pair obeys \(G_{N-1,N-2}\to-2\sin(2\pi\theta)/(3\pi)\). At quarter-cell placement it runs from \(-0.19847\) at \(N=36\) to \(-0.21123\) at \(N=512\), approaching \(-0.21221\). This is finite phase sensitivity in the highest modes even on a flat slice. For ranks \(m\leq N/2\), the same formula yields \(\|G-I\|_F\leq \pi m/N\). Sublinear rank growth therefore suppresses this Gram sensitivity on the flat control. A response bound for the growing algebra also requires uniform control of the reduced states.

As a fixed-rank comparison with the dynamical rod, retain six untapered modes and use order-12 Hermite quadrature in both maps. The absolute polar-minus-Cholesky gap decreases from \(9.23\times10^{-9}\) at \(a=1/24\) to \(1.40\times10^{-9}\) at \(a=1/36\). This comparison holds the rank fixed and matches the record nodes between the maps. It measures the map difference at the chosen quadrature.

The fourth near-cutoff spacing is \(a=1/36\) with 35 modes at \(L=8\). With the common starting rule \((4,2,1)\) and 1,004 nodes, the two erased gaps are \(-2.6810586\times10^{-5}\) for Cholesky and \(-2.6268313\times10^{-5}\) for polar. The difference is \(5.4227\times10^{-7}\) with combined overlap allowance \(1.56\times10^{-8}\). At the same rule the four spacings give negative intercepts under linear fits in \(a\) and \(a^2\). The respective ranges are \([-2.754,-2.695]\times10^{-5}\) and \([-2.687,-2.638]\times10^{-5}\). Held-out residuals at \(a=1/36\) from the three earlier grids range from \(7.56\times10^{-8}\) to \(1.52\times10^{-7}\) in magnitude. These descriptive fits retain possible quadrature and cutoff errors. Reproduce with `python3 -B experiments/free_boson_rod_records.py --spacings 36 --count 35 --taper 0 --split 4 2 1 --purity-tol 2e-11 --lab-only` and repeat with `--interval-map polar`.

At \(a=1/24\) with 23 modes, splitting each regular central panel in two at Gauss order two gives \(-2.6274589\times10^{-5}\). The earlier unsplit order-four rule gives \(-2.6521067\times10^{-5}\) with the same 2,052 total nodes and the same clock, narrow-panel and exterior rules. The difference \(2.46\times10^{-7}\) exceeds the combined overlap allowance \(9.8\times10^{-9}\), so the allocation of nodes within central panels matters at fixed total count. Three parts give \(-2.6443149\times10^{-5}\) with 2,460 nodes. The two-part to three-part change is \(1.69\times10^{-7}\) in magnitude, with combined overlap allowance \(1.18\times10^{-8}\). These refinements preserve the negative sign and resolve a remaining central quadrature dependence. Reproduce with `python3 -B experiments/free_boson_rod_records.py --spacings 24 --count 23 --taper 0 --split 6 2 2 --central-parts 2 --exterior-order 4 --purity-tol 2e-11 --lab-only` and repeat with `--central-parts 3`.

At \(a=1/36\), bisecting the regular central panels while holding the other rules fixed raises the count from 1,004 to 1,404 nodes. The Cholesky and polar gaps become \(-2.6702205\times10^{-5}\) and \(-2.6497794\times10^{-5}\). Both computations use the full overlap sum, with a combined omitted-record allowance below \(4.6\times10^{-11}\). Their difference shrinks from \(5.42\times10^{-7}\) to \(2.04\times10^{-7}\). This shift limits the precision of any map-specific continuum intercept inferred from the coarser four-grid series. The 35-mode gap remains negative in both tested maps and subdivisions. A common full-algebra coefficient remains unresolved. For reproduction add `--central-parts 2 --exterior-order 2` to the \(a=1/36\) commands above.

### Matched cutoffs and sublinear rank

The proper-length quadrature extends the mode-alignment control to nonuniform spacelike clock slices. On each unit interval let \(f_j(s)=\sqrt{2}\sin(\pi j s)\), and set \(g=f_if_j\) to zero outside the interval. Both \(g\) and its first derivative are continuous at the endpoints. The squared row weights in the code give the composite trapezoidal rule for \(g\) on the proper-length mesh. A link has proper length at most \(a\). The trapezoidal error kernel on a link of length \(h\) is bounded by \(h^2/8\), so the error in the normalized Gram matrix satisfies

$$
 |G_{ij}-\delta_{ij}|\leq\frac{a^2}{8}\|g''\|_1
 \leq\frac{\pi^2 a^2}{4}(i^2+j^2),
 \qquad
 \|G-I\|_F\leq \frac{\pi^2}{2}a^2m^3.
$$

This bound is uniform over the spacelike record set even when proper interval endpoints fall between sites. In particular, \(a^2m^3\to0\) is sufficient for Gram alignment. To control the map itself, differentiate \(G(s)=LL^\mathsf{T}=I+s(G-I)\). The strictly lower part and half diagonal of \(L^{-1}(G-I)L^{-\mathsf{T}}\) give \(L^{-1}L'\). When \(\|G-I\|_F\to0\), the singular values of \(L\) stay uniformly bounded away from zero and this formula yields \(\|L-I\|_F=O(\|G-I\|_F)\). The polar rotation \(G^{-1/2}L\) then approaches identity at the same order. The limit of the erased entropy response also requires uniform bounds on the growing reduced states. [Trapezoidal quadrature conventions](https://dlmf.nist.gov/3.5)

For the three-grid path \(m=\lfloor1.5\sqrt{1/a}\rfloor\), an audit of 48 records at radii 1, 3 and 7.8 gives maximum Gram defects \(0.01069,0.002816,0.001125\) for \((1/a,m)=(16,6),(36,9),(64,12)\). The corresponding maximum Frobenius changes from the identity of the orthogonal map are \(0.005348,0.001408,0.000563\). These are sampled maxima across both intervals. The analytical allowance is uniform and deliberately larger.

The paired computation uses one propagation and one set of records. A singular value factorization of the leading Cholesky factor supplies the polar rotation separately at each retained rank. Apply that orthogonal rotation to both canonical position and momentum rows of the same conditional and traced covariances. In particular, the polar map at a lower rank uses its own leading factor. A test compares this replay directly with constructing and propagating the polar rows at each rank. Use `--compare-polar` with `--ranks`.

The signed-source quadrature also has an independent node control. Build endpoint panels at zero source and retain the clock and normalized rod coordinates of those nodes for both source signs. Rotate them into each sign's whitened disk and propagate using that sign's covariance. This keeps the reference probability weights while permitting the physical records and slice to vary with the source. At \(a=1/24\) and 23 modes with rule \((4,2,1)\), this yields \(-2.6391676\times10^{-5}\), compared with \(-2.6322968\times10^{-5}\) from separate endpoint grids. The change \(6.87\times10^{-8}\) exceeds the overlap allowance and is a finite quadrature effect. The crossing residual reported by the shared rule belongs to its zero-source reference panels. Reproduce with `python3 -B experiments/free_boson_rod_records.py --spacings 24 --count 23 --taper 0 --split 4 2 1 --shared-record-grid --purity-tol 1e-11 --lab-only`.

For the matched-cutoff series keep the proper interval width at 1, the displacement at 0.5, the box length at 8, and the centered source half-step at 0.005. Use untapered modes, two canonical midpoint steps, and the endpoint rule with clock order 4, regular rod order 2 and narrow-panel order 1. Denote the record-erased Rényi 2 response minus the matched trace response by \(\Delta_2(a,m)\). Compare at each fixed \(m\) before following the increasing-rank sequence. The omitted-record tail allowance for this series is separate from the positive-kernel pair-overlap allowance and from the shifts observed under panel refinement.

Without endpoint splitting, the Hermite-12, Hermite-16 and radial-angular rules differ by up to \(2.10\times10^{-6}\) at \((1/a,m)=(16,6)\) and \(1.01\times10^{-6}\) at \((36,9)\). At \((16,6)\), bisecting the regular central panels of the endpoint rule raises the node count from 476 to 652. A full pair sum gives corresponding shifts of \(7.69\times10^{-9}\) for Cholesky and \(8.14\times10^{-9}\) for polar. It resolves finite map differences of \(6.53\times10^{-10}\) on the first rule and \(2.07\times10^{-10}\) on the bisected rule, with an omitted-record allowance of \(2.03\times10^{-11}\) for either gap. At \((36,9)\), bisection raises the node count from 1,004 to 1,404 with shifts of \(2.19\times10^{-9}\) and \(2.32\times10^{-9}\). At that spacing increasing the cutoff from six to nine modes changes the gap by \(1.35\times10^{-6}\).

| \(1/a\) | Retained modes \(m\) | Cholesky \(10^5\Delta_2\) | Polar \(10^5\Delta_2\) | Absolute map difference |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 6 | -2.289998 | -2.289943 | \(5.54\times10^{-10}\) |
| 36 | 6 | -2.274367 | -2.274368 | \(9.60\times10^{-12}\) |
| 36 | 9 | -2.409299 | -2.409284 | \(1.49\times10^{-10}\) |
| 36 | 12 | -2.469431 | -2.469412 | \(1.98\times10^{-10}\) |
| 64 | 6 | -2.275187 | -2.275189 | \(2.25\times10^{-11}\) |
| 64 | 9 | -2.410723 | -2.410720 | \(3.15\times10^{-11}\) |
| 64 | 12 | -2.471445 | -2.471453 | \(8.08\times10^{-11}\) |

The table uses the single-part central rule in the laboratory frame. The combined pair-overlap allowance for a map comparison is between \(6.5\times10^{-9}\) and \(7.4\times10^{-9}\). The listed map differences are unresolved at that accuracy. At fixed rank the Cholesky estimates at \(a=1/36\) and \(1/64\) differ by \(8.19\times10^{-9}\), \(1.42\times10^{-8}\), and \(2.01\times10^{-8}\) for six, nine, and twelve modes. On the same \(a=1/64\) grid, increasing the rank from nine to twelve shifts the gap by \(6.07\times10^{-7}\). The negative gaps are stable under the tested changes. The increasing-rank sequence still varies with rank, and its limit remains open.

At \(a=1/64\) bisection increases the record count from 1,764 to 2,468. Across all three ranks and both maps the largest observed shift is \(8.75\times10^{-10}\), within the combined pair-overlap allowances of up to \(7.61\times10^{-9}\) for the comparison between quadratures. The refined 12-mode gaps are \(-2.471532805\times10^{-5}\) in Cholesky coordinates and \(-2.471533738\times10^{-5}\) in polar coordinates. The refined nine-to-twelve-mode change in Cholesky coordinates is \(6.08\times10^{-7}\).

The earlier 35-mode run on the \(a=1/36\) grid used the same single-part rule. Its gap differs from the 12-mode row by \(2.12\times10^{-6}\) in Cholesky coordinates and \(1.57\times10^{-6}\) in polar coordinates. This comparison fixes the grid and physical source while changing the retained algebra. The bounds on geometric alignment apply only to sequences with \(a^2m^3\to0\).

Reproduce the paired fixed-rank comparison for the two finest spacings with `python3 -B experiments/free_boson_rod_records.py --spacings 36 64 --count 12 --ranks 6 9 --taper 0 --split 4 2 1 --compare-polar --purity-tol 5e-12 --lab-only`. At \(1/16\) use count 6 and omit `--ranks`. For the central-panel refinement add `--central-parts 2 --exterior-order 2`. At \(1/36\), the refined run uses count 9 and omits `--ranks`. Omit `--purity-tol` for the full pair sum.

The nested Cholesky coordinates give an exact expression for the increment when adding modes. For a record pair \(i,j\), write its covariance sum in retained and added coordinates as \(\left(\begin{smallmatrix}A&B\\ B^\mathsf{T}&C\end{smallmatrix}\right)\) and its mean difference as \((d_x,d_y)\). Block Gaussian elimination gives

$$
K_{m+k}(i,j)=K_m(i,j)h_{m,k}(i,j),\qquad
h_{m,k}=\frac{\exp(-u^\mathsf{T}D^{-1}u/2)}{\sqrt{\det D}},\qquad
D=C-B^\mathsf{T}A^{-1}B,\quad u=d_y-B^\mathsf{T}A^{-1}d_x.
$$

Here \(K_m\) is the overlap on the first \(m\) modes. With quadrature weights \(w_i\) and purity \(P_m=\sum_{ij}w_iw_j K_m(i,j)\), the entropy increment is \(-\log\langle h_{m,k}\rangle_{p_m}\) for \(p_m(i,j)=w_iw_j K_m(i,j)/P_m\). A control with 20 displaced four-mode Gaussians and a two-mode retained block agrees with the direct log-purity increment to \(6.7\times10^{-16}\). Each ensemble, interval and source sign supplies one such term in the centered gap. The complementary contributions require control of their signed combination as the lattice cutoff grows. A bound uniform beyond the sublinear cutoff is needed to compare its limit to the full lattice interval algebra.

### Added modes on the same record pairs

Interleave the position and momentum of each interval mode before factorizing the pair covariance sum. The first \(2m\) triangular pivots give \(\log K_m\), and the additional pivots give \(\log h_{m,k}\) directly, including the contribution of the whitened mean difference. The same quadrature weights and pair indices enter all ranks. Let \(b_m(i,j)=\log K_m^{\rm polar}(i,j)-\log K_m^{\rm Cholesky}(i,j)\) be the correction for the rank-specific polar map. The polar overlap multiplier is then \(h_{m,k}\exp(b_{m+k}-b_m)\). This includes the change of the low-mode coordinates induced by the rank-specific orthogonalization. Keeping the low modes of the larger polar basis would compute a different pair overlap. These formulas are evaluated by the full pair sum in `experiments/free_boson_rod_mode_tail.py`. The result separates each signed added-mode response from the change in that response under the polar identification.

The weighted mode samples are orthogonalized by a reduced QR factorization of their transpose. With the diagonal signs chosen positive, \(R^\mathsf{T}\) is the Cholesky factor of the Gram matrix and the sign-adjusted \(Q^\mathsf{T}\) gives the nested rows. Use the singular values of \(R\) to check numerical rank. This resolves a failure at \(a=1/16\), \(m=16\), where an endpoint panel gives a Gram eigenvalue of \(7.86\times10^{-12}\) and previously failed the relative Gram threshold. The QR calculation retains the record and checks rank before evaluating its overlap. A flat interval regression with its endpoint \(10^{-7}\) lattice spacings from a site checks both orthogonalizations at full nominal rank. Displaced Gaussian controls check the prefix factorization against separate purities, and a moving-interval control checks the source, region and ensemble signs.

For a flat interval with samples \(s_k=(k+\theta)/N\), the top sine row is proportional to \((-1)^k\sin(\pi\theta)\). As \(\theta\to0^+\), the first \(N-1\) rows approach the discrete sine basis on the columns \(k=1,\ldots,N-1\), so the last normalized Cholesky row approaches the left endpoint site direction. As \(\theta\to1^-\), it approaches the right endpoint site direction. This gives an explicit full-rank calibration for the change of the last mode near a cut crossing.

The support size on a spacelike slice can vary between records. If a proper interval has coordinate span \(\ell_x(z)\) for record \(z\), its interior site count is \(\ell_x(z)/a+O(1)\). The continuum proper-distance relation gives \(\ell_x(z)\geq W\), with a strict inequality when the clock slice has nonzero slope on a set of positive length. The number of sites above the nominal rank \(W/a\) can therefore grow under refinement. In the endpoint audit at \(a=1/64\), the 65-site sectors carry quadrature masses about \(4.12\times10^{-3}\) and \(1.39\times10^{-3}\) for the original and displaced intervals, respectively. Each other record in the audit has a 64-site support. The two canonical maps have the same mode count at a fixed rank and separately inside each site-count sector.

An independent full-site control uses the direct-sum algebra with the site count \(j\) as a classical label. Write the record mixture as \(\oplus_j p_j\rho_j\), with \(\rho_j\) normalized using the quadrature weights inside its sector. Its purity is \(\sum_j p_j^2\operatorname{Tr}\rho_j^2\), since pairs from different sectors have zero overlap. Use the same propagated branches to compare the common-rank mixture, the direct sum at common rank, and the direct sum with every supported site mode. The middle term isolates retaining the sector label. The last difference isolates the contribution of the extra site modes within their sectors. This full-site prescription retains the classical count and has its own continuum limit. In particular, \(aj\) can encode the record-dependent coordinate span even on very fine grids. The `--site-sectors` option reports both direct-sum gaps and the masses of the sectors.

Keep \(L=8\), the proper interval width 1, the displacement 0.5, the source half-step 0.005, and two midpoint transport steps. All calculations below use the laboratory frame and both interval identifications. Set \(N=1/a\). At fixed \(m=12\) with endpoint rule \((4,2,1)\) and shared signed-source nodes, the observed map differences are \(7.46\times10^{-8}\), \(4.47\times10^{-9}\), and \(7.16\times10^{-10}\) on \(N=16,24,32\). On the same \(N=24\) grid, the directly paired increment from 15 to 23 modes is \(-1.34\times10^{-6}\) for Cholesky and \(-8.86\times10^{-7}\) for polar. The map difference at 23 modes is \(4.70\times10^{-7}\).

The last nominal mode is more sensitive to the rod-record integration. At \(N=16\), the split \((4,2,1)\) rule gives a directly paired 15-to-16 change of \(-4.35\times10^{-6}\) in Cholesky coordinates and \(-3.20\times10^{-6}\) in polar coordinates. Central bisection changes these increments to \(-4.95\times10^{-6}\) and \(-3.95\times10^{-6}\). Building separate endpoint panels at the two source signs gives \(-4.16\times10^{-6}\) and \(-2.97\times10^{-6}\) on the single-part rule. The absolute map difference at \(m=16\) moves from \(1.53\times10^{-6}\) to \(1.14\times10^{-6}\) under bisection. At \(N=24\) with the same single-part rule, the nominal full gaps are \((-30.2975,-28.9061)\times10^{-6}\). The remaining map difference is \(1.39\times10^{-6}\). Its change from \(N=16\) is smaller than the shift under bisection at \(N=16\).

An independent \((4,3,2)\) rule at \(N=16\) gives nominal full gaps of \((-30.4854,-29.3372)\times10^{-6}\) and paired 15-to-16 increments of \((-4.7444,-3.6862)\times10^{-6}\). Its map difference of \(1.1482\times10^{-6}\) is close to the central-bisection result \(1.1444\times10^{-6}\). The absolute gaps differ between these two refined rules by about \(3.1\times10^{-7}\) in each map. Both refinements retain a finite map difference on this grid.

Bisection at \(N=24\) gives 956 nodes per source sign and gaps of \((-30.8998,-29.8612)\times10^{-6}\). This leaves a difference of \(1.04\times10^{-6}\), compared with \(1.14\times10^{-6}\) on the bisected \(N=16\) rule. The absolute gaps change by \(0.60\times10^{-6}\) and \(0.96\times10^{-6}\) when bisecting the panels at \(N=24\). The shift of the map difference with quadrature still exceeds its observed change between the two grids.

At \(N=32\), the single-part \((4,2,1)\) rule gives \((-30.4409,-29.1315)\times10^{-6}\) with 884 nodes. The directly paired 15-to-32 changes are \((-5.40,-4.09)\times10^{-6}\), and the map difference is \(1.31\times10^{-6}\). Descriptive fits to the three single-part nominal cutoffs give intercepts of \((-30.61,-29.51)\times10^{-6}\) with linear spacing and \((-30.46,-29.21)\times10^{-6}\) with squared spacing. Substituting the bisected values at \(N=16,24\) shifts these estimates and still leaves a fitted map difference above \(10^{-6}\). The observed split-rule difference persists on all three lattices. The record-quadrature and uniform tail tests remain necessary to determine the full-mode limit and its sign.

At \(N=32\) with the shared \((4,1,1)\) endpoint rule, fixed ranks 6, 9, 12, 15, 18, 21 and 24 give successively negative paired increments in both maps. At rank 24, the gaps are \((-25.2250,-25.2238)\times10^{-6}\). The increment from rank 21 is \((-1.455,-1.448)\times10^{-7}\), and the rank-24 map difference is \(1.20\times10^{-9}\). This resolves the falloff of the block increments below the lattice cutoff on that grid.

The full-site direct-sum control uses the shared \((4,1,1)\) rule. The table gives the Cholesky and polar gaps, respectively, in units of \(10^{-6}\).

| \(N\) | Common rank \(N\) | Common rank with site-count label | All sites with site-count label |
| ---: | ---: | ---: | ---: |
| 16 | \((-24.04324,-24.03773)\) | \((-24.30237,-24.29805)\) | \((-24.30230,-24.29791)\) |
| 24 | \((-25.49243,-25.48679)\) | \((-26.15125,-26.14823)\) | \((-26.15117,-26.14795)\) |
| 32 | \((-26.18260,-26.17479)\) | \((-26.94592,-26.94266)\) | \((-26.94587,-26.94212)\) |

At \(N=24\), retaining the site-count label shifts the two gaps by about \(-6.6\times10^{-7}\). At \(N=32\) the shifts are \(-7.63\times10^{-7}\) and \(-7.68\times10^{-7}\). Adding the remaining site modes inside each sector changes the \(N=32\) gaps by \(+5.42\times10^{-11}\) and \(+5.36\times10^{-10}\) for this quadrature. The larger effect in this control comes from the sector prescription. The common-rank gaps at \(N=24\) change by \(-4.81\times10^{-6}\) and \(-3.42\times10^{-6}\) when the regular rod order is raised from one to two. The direct-sum comparison requires its own quadrature convergence test before a continuum extrapolation.

As an independent quadrature control, take \(m=N\) on the nominal full-cutoff path with tensor-product Hermite orders 12 and 16. All tested gaps are negative. At \(N=32\), increasing the order changes the gaps by \(-1.26\times10^{-5}\) and \(-8.44\times10^{-6}\), respectively. Fits linear in \(a\) on \(N=24,32,48\) give intercepts of \((-22.06,-22.95)\times10^{-6}\) at order 12 and \((-30.89,-34.91)\times10^{-6}\) at order 16. Fits linear in \(a^2\) give \((-29.09,-28.30)\times10^{-6}\) and \((-36.79,-36.32)\times10^{-6}\). The held-out order-12 result at \(N=64\) is \((-43.12,-36.82)\times10^{-6}\), with prediction errors of at least \(1.20\times10^{-5}\) and \(6.89\times10^{-6}\), respectively, across those fits. These convergence tests fail to resolve a common full-mode coefficient or a limit sign from the unsplit rules.

For a fixed finite rank, convergence of the physical branch covariances and means suffices to compare maps. The basis alignment above sends the polar rotations to identity, and Gaussian overlaps are continuous in nonsingular covariances and bounded by one. For a common record law with almost-everywhere convergence, dominated convergence then gives equal limiting pair purities. Positive limiting purity gives equal Rényi 2 responses at the same nonzero source half-step. A sufficient additional condition for a common limit on a growing cutoff \(n(a)\) is

$$
\lim_{m\to\infty}\limsup_{a\to0}
\left|\Delta_2^M(a,n(a))-\Delta_2^M(a,m)\right|=0
\qquad (M=\text{Cholesky, polar}).
$$

The directly paired increments measure this tail at finite \(a\) for the specified cutoffs. A uniform absolute tail bound smaller than the magnitude of a negative fixed-rank response would also establish the sign without first estimating the limiting coefficient.

There are two contributions to the added-mode gap even at a single source sign and interval. Write \(R_j=K_j^{\rm cond}/K_j^{\rm trace}\), \(h=K_n^{\rm trace}/K_m^{\rm trace}\), and let brackets denote the normalized rank-\(m\) trace-pair weights. The change in the entropy gap from \(m\) to \(n\) is exactly

$$
 -\log\frac{\langle hR_n\rangle}{\langle hR_m\rangle}
 -\log\left(1+\frac{\operatorname{Cov}(h,R_m)}{\langle h\rangle\langle R_m\rangle}\right).
$$

The first term tests the change in the conditional-to-trace overlap ratio on the added modes. The second tests the reweighting of the record pairs by the trace overlap of those modes. Even if \(R_n=R_m\) on every pair, the second term can contribute. This split gives two separate quantities to bound in the uniform tail test.

For the high-mode quadrature, refine the regular rod panels, narrow panels, and clock order independently. When the endpoint crossing moves with the source, differentiation of an integral split at \(z_b(\epsilon)\) includes \(z_b'(\epsilon)(F_--F_+)\) if the overlap integrand, including its probability density, has distinct one-sided limits. In the pair integral either record can cross. A comparison between shared zero-source panels and panels constructed separately at each source sign tests the resolution of that region. The transport step and source half-step are separate limits in this test.

Reproduce the fixed-rank blocks and the common nominal cutoff with the commands below. Use `--central-parts 2` for central bisection. Omit `--shared-record-grid` to construct the panels separately at each source sign. The JSON arrays use Cholesky followed by polar, with ranks in ascending order. Under `--site-sectors`, the two entries for each map give the direct sum at common rank and at full site rank, respectively.

```sh
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --count 24 --ranks 6 9 12 15 18 21 --split 4 1 1 --shared-record-grid
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 16 24 32 --near-cutoff 0 --ranks 6 12 15 --split 4 2 1 --shared-record-grid
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 16 24 32 48 64 --near-cutoff 0 --ranks 6 9 12 15 --hermite 12
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 16 24 32 --near-cutoff 0 --split 4 1 1 --shared-record-grid --site-sectors
```

### Quadrature of the highest retained mode

At \(a=1/32\), compare \(m=31\) and \(m=32\) on each physical record pair. For each map \(M\), define the last-mode contribution \(J^M=\Delta_2^M(a,32)-\Delta_2^M(a,31)\). Keep \(L=8\), the proper interval, the source half-step, and the midpoint transport fixed while refining the record quadrature. Vary the rod rules at fixed clock order, and the clock order at a fixed rod rule. Compare both \(J^M\) and the full nominal-rank gap, including the map difference. The numerical target for this stage is an observed change below \(5\times10^{-8}\) under the independent refinements once the pair-sum allowances are included. This target probes the previously observed \(10^{-6}\)-scale map difference, and does not bound extrapolation to unsampled quadrature levels or the growing-rank tail.

The narrow rod panels can now be subdivided independently of the regular panels. Their normal probability mass still uses the exact cumulative Gaussian probability across every subpanel. An independently fixed exterior rule keeps regular-panel refinement distinct from changes outside the central rod domain.

The paired sum can use a common set of pivots across the ranks and interval maps. A Gaussian overlap matrix is positive semidefinite because its entries are Hilbert–Schmidt inner products of the record density operators. If a pivoted factorization leaves a positive semidefinite remainder \(E\), the missing contribution is bounded by \(w^\mathsf{T}Ew\leq(\sum_i w_i\sqrt{E_{ii}})^2\). The implementation tracks each remainder separately while evaluating the same record pairs, propagates the purities' log intervals into the response and added-mode bounds, and sums the unevaluated pairs directly if the requested tolerance is unmet. The numerical allowances include an arithmetic margin in the pivot check. The midpoint projection also drops only the rows that are exactly zero after the sparse transport, leaving its support and truncation unchanged.

At \(a=1/12\), the full pair sum and the bounded rule give 11-to-12-mode response increments that agree within \(4.4\times10^{-11}\) for both maps. The largest propagated pair allowance is \(7.4\times10^{-9}\). The bounded run evaluates 288 thousand pairs across the two source signs and both interval positions and ensembles, compared with 531 thousand in the full sum. Each evaluated pair includes both ranks and orthogonalizations.

With shared records, the two source signs can also use one joint Gaussian overlap kernel, including cross-source pairs. Let \(E\) be its positive semidefinite remainder, \(w_\pm\) denote the quadrature weights in their respective source blocks, and \(r_{\pm,i}=E_{+i,+i}+E_{-i,-i}\pm2 E_{+i,-i}\). The omitted error in the purity contrast is bounded by

$$
 \left| (w_+-w_-)^\mathsf{T}E(w_++w_-)\right|
 \leq \left(\sum_i w_i\sqrt{r_{-,i}}\right)
        \left(\sum_i w_i\sqrt{r_{+,i}}\right).
$$

This uses cancellation between nearby source states before dividing by the finite source step. Combine the contrast interval with an interval for \(P_-\) to bound \(\log(P_+/P_-)\). The optional `--joint-sources` path uses this bound and reports the resulting allowances in the last-mode response. The ordinary positive-kernel fallback and full sum paths remain available. The optional `--compiled-pairs` path uses Numba for the same Cholesky and displacement formulas.

At \(a=1/12\), the cross-source path agrees with the direct 11-to-12-mode response increment to \(2.1\times10^{-12}\). Its largest reported increment allowance is \(1.21\times10^{-8}\). The optional compiled backend on independent source sums agrees with the NumPy increment to \(2.7\times10^{-13}\) at the same quadrature.

A separate endpoint rule can retain shared Gaussian nodes and still resolve the movement of the cut under the source. In the normalized clock and rod coordinates \((u,v)\), the probability law is standard Gaussian at each source sign. At a fixed \(u\), find the endpoint crossings in \(v\) at each sign and partition the central rod domain on the union of the two sets of crossings. Both signs then use the same \((u,v)\) pairs, with the central crossings from either sign on panel boundaries. The `--split-source-crossings` option separates this effect from raising the number of clock nodes or the quadrature order inside a fixed panel.

On the four-node clock rule at \(a=1/32\), the largest displacement of a standardized crossing between zero source and either signed source is \(1.21\times10^{-5}\). Summing the Gaussian strip masses over crossings and signs gives \(8.67\times10^{-5}\) on that clock quadrature. This sum can overcount, since some endpoint strips overlap. It measures a domain that a shared zero-source rule can miss when the signed-source crossing is within a panel.

The reference \((4,2,1)\) zero-source panel rule uses 884 nodes per sign and the direct pair sum. It gives \(J^{\rm Cholesky}=-3.692865\times10^{-6}\) and \(J^{\rm polar}=-2.915082\times10^{-6}\). The 31-to-32 increment adds \(7.78\times10^{-7}\) to the map difference, about 59 percent of the \(1.30937\times10^{-6}\) difference at full nominal rank on that rule.

The coarser \((2,1,1)\) rule gives \(J=(-0.61089,-0.61003)\times10^{-6}\), with a pair allowance below \(1.04\times10^{-8}\) for either increment. Therefore its small map difference is far less reliable than the pair error alone would suggest. At fixed rod rule \((2,1)\), a six-clock-node pilot gives \(J=(-3.68162,-2.90417)\times10^{-6}\). Its central shifts from the four-node result are about \(1.1\times10^{-8}\), while its independent-source pair allowances are \(1.04\times10^{-6}\) and \(1.17\times10^{-6}\). This pilot cannot certify the clock quadrature at the target resolution.

The flat calibration explains a specific risk of a one-node regular rod rule. At fractional cell placement \(\theta=1/2\), the sampled sine Gram matrix through rank \(N\) is \(\operatorname{diag}(1,\ldots,1,2)\), by the finite cosine sum. Its Cholesky and polar orthogonalizations coincide exactly. The same sum gives \(G_{N,N-1}=S_N(1)-S_N(2N-1)\to (2/\pi)\sin[2\pi(\theta-1/2)]\). At the two-node Gauss placements \(\theta=1/2\pm1/(2\sqrt{3})\), the top-pair overlap has magnitude \(0.6042\) at \(N=32\) and \(0.6145\) at \(N=128\). Thus a midpoint can miss the map sensitivity even as the mesh is refined. The near-flat calculation still requires an endpoint rule with enough nodes to resolve phase dependence across the cell.

For an independent phase integral, the limiting squared overlap has uniform-cell average \(2/\pi^2\). At \(N=32\), the finite cosine sum gives a reference average of 0.19328159. Gauss orders one through five give 0, 0.36507111, 0.09253030, 0.21643327, and 0.19031771. Orders six and eight give 0.19352583 and 0.19328220. This calibration tests phase resolution in the basis itself. The entropy still has to be tested with the full record covariance and Gaussian probability weights.

With clock order two and the narrow and exterior rules both fixed at one node, raising just the regular rod order from one to two changes the last-mode increments by \((-2.8291,-2.1120)\times10^{-6}\). The two-node rod result is \(J=(-3.43995,-2.72205)\times10^{-6}\), with combined before-and-after pair allowances under \(3.11\times10^{-8}\) for each map. The full-rank map difference changes from \(-8.53\times10^{-9}\) to \(+1.2380\times10^{-6}\). This independently resolves the large regular-panel effect at fixed clock quadrature. The two-node endpoint result uses the cross-source contrast bound.

At fixed regular, narrow and exterior rod orders \((2,1,2)\), clock order two gives \(J=(-3.44065,-2.72234)\times10^{-6}\), with pair allowances below \(2.00\times10^{-8}\). Raising only the clock order to four changes the increments by \((-2.5222,-1.9274)\times10^{-7}\). The clock refinement moves the full-rank gaps by \((-5.3681,-4.6584)\times10^{-7}\). This resolves clock dependence independently of the regular-panel effect.

At fixed clock, regular-rod and exterior orders \((4,2,2)\), raising only the narrow-panel order from one to two changes \(J\) by \((+4.7730,+5.0596)\times10^{-7}\). The two-node narrow rule uses 1,400 records per source sign and gives \(J=(-3.21557,-2.40912)\times10^{-6}\), with allowances below \(1.45\times10^{-9}\). Its full-rank gaps are \((-29.96339,-28.62537)\times10^{-6}\), and the map difference is \(1.33802\times10^{-6}\). The last-mode contributions individually fail the resolution test, even though the difference between full-rank map gaps changes by only \(2.87\times10^{-8}\) in this step.

Raising that narrow order again to three uses 1,916 records per sign and gives \(J=(-3.33375,-2.53468)\times10^{-6}\). The observed two-to-three-node changes are \((-1.18,-1.26)\times10^{-7}\), with pair allowances \((9.62,10.68)\times10^{-8}\) at order three. This comparison does not establish stability at the target. The full-rank gaps at order three are \((-30.08174,-28.75109)\times10^{-6}\).

With the narrow order held at two, the exterior order held at two and the clock order held at four, raising the regular rod order from two to three gives \(J=(-4.12706,-3.29695)\times10^{-6}\), with pair allowances \((5.29,5.68)\times10^{-7}\). The resolved change in magnitude is at least \(3.81\times10^{-7}\) for Cholesky and \(3.18\times10^{-7}\) for polar. Thus this finer regular-panel comparison also fails the prescribed resolution.

Raising the regular order to four at the same narrow and exterior orders gives \(J=(-3.71978,-3.10046)\times10^{-6}\) on 1,752 records per sign. Its pair allowances are \((1.04,1.16)\times10^{-6}\). This run provides an estimate at the fourth regular order, with insufficient precision for a three-to-four convergence check.

The cross-source repeat at clock order six gives \(J=(-3.68100,-2.90220)\times10^{-6}\) with the same rod rule as the four-node baseline. The numerical allowances fall to \((9.50,9.80)\times10^{-8}\), about eleven times tighter than those from the independent sums. The central changes of about \(1.2\times10^{-8}\) remain unresolved at the target precision. The full-rank gaps on this rule are \((-30.42887,-29.11850)\times10^{-6}\).

Raising the joint-source pivot budget from 200 to 320 moves the six-node clock estimate of \(J\) by less than \(5.2\times10^{-11}\) and reduces the two increment allowances to \((4.31,4.60)\times10^{-8}\). Including the observed changes from the four-node clock result and both pair and omitted-record allowances gives \((5.51,5.89)\times10^{-8}\). The four-to-six comparison is close to the chosen threshold for each individual increment. The map-difference comparison still has an allowance of \(8.93\times10^{-8}\) before including the observed shift.

At fixed \((4,2,1)\), splitting the central rod domain at the crossings from both signs raises the record count to 1,568 per sign. The cross-source midpoint estimate is \(J=(-3.63658,-2.85554)\times10^{-6}\), with allowances \((4.98,5.41)\times10^{-8}\). Its changes from the zero-source panel rule are \((5.63,5.95)\times10^{-8}\), comparable to the allowances. This test leaves the effect of moving the panel boundaries unresolved at the chosen precision.

The finite \(a=1/32\) full-rank gaps are negative in both maps across all of these rules, including their arithmetic allowances. The regular and narrow endpoint changes and the clock allowances leave the resolution test open. The matched finer-mesh stage therefore remains pending. The data do not determine a common continuum response or its sign.

The direct reference and the independently changed rod axis are reproducible with the shared-weight response runner. The code reports Cholesky first and polar second. In the bounded runs, test clock and rod changes against both output allowances and the observed change.

```sh
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 4 2 1 --shared-record-grid
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 2 1 1 --exterior-order 1 --shared-record-grid --pair-tolerance 1e-11 --max-pivots 96 --bound-only
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 2 2 1 --exterior-order 1 --shared-record-grid --pair-tolerance 1e-11 --max-pivots 160 --joint-sources
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 2 2 1 --exterior-order 2 --shared-record-grid --pair-tolerance 8e-12 --max-pivots 184 --joint-sources
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 4 2 2 --exterior-order 2 --shared-record-grid --pair-tolerance 1e-11
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 4 2 3 --exterior-order 2 --shared-record-grid --pair-tolerance 5e-12 --max-pivots 196 --joint-sources
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 4 3 2 --exterior-order 2 --shared-record-grid --pair-tolerance 5e-12 --max-pivots 200 --joint-sources
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 4 4 2 --exterior-order 2 --shared-record-grid --pair-tolerance 5e-12 --max-pivots 220 --joint-sources
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 6 2 1 --exterior-order 2 --shared-record-grid --pair-tolerance 2e-12 --max-pivots 320 --joint-sources
python3 -B experiments/free_boson_rod_mode_tail.py --spacings 32 --near-cutoff 0 --ranks 31 --split 4 2 1 --exterior-order 2 --shared-record-grid --split-source-crossings --pair-tolerance 5e-12 --max-pivots 224 --joint-sources
```

### Further independent quadrature refinement at a fixed lattice

Keep \(a=1/32\), \(L=8\), the two midpoint transport steps, the source half-step 0.005, and exterior rod order two. Use shared zero-source record grids and the same paired-overlap prescription as above. The regular-rod comparison holds the clock and narrow-rod orders at \((4,2)\) and increases the regular order through four, six and eight. The narrow-rod comparison holds the clock and regular-rod orders at \((4,2)\) and raises the narrow order to four. The clock comparison holds the regular and narrow rod orders at \((2,1)\) and raises the clock order to eight. Compare \(J\) for each map and the difference between the two \(J\) values. A sufficient numerical check between two observed rules adds the absolute change, both pair bounds, and both omitted-record bounds before comparing with \(5\times10^{-8}\). Passing this check would establish stability under those refinements at the chosen lattice and step.

The `--pair-workers` option tiles the compiled pair calculations without changing their formulas or scalar weights. The optional `--record-cache` directory checkpoints the propagated states. Its key uses the model source, physical settings, and the actual signed-source readings. Thus the pair budget can be changed while preserving the propagated records and their canonical factors. A new quadrature at the same physical settings also reuses any exactly matching readings from a compatible checkpoint.

The joint residual also admits a block triangle bound. For each group \(G\), contract the weighted sum or difference of the two source states inside the group before taking its residual norm. Its squared norm is the exact small-block overlap sum minus the squared norm of its pivot projection. The full residual norm is bounded by the sum of those group norms. Use the smaller of this and the separate-record bound for each residual factor. On the \(a=1/12\) physical control, 16-record groups reduce the largest last-mode allowance from \(1.20\times10^{-8}\) to \(1.02\times10^{-8}\), with increments within \(2.1\times10^{-12}\) of the full sum. The extra local pairs increase the evaluated count from 281,008 to 330,128 on that control.

Pivots formed from individual source differences are also implemented. They resolve source contrast directions directly, while ordinary pivots resolve individual record states. On the same physical control their bound remains consistent with the full sum. They evaluate more pairs and leave a wider interval than ordinary pivots at the same budget, so the refinement runs keep ordinary pivots as the baseline.

At fixed regular, narrow and exterior rod orders \((2,1,2)\), the eight-node clock rule gives \(J=(-3.67075046,-2.89106770)\times10^{-6}\) using 1,768 records per sign. Its interval allowances are \((3.87,4.15)\times10^{-8}\) including the omitted records. Relative to the six-node clock rule, the observed changes are \((1.02,1.12)\times10^{-8}\). Adding both numerical allowances gives upper changes of \((9.22,9.87)\times10^{-8}\) for the individual maps. The full-rank gaps at eight nodes are \((-30.41857,-29.10733)\times10^{-6}\). This comparison extends the clock scan while leaving the resolution test open.

With 24-record group bounds at orders six and eight, the individual four-to-six-node upper changes fall to \((4.61,4.79)\times10^{-8}\). The corresponding upper bound for the change in the map difference is \(7.02\times10^{-8}\). The six-to-eight-node upper changes are \((7.66,7.92)\times10^{-8}\), with an upper bound of \(1.35\times10^{-7}\) for the change in the map difference. Both individual four-to-eight-node upper changes also exceed the target, at \((5.44,5.71)\times10^{-8}\).

With the narrow order held at two, a tighter repeat of the four-node regular rod rule gives \(J=(-3.72053690,-3.10132156)\times10^{-6}\). The numerical allowances are \((5.30,6.12)\times10^{-8}\), much smaller than those in the initial four-node pilot. Relative to the two-node regular rule at the same clock, narrow and exterior orders, the absolute changes are at least \((4.51,6.30)\times10^{-7}\), even after subtracting both numerical allowances.

The six-node regular rule gives \(J=(-3.82325576,-3.13466128)\times10^{-6}\) on 2,104 records per sign. The four-to-six-node changes are \((1.03\times10^{-7},3.33\times10^{-8})\), with upper bounds \((2.21,1.67)\times10^{-7}\). The full-rank gaps remain negative with both identifications and differ by at least \(8.64\times10^{-7}\) at this rule.

The eight-node regular rule gives \(J=(-3.81620072,-3.13639033)\times10^{-6}\). The run reuses 1,048 of 2,456 physical readings per source sign from the six-node rule. The six-to-eight-node central changes are \((7.06,1.73)\times10^{-9}\), with upper bounds \((1.40,1.43)\times10^{-7}\). The corresponding upper bound for the change of the map difference is \(2.83\times10^{-7}\). The nominal 32-mode gaps are \((-30.55863674,-29.60651600)\times10^{-6}\), with pair and omitted-record allowances \((4.02,4.35)\times10^{-8}\). Their map difference is at least \(8.68\times10^{-7}\) at this rule.

With the clock and regular orders held at four and two, the four-node narrow rule uses 2,432 records per sign and gives \(J=(-3.30683705,-2.50562448)\times10^{-6}\). The three-to-four-node changes are \((2.69,2.91)\times10^{-8}\). Their error-inclusive upper bounds are \((1.69,1.89)\times10^{-7}\), with the three-node rule contributing most of the uncertainty. The two-to-four-node changes are \((9.13,9.65)\times10^{-8}\), with lower bounds \((4.42,4.24)\times10^{-8}\). Both comparisons leave the \(5\times10^{-8}\) test unresolved for the latest narrow rule.

Each latest refinement has an observed individual change below the target and a numerical upper bound above it. The finer-lattice comparison remains conditional on resolving this uncertainty. The regular and narrow comparisons have the largest numerical allowances. A joint estimate that bounds the weighted difference between two rules before dividing by the source step, or a direct pair sum at selected orders, can test whether the last-mode changes are as small as their central estimates. The finite-lattice signs and map differences do not fix the full-mode continuum limit.

The following options reproduce the refinement runs. The final three columns give the orders, pivot budget, and group size. The checkpoint directory is optional.

```sh
OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=2 python3 -B experiments/free_boson_rod_mode_tail.py \
  --spacings 32 --near-cutoff 0 --ranks 31 --exterior-order 2 --shared-record-grid \
  --joint-sources --compiled-pairs --pair-workers 2 --pair-tolerance 6e-12 \
  --record-cache /tmp/qieg-rod-records --progress \
  --split 4 8 2 --max-pivots 620 --residual-group-size 24
```

| Run | `--split` | `--max-pivots` | `--residual-group-size` |
| --- | --- | ---: | ---: |
| Regular four | `4 4 2` | 560 | 1 |
| Regular six | `4 6 2` | 560 | 1 |
| Regular eight | `4 8 2` | 620 | 24 |
| Narrow four | `4 2 4` | 520 | 1 |
| Clock six | `6 2 1` | 520 | 24 |
| Clock eight | `8 2 1` | 600 | 24 |

### Direct comparison on common record pairs

Use the union of the two quadrature grids at fixed lattice spacing. Attach the two separate normalized weights \(w^{(0)}\) and \(w^{(1)}\) to each record, with zero weight for a missing node. For each rank, interval, ensemble and source sign, contract the low-rule purity \(A_\pm\) and its change \(D_\pm\) using the same kernel entries,

$$
A_\pm=\sum_{ij}w_i^{(0)}w_j^{(0)}K^\pm_{ij},\qquad
D_\pm=\sum_{ij}(w_i^{(1)}w_j^{(1)}-w_i^{(0)}w_j^{(0)})K^\pm_{ij}.
$$

Visit the triangular support of each rule and evaluate a shared pair once at each source sign. Compute the source contrast of each product with `expm1` of the pair log difference. If \(dA=A_+-A_-\) and \(dD=D_+-D_-\), the signed change of the log-purity response numerator is

$$
\log\frac{A_++D_+}{A_+}-\log\frac{A_-+D_-}{A_-}
=\log1p\left(\frac{dD-(D_-/A_-)dA}{A_+(1+D_-/A_-)}\right).
$$

The experiment `experiments/free_boson_rod_quadrature_contrast.py` applies this identity before dividing by the source step and combining the ranks. It sums all pairs supported by either rule. A common diagonal equilibration improves the pair pivot conditioning. The numerical allowance propagates Cholesky and triangular-solve backward errors through the overlap, uses absolute signed weights for the uncertainty of \(D\), and bounds the logarithmic ratio on positive purity intervals. The record-disk tail is added separately. The allowance covers the pair calculation on the supplied covariances and means. Transport, source step and continuum extrapolation are separate tests.

The first pass bounds the lowest eigenvalue of each equilibrated covariance \(B\) by \((1-\|I-BX\|_\infty)/\|X\|_\infty\), where \(X\) is its approximate inverse and both norms include rounding allowances. The sharper pass bounds it using an approximate eigenframe \(Q\), its diagonal spectrum \(\Lambda\), and the residual \(R=BQ-Q\Lambda\). If \(\|Q^\mathsf{T}Q-I\|_F\le b<1\), then the eigenvalue correction is bounded by \(\|R\|_F/\sqrt{1-b}\). Add the two record bounds to bound the lowest eigenvalue \(\ell\) of the pair matrix. If the computed Cholesky factor has spectral backward defect bounded by \(\delta\), the absolute log-determinant error is at most \(-d\log(1-\delta/\ell)\) for a \(d\)-dimensional pair matrix. The sharpened pass evaluates the row norm of \(|L||L|^\mathsf{T}\) directly in the componentwise Cholesky error bound. The whitened displacement uses the corresponding triangular residual and the same lower spectral bound. On macOS, `--accelerate` selects an in-place LAPACK factorization with the same tests and arithmetic allowances. At \(a=1/12\) the two backends agree in the response increments to \(4.4\times10^{-15}\).

At \(a=1/12\), orders \((2,1,1)\) and \((2,2,1)\) share 110 nodes with 146 and 182 nodes in the two rules. The difference in the paired last-mode increments agrees with two separate full pair sums to \(2.4\times10^{-13}\). At \(a=1/32\), the regular and narrow comparisons have 1,048 and 368 nodes in common per source sign. Their total weights are 0.00209684 and 0.99790995, respectively, and the common-node weights are identical between rules. The six- and eight-node Hermite clock rules have disjoint clock nodes.

The first full pair sum for the six-to-eight-node clock comparison gives changes of \((1.02392,1.11687)\times10^{-8}\), Cholesky followed by polar. The error-inclusive upper bounds are \((5.56,4.41)\times10^{-8}\) with the inverse-norm estimate. This leaves the Cholesky comparison above the resolution target and motivates the sharper eigenvalue and backward-error bounds on the same pairs.

The full pair sum for the three-to-four-node narrow comparison uses 4,727,118 distinct record pairs per source sign, interval, and ensemble. It gives changes of \((2.68233,2.89185)\times10^{-8}\) and error-inclusive upper bounds of \((2.71167,2.91586)\times10^{-8}\). The two maps pass the \(5\times10^{-8}\) check. Because the common weights account for 99.79% of either rule, almost all of the arithmetic uncertainty on the individual purities cancels in the directly weighted rule difference. The error-inclusive upper bound on the change of the difference between maps is \(2.63\times10^{-9}\).

The six-to-eight-node regular comparison uses 4,681,980 distinct pairs per source sign, interval, and ensemble. The signed changes are \((7.03696,-1.74243)\times10^{-9}\). The error-inclusive upper bounds are \((4.07682,2.53476)\times10^{-8}\), so both individual map comparisons pass. The upper bound on the change in the difference of maps is \(6.61\times10^{-8}\) with the first arithmetic estimate.

The clock replay uses exactly the same 2,443,597 pairs per source sign, interval, and ensemble. The signed changes are \((1.02392,1.11687)\times10^{-8}\), with sharper error-inclusive upper bounds of \((2.11674,2.14958)\times10^{-8}\). The upper bound for the change in the difference of maps is \(2.22\times10^{-8}\). All three independent rule comparisons meet the individual-map resolution target at \(a=1/32\).

Reproduce the comparisons with `--spacing 32`, the following two order triples, and any optional `--record-cache` directory. The shipped runner uses the sharper arithmetic estimate. The regular and narrow results above retain the original arithmetic estimates from their completed full sums.

| Comparison | `--low` | `--high` |
| --- | --- | --- |
| Regular | `4 6 2` | `4 8 2` |
| Narrow | `4 2 3` | `4 2 4` |
| Clock | `6 2 1` | `8 2 1` |

### Full nominal cutoff with combined quadrature

Use the same combined orders \((8,8,4)\), exterior order two, box length 8, proper interval width 1, source half-step 0.005, and two midpoint transport steps on \(N=32,36,40\). Here the full nominal cutoff retains \(m=N\) modes in each interval. Both interval maps use the same normalized record pairs at each lattice. The site-count algebra keeps each record's actual support size, which can admit modes beyond \(N\), and has its own continuum test.

Use the joint cross-source overlap bound for the combined orders. The full pair sums above certify the isolated changes on the reference lattice. The joint method for the larger combined grids bounds omitted pair contributions without evaluating the full record-pair matrix. At \(N=32\), it retains ranks 31 and 32. At \(N=36,40\), it evaluates the full nominal rank. The table reports the response and pair-plus-record-tail allowance in units of \(10^{-6}\).

| \(N\) | Records per sign | Cholesky | Polar | Polar minus Cholesky |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 6,976 | \(-30.64415\pm0.17623\) | \(-29.69490\pm0.18870\) | \(0.94925\pm0.36493\) |
| 36 | 7,936 | \(-30.70665\pm0.23470\) | \(-29.77111\pm0.24422\) | \(0.93554\pm0.47892\) |
| 40 | 8,896 | \(-30.71520\pm0.27378\) | \(-29.79038\pm0.28715\) | \(0.92481\pm0.56093\) |

Both responses are negative on each lattice and the map difference is resolved on all three. At \(N=40\) it is at least \(0.36388\times10^{-6}\). Its decrease from \(N=32\) to \(N=40\) is smaller than the allowances. The combined 31-to-32 increment at \(N=32\) is \((-3.90211,-3.22508)\times10^{-6}\), with allowances of about \(2.58\times10^{-7}\) per map. The sharper \(5\times10^{-8}\) comparisons above apply to the direct isolated quadrature refinements.

Fit each response to a constant plus \(a\) or \(a^2\) on the three lattices. Propagate the numerical allowances by the absolute values of the linear extrapolation weights. The intercepts and their numerical allowances, in units of \(10^{-6}\), are as follows.

| Fit variable | Cholesky | Polar | Polar minus Cholesky |
| --- | ---: | ---: | ---: |
| \(a\) | \(-31.015\pm2.181\) | \(-30.188\pm2.302\) | \(0.827\pm4.483\) |
| \(a^2\) | \(-30.854\pm1.160\) | \(-29.972\pm1.223\) | \(0.882\pm2.383\) |

Predicting \(N=40\) from the two coarser points leaves response errors below \(4.2\times10^{-8}\) in either fit, inside the propagated allowances. The negative intercepts are stable across these two fit choices. Both extrapolated map differences include zero. A common continuum coefficient and a regulator-independent sign still require control of the quadrature as \(N\) grows and a uniform estimate of the added-mode tail. The fixed box, source step, and transport discretization are held constant in this comparison.

Reproduce the combined fine-grid comparison with the command below. Use `--spacings 32 --ranks 31` for the reference lattice. The optional macOS `--accelerate` flag preserves the overlap formulas and reduces the pair factorization cost.

```sh
OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=3 python3 -B experiments/free_boson_rod_mode_tail.py \
  --spacings 36 40 --near-cutoff 0 --split 8 8 4 --exterior-order 2 --shared-record-grid \
  --pair-tolerance 2e-10 --max-pivots 380 --joint-sources --compiled-pairs \
  --pair-workers 3 --residual-group-size 24 --record-cache /tmp/qieg-rod-records
```

### Relative position repeatability after a delay

🟢 [Done] After the clock and rod preparation, apply two identical Gaussian measurements of the same relative pointer quadrature, first at preparation and then after coordinate-time delay \(\tau\). Propagate the first meter's momentum disturbance with the full coupled Hamiltonian. Write \(v_0,v_\tau\) for the conditional variances of the pointer quadrature before this first relative-position measurement, \(c_\tau\) for its symmetric two-time covariance, and \(\beta_\tau=[D(0),D(\tau)]/i\). With meter variance \(\sigma^2\) the predictive variance of the second readout is

$$
v_\tau+\sigma^2+\frac{\beta_\tau^2}{4\sigma^2}
 -\frac{c_\tau^2}{v_0+\sigma^2}.
$$

The first term includes the momentum noise from the original clock and rod measurement. For the RMS difference of the two relative-position readouts, also average the drift of the conditional means over the same radius-eight record disk. At \(a=1/64\), the intrinsic initial variance is \(0.02284\). The predictive variance is \(0.003095\) for immediate repetition and \(0.02978\) at \(\tau=0.05\). At that delay the first relative meter contributes \(0.02273\) to the second variance, and the RMS difference rises from \(0.05657\) to \(0.17307\). The lab and translated rod charts agree within \(2.3\times10^{-16}\) through all five delays and the three tested meshes. These delays are background coordinate times between detector operations. Reproduce with `python3 -B experiments/free_boson_rod_repeatability.py`.

🟠 [Next] Extend the interval response to increasing mode rank with a common ultraviolet subtraction and test finite-delay repeatability for operations triggered by the clock. Use one-dimensional interval scaling here and the three-dimensional ball with its declared limit protocol for the later \(r^4\) comparison. [Gravitating quantum clocks](https://arxiv.org/abs/1908.10165) · [Limit protocol](01_theory_foundations.md#order-of-limits-for-a-curvature-measurement)

🔴 [Later] Use the validated observable as a gauge test for the gravitational ball or collar. On an invertible patch with clock and rod fields \(X^A=(T,Z^1,Z^2,Z^3)\), use the classical reference observable

$$
\mathcal O_{F,\epsilon}(z)=\int d^4x\,\left|\det(\partial_\mu X^A)\right| f_\epsilon(X(x)-z)\,F(x),
$$

where \(F\) is a scalar and the normalized smearing is supported inside the image of the patch. At first order, the sharp observable has variation \(\delta F_X=\delta F-\partial_\mu F_0[(\partial X_0)^{-1}]^\mu{}_A\delta X^A\). Test the proper lapse and shift Ward identities for the smeared observable and for the pullback of the ball center, boundary and volume. In a collar retain the geometric surface charges for transformations with nonzero boundary data. Vary the metric and reference fields together in coordinate changes, and separately in physical perturbations. The leading and \(r^4\) responses must agree between gauges under the same state and regulator before the localization prescription can be used in the entropy filter. [ADM constraint and boundary prescriptions](02_adm_and_master_variables.md#implementation-order-and-decision-criteria)

## Entanglement of extracted vacuum modes

The two electron–photon experiments motivate complementary checks. Henke et al. reconstruct the state of the electron path and photon polarization and test its partial transpose. Preimesberger et al. certify entanglement from the product of two transverse quadrature variances. Apply both techniques to the existing dynamical rod vacuum with one extracted matter mode and one extracted reference mode at a time. [Henke et al.](https://www.nature.com/articles/s41567-026-03508-9.pdf) · [Preimesberger et al.](https://www.nature.com/articles/s41567-026-03506-x.pdf)

🟢 [Done] Use the same periodic three-field Hamiltonian with box length 8, zero mass source and the existing clock and rod couplings. Extract position and momentum with the same unit-norm spatial profile in each species, so each pair obeys $[q,p]=i$. Use the local centers $(0.35,0.25,-0.125)$ for matter, clock and rod. Compare smooth bumps of support widths $0.5,1,2,4,8$ with constant profiles. Hold the profiles fixed in physical units on spacings $1/16$ through $1/128$.

For the variance witness use $Q_i=\sqrt{m_i}q_i$ and $P_i=p_i/\sqrt{m_i}$, with $m_i$ the uncoupled zero-mode frequency. Evaluate $W=\operatorname{Var}(Q_1+Q_2)\operatorname{Var}(P_1-P_2)$ with the signs fixed by the positive stiffness mixing. Separable states satisfy $W\geq1$. Independently, compute the partially transposed covariance spectrum by reversing $p_2$. Its smallest symplectic eigenvalue $\tilde\nu_{-}$ must be at least $1/2$ for a separable two-mode Gaussian state. Report the logarithmic negativity $E_N$ and the von Neumann mutual information $I$ in nats. [Gaussian partial transposition](https://arxiv.org/abs/quant-ph/9909044)

The table uses spacing $1/128$. The computed Gaussian state for each row is the two-mode marginal before any readout.

| Pair | Profile | $W$ | $\tilde\nu_{-}$ | $E_N$ | $I$ |
| --- | --- | ---: | ---: | ---: | ---: |
| Matter and clock | Width 0.5 | 1.597324 | 0.609973 | 0 | 0.002729 |
| Matter and rod | Width 0.5 | 1.653160 | 0.584638 | 0 | 0.001376 |
| Matter and clock | Width 2 | 0.998500 | 0.494645 | 0.010768 | 0.009852 |
| Matter and rod | Width 2 | 1.028549 | 0.495528 | 0.008984 | 0.006422 |
| Matter and clock | Width 4 | 0.905728 | 0.474803 | 0.051709 | 0.011967 |
| Matter and rod | Width 4 | 0.935177 | 0.481358 | 0.037998 | 0.007525 |
| Matter and clock | Uniform | 0.950809 | 0.487543 | 0.025230 | 0.002608 |
| Matter and rod | Uniform | 0.964381 | 0.491004 | 0.018155 | 0.001446 |

Turning off both couplings gives zero mutual information and logarithmic negativity within roundoff for every tested profile. For the coupled vacuum, the partial transpose confirms separability of the width-0.5 and width-1 pairs and entanglement of the width-2, width-4, width-8 and uniform pairs on all tested grids at $L=8$. The fixed variance witness misses the entangled width-2 rod pair. The nonzero mutual information of the width-0.5 pairs also shows that the two diagnostics probe different properties. The calculation concerns only the selected modes. Entanglement of whole local algebras and the effect of record erasure require separate calculations.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B experiments/free_boson_rod_entanglement.py
```

[Numerical data](../../experiments/checkpoints/rod-entanglement-witness.json)

### Finite volume and the uniform mode

🟢 [Done] Repeat at $L=12$ and $L=16$ with the same physical couplings, local centers and widths. At spacing $1/64$, the logarithmic negativity of the width-4 modes changes by less than $1.2\times10^{-4}$ from $L=8$ to $L=16$. The uniform-mode values decrease by about a factor of two. The width-2 rod pair retains positive negativity and $W>1$ on both added boxes.

| $L$ | Clock, width 4 | Rod, width 4 | Clock, uniform | Rod, uniform |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.05171125 | 0.03799947 | 0.02522977 | 0.01815509 |
| 12 | 0.05182426 | 0.03809931 | 0.01674708 | 0.01206493 |
| 16 | 0.05182596 | 0.03810085 | 0.01253323 | 0.00903436 |

The uniform-mode decrease also follows from the localized stiffness mixing. Write $K=K_0+V$ with $K_0$ the uncoupled stiffness. The gap in $K$ is bounded below by $1-\sqrt{0.55^2+0.60^2}>0$ uniformly in the mesh and volume. For the normalized constant mode $u_j$ in species $j$, $K_0u_j=m_j^2u_j$. With $R_t=(K+t)^{-1}$ and $R_{0,t}=(K_0+t)^{-1}$, the resolvent identity gives

$$
\langle u_i,(R_t-R_{0,t})u_j\rangle
=\frac{-\langle u_i,V u_j\rangle+\langle V u_i,R_t V u_j\rangle}
       {(m_i^2+t)(m_j^2+t)}.
$$

The fixed physical support of $V$ bounds $\langle u_i,V u_j\rangle$ by $O(L^{-1})$ and $\|V u_i\|$ by $O(L^{-1/2})$. The resolvent bound and integrability against $t^{-1/2}$ and $t^{1/2}$ then give $O(L^{-1})$ corrections to both uniform-mode covariance blocks $K^{-1/2}/2$ and $K^{1/2}/2$. In the limit the uniform pair approaches the two independent oscillator vacua, with $W\to1$ and $E_N=O(L^{-1})$. The estimate uses normalization over the whole box and does not apply to the fixed-width modes.

```sh
for length in 12 16
do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
    experiments/free_boson_rod_entanglement.py --length "$length" \
    --denominators 32 64 --widths 0.5 2 4
done
```

### Gaussian measurements on the preparation slice

🟢 [Done] Use the existing clock and rod meters before changing the slice or the mode algebra. Use a width-0.5 bump and noise variances $0.1$ and $0.06^2$ for the clock and the calibrated rod respectively. For fixed mode profiles, Gaussian conditioning changes the position covariance by the Schur complement and adds the meter backaction to the momentum covariance. The conditional mean is linear in the Gaussian record. Integrating its displacement restores precisely the position covariance removed by conditioning, and the record-erased state on this fixed algebra remains Gaussian. The momentum backaction persists. This supplies an analytic control for the later calculation with a record-dependent algebra identification.

At $a=1/64$ and $L=8$, the width-4 matter–clock pair has vacuum logarithmic negativity $0.05171125$. A rod-only measurement gives $0.05210845$ on each retained branch and restores $0.05171125$ after the record is erased. The width-4 matter–rod pair gives the corresponding clock-only values $0.03799947$, $0.03838653$ and $0.03799947$. Erasing the outcome of a measurement acting on the third field preserves the original two-field marginal. Reading out both meters removes the logarithmic negativity of each of these width-4 pairs, with or without their records. The same classifications hold at $a=1/32$. A readout of a reference field can alter the state of an extracted mode in that field, even after its record is erased.

```sh
for readout in clock rod both
do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
    experiments/free_boson_rod_entanglement.py --denominators 32 64 \
    --widths 0.5 2 4 --readout "$readout"
done
```

### Measurement and geometry follow-up

- 🔴 [Later] Follow the same physically smeared modes through the clock and rod instrument. Match the physical state, measurement resolution and interval-algebra identification in each frame. In each Gaussian branch, compare second-moment witnesses and mutual information with the interval response. With records erased, a valid variance-witness violation still certifies entanglement across fixed mode algebras. A covariance test that fails to certify it leaves the entanglement of the generally non-Gaussian mixture open. Compute the Rényi-2 response with the separate two-copy overlap. Include a separable correlated control and vary the lattice spacing and physical box size independently.
- 🔴 [Later] Compare mutual information, logarithmic negativity, the diffusion metric and the propagation response at matched scales. Record zero-negativity pairs and test triangle inequalities before interpreting any transformation of the correlations as a distance.

## Correlation geometry and causal dynamics

🟠 [Next] Add finite counterexamples to the correlation-distance and propagation tests. For the proposed \(d_{AB}=-\ell_0\log[I(A:B)/I_0]\), verify identity of indiscernibles, positivity, and the triangle inequality before using it as a distance. An exact control uses uniform bits \(X,Y\) with \(\Pr(X\neq Y)=1/4\) and subsystems \(A=X,\ B=(X,Y),\ C=Y\). Their diagonal quantum state has \(I(A:B)=I(B:C)=\log 2\) and \(I(A:C)=\log 2-h(1/4)>0\), where \(h\) is binary entropy in nats. With \(I_0=2\log 2\), all three distances are positive and finite, and \(d(A,C)>d(A,B)+d(B,C)\). Compare any correlation-derived geodesic or diffusion metric on data withheld from its construction. Record the normalization, the behavior at zero mutual information, and the errors against independently measured ruler distances.

Test whether static correlations identify a causal geometry. Use two number-conserving qubit hopping Hamiltonians with the same unique all-empty vacuum. Give one only short edges and add a direct remote edge to the other. An on-site excitation energy exceeding every row sum of absolute hopping weights ensures the same vacuum in both. In the one-excitation sector the propagation matrix is \(e^{-it(\Delta I+J)}\), and its first derivative on the remote pair distinguishes the generators although their equal-time vacuum mutual information agrees. In a candidate with nontrivial correlations, compare retarded commutators after a local source with the reconstructed metric across resolutions. Use an independent generator and test the matter and gravitational propagation speeds where both sectors exist. A local lattice model provides a causal control with exponentially small tails. [Correlation generation and Lieb–Robinson bounds](https://arxiv.org/abs/quant-ph/0603121) · [Existing lattice controls](04_benchmarks_and_open_problems.md#companion-lattice-benchmarks-from-the-research-review)

🔴 [Later] Test the layered proposal with a weighted graph Laplacian. Calibrate the return probability \(P(\tau)=\operatorname{Tr}(e^{-\tau L})/N\) and spectral dimension \(d_s=-2\,d\log P/d\log\tau\) on disconnected two-dimensional layers, a known anisotropic three-dimensional stack, and a graph with randomized interlayer edges. In the ordered stack first verify the diffusion windows of the known product generator. Then test a graph inferred from specified quantum states or dynamics with the spatial and layer labels hidden from the inference. Refine the in-plane size, layer count and interlayer coupling independently. A three-dimensional window must persist as the infrared cutoff is moved, and held-out distances must recover a common three-dimensional metric before using the graph to define regions for gravity. Check directional propagation and the fixed-volume entropy response separately. The previous nearest-neighbor Bell-pair diffusion result provides a calibration with known dimension. [Established geometric controls](00_overview.md#established-results)

### Coupled propagation and a mass gap

🔴 [Later] Test whether a coupling can slow a wave packet while leaving the causal speed fixed. Start with a one-dimensional unitary walk. Mix the two components locally by an angle \(\theta=\Delta\,\delta t/\hbar\), then shift them by one site in opposite directions with \(a=c\,\delta t\). Here \(\Delta\) is an input energy. The eigenphases of the step give a reference dispersion. [Strauch, relativistic quantum walks](https://arxiv.org/abs/quant-ph/0508096)

$$
U(k)=e^{-ika\sigma_z}e^{-i\theta\sigma_x},\qquad
\cos(E\,\delta t/\hbar)=\cos(ka)\cos\theta .
$$

On the positive branch near zero momentum the continuum targets are \(E^2=c^2p^2+\Delta^2\) and \(v_g=c^2p/E\), with \(p=\hbar k\). A strictly localized right-moving input reaches \(x=Na\) after \(N\) steps with probability \(\cos^{2N}\theta\) along its unique outermost path. The step has zero support beyond \(|x|=Na\). Use a separate narrow positive-branch packet to measure the group velocity.

1. **Calibrate the measurements.** In units \(c=\hbar=1\), set \(\Delta=3\), \(p=4\), \(N\delta t=1\). A preliminary check with \(N=32,64,128,256\) gave group velocities \(0.798400,0.799601,0.799900,0.799975\) from centered differences of the eigenphase energy with momentum step \(10^{-4}\). Direct evolution of the localized input reached \(x=1\) at every resolution. Repeat with a packet centroid, control its bandwidth independently of the lattice spacing and exclude wraparound. Compare the phase velocity \(E/p\), group velocity and causal front for zero and nonzero mixing and both momentum signs.
2. **Control for a medium.** Send a narrow packet through a stationary, transparent dispersive slab. Measure frequency, reflected and transmitted flux, delay inside the slab and the outgoing packet speed in vacuum. Vary the path length and frequency. Use the measured dispersion to predict the delay and check for a preferred rest frame. A delay alone leaves the mass gap undetermined.
3. **Test a microscopic candidate.** Derive the mixing from its generator. Use one physical clock and ruler to measure the zero-momentum excitation energy, then predict speeds at held-out momenta and in boosted frames. Require the same invariant \(E^2-c^2p^2\) and a common limiting cone across species within independent lattice, volume and packet errors. A persistent frame dependence or a species-dependent cone rejects the relativistic interpretation. Compare the resulting rest energy with the inertial and gravitational responses of the same system. [Internal energy and gravity](05_joint_response.md#internal-energy-inertia-and-gravity)

#### Emergence of an internal clock

🔴 [Later] Test the hypothesis that the coupling which turns two lightlike propagation modes into a timelike excitation also gives that excitation an observable internal clock. In flat spacetime an inertial timelike trajectory satisfies \(d\tau/dt=\sqrt{1-v^2/c^2}\) relative to an inertial observer. The rate tends to zero as \(|v|\to c\). A null trajectory has zero proper interval and has no rest frame. Calibrate \(c\) from the signal front and measure \(v\) for the center of a narrow packet. [MIT relativity notes](https://ocw.mit.edu/courses/8-033-introduction-to-relativity-and-spacetime-physics-fall-2024/mit8_033_f24_lec_full.pdf#page=32)

1. **Calibrate a clock readout.** Use a pair of coherent positive-energy sectors of the walk with rest energies \(\Delta_\pm=\Delta\pm\varepsilon/2>0\). Prepare the sectors with the same narrow momentum distribution centered at \(p\), calibrate the rest beat frequency \(\varepsilon/\hbar\), and read out the relative phase and visibility with Ramsey pulses. In the continuum, the fixed-momentum reference is

   $$
   \frac{\dot\phi(p)}{\dot\phi(0)}
   =\frac{E_+(p)-E_-(p)}{\varepsilon}
   =\frac{2\Delta}{E_+(p)+E_-(p)}
   \xrightarrow{\varepsilon\to0}
   \frac{\Delta}{\sqrt{c^2p^2+\Delta^2}}
   =\sqrt{1-v_g^2/c^2},
   \qquad E_\pm(p)=\sqrt{c^2p^2+\Delta_\pm^2}.
   $$

   Vary packet bandwidth and level splitting independently and monitor overlap as the two packet centers separate. Check the clock rate from the phase and the packet speed from the centroid. At \(c=\hbar=1\), \(\Delta=3\), \(p=4\), and \(\varepsilon=0.01\), the eigenphase calculation gives a beat ratio of \(0.597429\) at \(\delta t=1/32\) and \(0.599960\) at \(\delta t=1/256\), with a finite-splitting continuum target of \(0.599999808\). The two sectors and their splitting are inputs in this calibration. [Interferometric internal clocks](https://arxiv.org/abs/1105.4531)
2. **Test whether the coupling creates a clock.** Specify a candidate with independently defined microscopic dynamics. Derive the rest gap, a coherent transition and its readout from that dynamics. Switch off the proposed mixing and track the spectrum, the unnormalized phase rate and visibility. Where the rest transition closes, the normalized rate is undefined. Include a single occupied band as a control for subluminal propagation without the candidate's clock readout. Compare both momentum signs, held-out speeds and boosted preparations. Remove the lattice cutoff at fixed physical momentum before taking the ultrarelativistic limit. Require a resolvable rest transition at nonzero coupling and agreement between the measured clock-rate ratio and proper time across the controlled kinematic range.
3. **Test the relational interpretation.** Use an independently calibrated reference clock to compare the same two events and their readouts across observer frames. If the proposal also attributes the origin of time itself to the mixing, derive the clock correlations from the physical constraint or update rule and check their dependence on the choice of reference clock. A walk with a prescribed step time calibrates the emergence of an operational clock on the excitation. [Relational clock and rod](#dynamical-rod-on-a-nonuniform-clock-slice) · [Gravitational clock and release control](05_joint_response.md#clock-redshift-free-fall-and-tides)

#### Composite clocks and relational time

🔴 [Later] Test whether confinement or recurrence of lightlike modes can supply the stable excitation and readable clock in the previous benchmark. First compare two free null packets with equal laboratory energies \(E\) and opening angle \(\alpha\). Their total four-momentum gives \(Mc^2/(2E)=\sin(\alpha/2)\) and their center of energy moves at \(V/c=\cos(\alpha/2)\). The center has \(d\tau/dt=\sin(\alpha/2)\) for \(0<\alpha\leq\pi\). Use this unbound pair as a control with timelike total momentum and no recurring confined signal. Calculate the mass and centroid motion from conserved energy and momentum. [Internal energy and gravity](05_joint_response.md#internal-energy-inertia-and-gravity)

Use a two-mirror light clock as a positive control. With mirror separation \(L\) in the apparatus rest frame, the elapsed laboratory time between successive returns to the emitting mirror is \(2\gamma L/c\), where \(\gamma=(1-V^2/c^2)^{-1/2}\). Compare transverse and longitudinal orientations and use the same emission and return events in both observer descriptions. For a microscopic candidate, derive the interactions that confine the modes, including the energy and stresses of the confining degrees of freedom. Measure the composite pole or lifetime and the recurring readout separately. Vary the confinement at fixed total rest energy where possible to test whether the proposed clock depends on that structure. [Proper-time reference](https://ocw.mit.edu/courses/8-033-introduction-to-relativity-and-spacetime-physics-fall-2024/mit8_033_f24_lec_full.pdf#page=32)

Use a finite Page–Wootters history as a relational control. On a cyclic clock of \(N\) readings, let \(S_C|n\rangle=|n+1\bmod N\rangle\). For a unitary \(U\) and a seed satisfying \(U^N|\psi\rangle=|\psi\rangle\), the normalized history

$$
|\Psi\rangle=\frac{1}{\sqrt N}\sum_{n=0}^{N-1}|n\rangle\otimes U^n|\psi\rangle
$$

satisfies \((S_C\otimes U)|\Psi\rangle=|\Psi\rangle\). Conditioning on the clock reading \(n\) recovers \(U^n|\psi\rangle\). This construction uses an input update rule and cyclic ordering. In a candidate for the emergence of time, derive the clock readout and matter dynamics from a physical constraint, leaving physical tick duration and limiting speed to operational calibration. Compare two physically different clock subsystems at matched events, control their resolution, and predict dimensionless ratios of tick counts and propagation distances after one calibration. Require the same relational predictions within errors. A reference-dependent rescaling of the update labels leaves the origin of physical time open. [Page and Wootters, evolution from stationary observables](https://doi.org/10.1103/PhysRevD.27.2885) · [Relational clock and rod](#dynamical-rod-on-a-nonuniform-clock-slice)

## Oriented faces and spatial dimension

🔴 [Later] Give abstract oriented faces the same finite local Hilbert space, with oriented edge incidence specifying their possible couplings. Use a periodic square complex and the square faces of a periodic cubic complex as controls. Both have two-dimensional faces and can carry identical local qubits. For scalar diffusion, form a graph whose vertices are the faces and whose edges join faces sharing an edge, with the same rate per graph edge in both controls. Check the expected diffusion windows \(d_s\to 2\) and \(d_s\to3\) as the periodic lengths grow. Separate mixing-time saturation from the diffusion window. This compares spatial scaling at fixed local state-space dimension. The two real parameters of a pure qubit ray and the three components of its Bloch vector describe the state space.

Test dimension selection with a single declared Hamiltonian or update rule that allows competing connectivities without a spatial embedding, ambient cross product, or prescribed dimension. Record any dimension preference already in the local rules or initial ensembles. Use the known complexes as labeled benchmarks and hold out ruler distances and directional response from the reconstruction. Require agreement between a persistent spectral window, independently measured ball-volume growth, and directional propagation across sizes and initial ensembles. If the model uses the face incidence itself as the spatial complex, also check its links and local topology. A three-dimensional scalar diffusion exponent can arise on a face graph even when its underlying cell complex contains only cells of dimension at most two. Apply the common matter and gravity cone and fixed-volume entropy tests once a candidate supplies the corresponding generator and regional algebra. [Causal and diffusion controls](#correlation-geometry-and-causal-dynamics) · [Entropy-response filter](05_joint_response.md#entropy-response-filter)

### Orientation and spin controls

🔴 [Later] Check orientation conventions before interpreting a sign as a physical symmetry. For the signed face-to-edge boundary matrix \(B_2\), independent face reorientations act as \(B_2\mapsto B_2 S\), where \(S\) is diagonal with entries \(\pm1\). The face operator \(B_2^{\mathsf T}B_2\) then transforms by conjugation by \(S\). Test spectra and observables with their state and operator coordinates transported together. Any proposed active symmetry must specify how it acts on physical observables. Test charge conjugation through reversal of a conserved charge, spatial parity through inversion of reconstructed polar vectors, and spin through coherent rotation. An \(SU(2)\) spinor gives \(U(2\pi)=-I\) and \(U(4\pi)=I\). Use a coherent reference branch to resolve the relative sign, and check composition of rotations about different axes. Supplying a spinor as an input gives a calibration. A candidate explanation requires the rotation action to follow from its generator. [Lorentzian and gravitational controls](#spinor-kinematics-and-a-gravitational-test)

## Spinor kinematics and a gravitational test

🔴 [Later] Use the two-component proposal as a flat Lorentzian calibration. With the Pauli matrices, verify \(\det(X^0 I+X^i\sigma_i)=(X^0)^2-|\mathbf X|^2\) and its invariance under \(X\mapsto SXS^\dagger\), \(S\in SL(2,\mathbb C)\). Nonzero spinors give rank-one \(\psi\psi^\dagger\) on the future null cone, and the zero spinor gives the origin. Positive sums give the positive-semidefinite cone, which includes future timelike vectors. Signed spectral combinations span all Hermitian matrices. If a microscopic proposal identifies the signs with physical energies, test the generator's lower bound and vacuum stability after imposing its constraints. Quadratic Born weights, the Lorentzian determinant, and entropy area scaling each have their own mathematical test.

For the gravitational comparison, specify a nondegenerate coframe and a local spin-frame connection or a microscopic rule that computes them independently. Check the spin-frame gauge transformation, the flat causal cone, and the linearized curvature using parallel transport around small loops. Compare the independently reconstructed tidal tensor and the two physical TT modes with the existing reference calculations for the same metric and source. Advance to the entropy filter only after the candidate supplies a regional algebra, an independently specified generator, and a common matter and gravity cone. [Clock and tidal control](05_joint_response.md#clock-redshift-free-fall-and-tides) · [Joint gravitational response](05_joint_response.md#joint-response-checks)
