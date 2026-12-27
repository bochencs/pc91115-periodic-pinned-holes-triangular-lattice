# Independent check of the small-hole comparison

Independent step-by-step audit of `HOLES.md` (§§1–7), `MESH.md`, and `LP.md` against OpenPhysics Commons PC-91115 (Issue #9756) and Zhang and Cui's fixed note (`proof.tex` at commit `915b9cb397a44fc5e17cf1ff757ebc6c9fb04a0e`, §§1–2). This review does not duplicate the integer certificate for LP or the separate full mesh audit.

**Result.** I found no remaining obstruction in §§1–7 of HOLES with those two inputs. The proof covers arbitrary torus shapes and period-dependent motifs. The quantitative bound holds per chosen period. The period dependence matters, as shown in §5 below.

## 1. Equation, signs and normalization

With the outward normal pointing into each hole, the distribution \(Lu\) of the zero extension includes \(\partial_n u\) times boundary arclength. The negative sign in the definition of the charges thus makes them positive. The mean of \(1-(L-\mu)u\) is \(1+\mu\langle u\rangle\). The normalized charges have total mass \(N\), and the nonzero-mode sign is \(\widehat Q=-(\alpha-\mu)\widehat w\). Direct differentiation gives
\[
 c'_P=\frac{\langle u^2\rangle-\langle u\rangle^2}{(1+\mu\langle u\rangle)^2}.
\]
Only fixed admissible geometries require resolvent differentiability and ground-state overlap. The unnormalized energy uses the factor \(N\) because of the normalized Fourier coefficients. The zero mode contributes \(N\widehat K(0)\) in (3) and \(Nj(0)\) in (10), with no extra area factor in either formula.

The equality in (3) for \(A\) uses \(a|k|^2\ge1\) at every nonzero reciprocal lattice point. Its full \(K\)-potential is \(c_A(0)+\widehat K(0)-w_A\), constant on the entire closed disk. Rotation preserves the disk and this comparison, without rotating the ambient torus or requiring a radial charge.

## 2. Lower bound at zero

For a zero-mass charge variation \(\eta_i\), the cutoff test in (4) has amplitude \(O(r\sup|\nabla\phi|)\), gradient \(O(\sup|\nabla\phi|)\) and support area \(O(r^2)\). This yields the factor \(r\) with the plane \(H^{-1}\) norm. Positivity and the fixed lower bound on the symbol control each self variation by \(c\|\eta_i\|_{H^{-1}}^2\).

For bad circles the full lattice comparison removes the self potential from the linear term. The other potentials have a bounded gradient, the signed variation has mass zero and total variation at most \(2m_i\), hence the loss is \(O(rm_i^2)\). For bad interactions the two ranges \(d<\sigma\) and \(d\ge\sigma\) cover all cases. In the former \(d+2r<2\sigma\) suffices. In the latter the derivative estimate includes the summable tail. MESH (2) controls the bad-bad sum, and the good sites have bounded weights and a uniform packing bound, so the total loss is \(O(rD)\), even for clusters near tangency.

For the good correction \(U\), translation and orientation derivatives up to order two are \(O(r)\) in the required seminorms. Every differentiation of rotated offsets carries an \(O(r)\) factor, and derivatives only in the separation use subtraction of the point kernel. Put \(e_i=m_i-1\). The quadratic perturbation in (6) costs \(O(r\sum_G e_i^2)\), and the two linear terms each split into
\[
 U_*\sum_G e_i+\sum_G e_i(u_i-U_*).
\]
The first term is \(O(rD)\) by mass conservation and the bad count and masses. The second has that bound by the squared row estimate. Interchanging an ordered pair preserves \(U\), including the simultaneous sign change of its separation. The argument includes a point paired with its distinct periodic images.

For good charge-shape errors, applying (4) twice gives the mixed \(r^2 t_i t_j\) estimate by a second derivative of the kernel. Summing over the separated lift absorbs this into the self costs. The linear term includes the self term exactly once in each order. Subtracting \(m_i\) times the *whole* triangular field removes the singular self term. The row comparison in central axes gives (7) for unit weights, and bounded row and column sums control the additional \(e_i,e_j\) contributions in squared norm. The resulting \(O(r\sqrt{D\sum t_i^2})\) loss costs a fixed fraction of the positive self cost and \(O(r^2D)\). There is no term proportional to \(rN\).

Finally the ordered \(f\) sum off the diagonal equals \(N\widehat f(0)+\mathcal G-f(0)\sum m_i^2\). The reference off-diagonal sum is \(\widehat f(0)-f(0)\) by contact and Poisson summation. Therefore the coefficient of \(\sum(m_i-1)^2=\sum m_i^2-N\) is \(I-f(0)\). It diverges to positive infinity. The other two defect terms have coefficient one before the \(O(rD)\) loss, which proves (8) with \(1/2\).

## 3. Differentiated potential and resonance

The symbols \(s,j,b,l\) obey \(s^2 j=1-l\) everywhere, with \(0\le l\le1\) since \(|s|\le1+\alpha\) in the range at issue. On nonzero modes \(b\widehat Q=-(1-l)\widehat w\). For any allowed \(Z\) of zero mass, vanishing of \(w\) on its support gives
\[
 E_b(Q,Z)=E_l(w,Z),\qquad
 Nc'_P-\Phi_P(Q,Z)+Nj(0)
       = N\sum_{k\ne0}l|\widehat w-\widehat Z|^2.
\]
Thus the sign of the cross term in \(\Phi\) is positive. At \(s=0\) one has \(\widehat Q=0,\ b=0,\ l=1\). The square identity uses the summed vanishing pairing, and holds even when a reciprocal frequency is exactly resonant. No division by the possibly small \(s\) occurs on the arbitrary torus.

On \(A\) all nonzero modes have \(l=0\). Differentiating \(\widehat q/s\) gives \(\widehat q/s^2+\widehat\zeta/s\), including a positive sign in both terms. Since the differentiated \(w_A\) still vanishes on the closed disk, the field in (11) equals \(j(0)+c'_A\) there. Pairing with \(\zeta\) kills this constant and yields
\[
 H:=\sum_{k\ne0}|\widehat\zeta|^2/s
  =-\operatorname{Re}\sum_{k\ne0}\widehat q\,\overline{\widehat\zeta}/s^2
  \le H^{1/2}\left(\sum_{k\ne0}|\widehat q|^2/s^3\right)^{1/2}.
\]
The right series is uniformly bounded because \(|\widehat q|\le1\) and \(A^*\) is fixed. A fixed cutoff on a cell of \(A\) transfers (12) to the single-disk \(H^{-1}\) bound. For off-site derivatives involving rotations, apply the angular derivatives to smooth tests. This avoids needing uniform total variation of \(\zeta\). Uniform estimates on the smooth kernels away from the origin follow from the symbol bounds, including for \(l\) at low frequencies.

## 4. Variable geometry and endpoint

Use only the \(\mu=0\) labels and unit copies at good sites. The whole ordered off-site expression in \(\Phi_P(X,Z)\) satisfies MESH (6). Its self expression stays bounded by subtracting the uniformly bounded off-site reference sum from \(j(0)+c'_A\). Thus (13) costs \(O(D)\). On every good disk the field difference from the full triangular comparison has a cancelled self term. The sum of its squared \(C^2\) norms on disjoint fixed neighborhoods is \(O(D)\). Disjointness of those neighborhoods holds on the lift, including translations of the same disk. If a period is shorter than \(\sigma\), every point is bad and this step is empty.

The bad cutoff may be formed on the plane from the periodic indicator and a fixed compact bump. Its derivatives have bounds given by the \(L^1\) norms of derivatives of the bump even when many periodic copies overlap. Its area per cell is bounded by a sum over all lifted balls, giving \(O(\#B)\) by unfolding. The uniform \(C^2\) bounds of \(W-C_*\) in this region follow from separation from all good copies. This proves (14) with no injectivity-radius assumption.

At current parameter \(\eta=Q-X\) has total mass \(N-\#G=\#B\). Hence
\[
 \Phi_P(Q,Z)-\Phi_P(X,Z)=E_j(\eta)+2C_*\#B+2\langle V,\eta\rangle.
\]
The middle term is nonnegative. The last pairing is bounded by \(C\sqrt{D E_j(\eta)}\) via Fourier Cauchy–Schwarz including the constant mode. Comparison with the displayed \(H^2\) integral follows directly from Parseval and \(1/j\lesssim(1+\alpha)^2\) on each frequency. No geometry-dependent Sobolev embedding constant enters. Completing the square proves (9).

Taking \(\lambda_A\) sufficiently small gives \(1/2-C\lambda_A\ge1/4\). If \(\lambda_P\ge\lambda_A\), monotonicity and the endpoint imply equality and zero defect, forcing the triangular lattice by MESH. Otherwise
\[
 (1+C_1\lambda_A\lambda_P)(\lambda_P^{-1}-\lambda_A^{-1})\ge D/(4N).
\]
The prefactor is at most two if \(C_1\lambda_A^2\le1\). This gives the stated \(1/8\) constant and remains valid for every fixed choice of period.

## 5. Why the optimized defect must specify its period

The revised version makes the period explicit. The issue affects the auxiliary quantity even for a single lattice. Here is a counterexample to period independence.

Fix the cutoff and \(\sigma\) of MESH. For \(d=\sigma/(2m+1)\) take the density-one rectangular lattice \(P=d\mathbb Z\times d^{-1}\mathbb Z\), with \(0<r<d/3\). Define \(H(0)=1+f(0)\) and \(H(x)=f(x)+h(x)\) off zero. The defect per point is the weighted \(H\)-energy per point minus \(1+\widehat f(0)\). Primitive-cell weights must all equal one. Double the period along the short direction and assign weights \(1+\varepsilon(-1)^j\), \(0<\varepsilon<1\), at sites \((jd,k/d)\). The defect per point changes by
\[
             \varepsilon^2\sum_{j,k\in\mathbb Z}(-1)^j H(jd,k/d).
\]
All terms with \(k\ne0\) have total absolute sum tending to zero by rapid decay, bounding the sum in \(j\) by \(C_M d^{-1}(1+|k|/d)^{1-M}\). The smooth \(f\) contribution on \(k=0\) tends to zero by Poisson summation. The remaining constant part through \(|j|\le2m\) contributes one. The two outer alternating tails begin at \(\sigma\) with a minus sign. Their sum tends to \(-(K-f)(\sigma)\). Indeed pair consecutive terms and integrate the derivative on alternating intervals of mesh \(d\), which in the limit gives half the integral of that derivative per side. Thus the full limit is \(1-(K-f)(\sigma)<0\) by the choice of \(\sigma\). The doubled cell strictly reduces the optimized defect per point for sufficiently large \(m\). This leaves the bound in the revised statement intact because it is asserted for each period separately.
