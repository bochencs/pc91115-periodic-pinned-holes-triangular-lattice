# Small circular Dirichlet holes and the triangular lattice

**Theorem.** There is an absolute \(r_0>0\) such that for \(0<r<r_0\) every admissible periodic pattern of density one satisfies
\[
                     \lambda_P(r)\le\lambda_A(r).
\]
Equality holds precisely for translates and rotations of the triangular lattice \(A\) of covolume one. The period lattice, its area \(N\), and the motif are unrestricted.

More precisely, for the chosen period lattice \(\Gamma\), take the minimum \(D_0(P,\Gamma)\) of (1) of [MESH](MESH.md) over periodic nonnegative weights of sum \(N\). This is an attained minimum by compactness and convergence of the finitely many periodized pair coefficients. This definition uses the chosen cell and the fixed auxiliary kernels. The following estimate holds separately for every period lattice of the pattern. For the same range of radii,
\[
             \lambda_P(r)^{-1}-\lambda_A(r)^{-1}\ge D_0(P,\Gamma)/(8N).
\]
The geometric conclusions of MESH apply to any minimizing weights.

We use the resolvent of Zhang and Cui, [PC-91115, #9756](https://github.com/DelicateNorman/periodic-spin-wave-pinning/blob/915b9cb397a44fc5e17cf1ff757ebc6c9fb04a0e/proof.tex), §§1–2. The two other inputs are the [logarithmic minorant](LP.md) and the [periodic comparison lemma](MESH.md). The minorant has its own interval certificate. We do not assume universal optimality for Gaussians.

The argument uses the **same geometric defect** for all spectral parameters. At zero we obtain a strictly positive multiple of the defect in the inverse-frequency comparison. At positive parameter the derivative can lose at most a constant times the defect. In particular there is no additive error per defect-free site. A zero-mass correction from the triangular problem is essential to the derivative estimate.

## 1. Resolvent and conventions

Write \(L=-\Delta\), and suppress \(r\). On the perforated torus, for \(0\le\mu<\lambda_P\), solve
\[
 (L-\mu)u=1,\qquad u|_{\partial\text{holes}}=0 .
\]
Extend by zero, write \(\langle u\rangle=N^{-1}\int u\), and set
\[
 w=\frac{u}{1+\mu\langle u\rangle},\qquad c_P=\langle w\rangle,\qquad
 Q=\frac{1-(L-\mu)u}{1+\mu\langle u\rangle}.
\]
Testing against the negative part and using the first eigenvalue shows \(u\ge0\). The charge \(Q\) is a positive measure supported on the closed disks. Its numerator is unit density inside and \(-\partial_n u\) times arclength on the circles with \(n\) pointing into the holes. Its total mass after normalization is \(N\). For fixed geometry the boundary is smooth, so these measures lie in \(H^{-1}\). For each parameter strictly below the first eigenvalue they depend differentiably on it, including their smooth boundary densities, by the resolvent identity and elliptic regularity.

Use the Fourier phase \(-2\pi i k\cdot x\) and coefficients normalized by \(1/N\) on the torus. Write \(\alpha=4\pi^2|k|^2\). Then
\[
 \widehat Q(0)=1,\qquad \widehat Q(k)=-(\alpha-\mu)\widehat w(k)
                     \quad(k\ne0),\qquad
 c'_P=\sum_{k\ne0}|\widehat w(k)|^2,\qquad
 c_P(\lambda_P-)=\lambda_P^{-1}.                                \tag{1}
\]
Indeed \(\partial_\mu\langle u\rangle=\langle u^2\rangle\) by self-adjointness. The ground state has nonzero overlap with the constant source, so \(\langle u\rangle\) diverges at the endpoint.

For a real even Fourier symbol \(b\) write
\[
 E_b(X,Y)=N\sum_k b(k)\widehat X(k)\overline{\widehat Y(k)},\qquad
 E_b(X)=E_b(X,X).
\]
The multiplier is denoted by \(b(D_x)\). These unnormalized energies count each ordered pair. We use only real distributions. The kernels used below have smooth symbols of orders \(-2,-4\) or lower with uniform derivative estimates. Their inverse transforms are smooth and rapidly decreasing with all derivatives off a neighborhood of zero. This follows by applying sufficiently many frequency derivatives before Fourier inversion, also after multiplying by powers of \(k\). Periodizing a kernel computes the displayed energy by summing the ordinary plane pairings over all copies. One proof first smooths the distributions, uses Fourier series for the convolution, and passes to the limit in Sobolev duality and in the uniformly summable separated tails. All singular self pairings used here are continuous on \(H^{-1}\times H^{-1}\) and involve smooth volume densities or smooth circle densities. For the logarithmic kernel they also agree with the integrals, by local integrability on the disk and on the circle.

For \(\mu=0\) on every torus, and for \(0\le\mu<\lambda_A<1\) on \(A\), all nonzero modes have \(\alpha>\mu\). On those modes the potential \(\widehat Q(k)/(\alpha-\mu)\), with zero constant coefficient, equals \(c_P-w\). It is constant \(c_P\) on every disk, including its boundary. Thus
\[
               c_P=\sum_{k\ne0}\frac{|\widehat Q(k)|^2}{\alpha-\mu}
                                                     \tag{2}
\]
in these cases. The restriction \(\lambda_A<1\) below causes no loss since \(\lambda_A\to0\). For example take a test function rising logarithmically from zero at \(r\) to one at fixed small distance from the center, and one beyond. Its Dirichlet energy tends to zero and its squared norm tends to one.

## 2. Quantities fixed at zero parameter

In this section and §§3–4 use \(\mu=0\). Split \(Q\) into its measures \(Q_i\) in individual disks, translated to the origin in the plane. Set \(m_i=Q_i(1)\). Use exactly the defect \(D\), good and bad sets \(G,B\), and orientations \(R_i\) of [MESH](MESH.md), computed using these masses. In particular \(D\) does not change later when \(\mu\) varies.

Use \(K,f,h,\sigma\) of that lemma. With \(a=\sqrt3/2\), the logarithmic certificate gives
\[
 \widehat K>0,\quad \widehat K(k)\le 1/\alpha\ (k\ne0),\qquad
 \widehat K(k)=1/\alpha\quad(a|k|^2\ge 2^{-10}),\qquad
 \widehat K\asymp (1+\alpha)^{-1}.
\]
We fix the cutoff once. Hence
\[
 N c_P(0)\ge E_{\widehat K}(Q)-N\widehat K(0),                   \tag{3}
\]
with equality for \(A\). Write \(q\) for the centered unit charge in its single disk at \(A\), lifted to the plane. It is invariant under the dihedral group by uniqueness of the resolvent. The potential of the full triangular array of these charges for \(K\) is constant on its disk by (2), up to the fixed zero mode. In particular, for every rotated copy \(q_i=R_i q\), its self potential plus the potentials at all other points of \(R_i A\), with the same orientation, is constant on the closed disk.

Write
\[
 I=\iint K(v-u)\,dq(u)dq(v),\qquad
 \mathcal B_x(\nu,\tau)=\iint K(x+v-u)\,d\nu(u)d\tau(v).
\]
Then \(I\to\infty\) because \(K(x)=-\log |x|/(2\pi)+O(1)\) and the support diameter is \(2r\). Circular symmetry of the disk is used to rotate charges, without assuming that the charge itself is radial.

For a zero-mass distribution \(\eta\) in the disk and a smooth test \(\phi\) there, the following estimate will be used with tests defined through radius \(2r\):
\[
 |\langle\eta,\phi\rangle|\le Cr\|\eta\|_{H^{-1}(\mathbb R^2)}
                      \sup_{|z|\le 2r}|\nabla\phi(z)|.             \tag{4}
\]
Subtract \(\phi(0)\) and insert a smooth cutoff through radius \(2r\), one on a neighborhood of the disk, with first derivative bounded by \(C/r\). The resulting \(H^1\) norm is bounded by the stated factor by area scaling in two dimensions. All applications take \(r\ll\sigma\).

## 3. Comparison at zero, treating arbitrary charge shapes

For good sites let \(\eta_i=Q_i-m_i q_i\), \(t_i=\|\eta_i\|_{H^{-1}(\mathbb R^2)}\). Then \(\mathcal B_0(\eta_i,\eta_i)\ge c t_i^2\) by the symbol bound. For bad sites alone we have
\[
                    \mathcal B_0(Q_i,Q_i)\ge m_i^2(I-Cr).          \tag{5}
\]
Indeed expand around \(m_i q\). Drop the nonnegative quadratic remainder. In the linear term the self potential of \(q\) is a constant minus the other triangular potentials. Their gradients on the disk are uniformly bounded by packing and smooth kernel decay. The signed difference has total variation at most \(2m_i\) and mass zero.

For any ordered pair involving a bad site at center distance \(d\), positivity and the mean-value theorem give a lower bound on its interaction of
\[
       m_i m_j\{f(x_j-x_i)+h(x_j-x_i)-Cr(1+d)^{-6}\}.
\]
Indeed for \(d<\sigma\) use \(K>\sup|f|+2\) through \(2\sigma\), and for \(d\ge\sigma\) use the smooth derivative bound. The total error from these pairs and (5) is \(O(rD)\) by MESH (2), separation and bounded weights on \(G\), and \(\sum_{B}m_i\le CD\).

On good pairs define the scalar correction
\[
 U(x,R,S)=\mathcal B_x(Rq,Sq)-K(x),\qquad |x|\ge\sigma .
\]
Its smooth seminorms in MESH §3 are \(O(r)\), by differentiation under the integral using the size of the support and the total mass. This includes orientation derivatives. The off-diagonal good interactions for the comparison charges are exactly \(m_i m_j(f+h+U)\). Moreover, with \(U_*=\sum_{p\in A\setminus0}U(p,1,1)\),
\[
              \sum_{i,j\in G}'m_i m_j U(x_j-x_i,R_i,R_j)
                            =N U_*+O(rD).                        \tag{6}
\]
For unit weights this is MESH (6). Expand the weights using \(m_i-1\). The quadratic error is \(O(rD)\) by absolute row sums and (1) of MESH. In either linear term the row deviations from \(U_*\) cost \(O(rD)\) by Cauchy–Schwarz and MESH (6), using symmetry under interchange of sites. The constant part costs the same since \(\sum_G(m_i-1)=-\sum_B(m_i-1)=O(D)\).

It remains to bound the shape errors on the good sites. For distinct good centers,
\[
        |\mathcal B_{x_j-x_i}(\eta_i,\eta_j)|
                    \le Cr^2 t_i t_j (1+|x_i-x_j|)^{-6}
\]
by (4) applied twice. This costs \(Cr^2\sum t_i^2\). In the linear term, add the good self contribution to the good off-diagonal contributions. The resulting sum is twice the pairing of \(\eta_i\) with
\[
   m_i K*q_i(u)+\sum_{j\in G}'m_j(K*q_j)(x_i+u-x_j)
\]
summed over \(i\in G\). Subtract \(m_i\) times the full rotated triangular comparison potential centered there. This has zero pairing with \(\eta_i\). The self terms disappear exactly. The remaining smooth fields \(V_i\) have
\[
                   \sum_{G}\|V_i\|_{C^1(|u|\le\sigma/4)}^2\le CD. \tag{7}
\]
For unit weights apply the row estimate of MESH (6) to the off-site potentials in central coordinates. The bounded derivatives needed there follow by separation. For the weight errors at \(j\) use the majorant \(C(1+|x_i-x_j|)^{-6}\) with bounded row and column sums, and for the central weight error use the bounded reference row. This proves (7). By (4) the entire linear loss is bounded by \(Cr\sqrt{D\sum t_i^2}\), which is absorbed by half the good quadratic self term and \(Cr^2D\).

## 4. The strict defect bound

Combining these estimates and dropping the remaining positive shape cost gives
\[
 E_{\widehat K}(Q)\ \ge\
     I\sum_i m_i^2+\sum_{i,j}'m_i m_j(f+h)(x_j-x_i)+N U_*-CrD .
\]
On \(A\) the energy per cell is
\(I+\widehat f(0)-f(0)+U_*\), by the two contact conditions and Poisson summation. Subtract \(N\) times this value and use (3). The result is
\[
 \begin{split}
 N(c_P(0)-c_A(0))
   &\ge (I-f(0))\sum_i(m_i-1)^2+\mathcal G
                  +\sum_{i,j}'m_i m_j h(x_i-x_j)-CrD\\
   &\ge \tfrac12 D                                                  \tag{8}
 \end{split}
\]
for all sufficiently small \(r\). The cutoff and all constants are fixed independently of the period.

## 5. A derivative bound without any lower bound on a reciprocal period

Let \(0\le\mu<\min(\lambda_P,\lambda_A)\), with \(\lambda_A<1\). Use \(Q,w\) at the current parameter, while keeping \(D,G,B,R_i\) fixed from parameter zero. We now prove
\[
                       N(c'_P(\mu)-c'_A(\mu))\ge -CD.             \tag{9}
\]
No estimates on the masses or angular distribution of the current charges at \(P\) will be needed.

Take a fixed smooth cutoff \(0\le\theta\le1\) equal to zero for \(\alpha\le2\) and to one for \(\alpha\ge3\). Use the symbols
\[
 s=\alpha-\mu,\qquad
 j=\frac{\theta}{s^2}+\frac{1-\theta}{(1+\alpha)^2},\qquad
 b=sj,\qquad l=1-s^2j .
\]
The first term is defined as zero on the support of \(1_{\alpha\le2}\), including when \(s=0\). We have \(j\asymp(1+\alpha)^{-2}\), \(0\le l\le1\), \(l\) smooth of compact support. On nonzero reciprocal vectors of \(A\) the symbols are \(1/s^2,1/s,0\), respectively.

For a real zero-mass test measure \(Z\) on the disks of \(P\), formed from smooth volume and boundary densities, (1) implies
\[
 \begin{split}
 N c'_P&\ge \Phi_P(Q,Z)-N j(0),\\
 \Phi_P(X,Z)&=E_j(X)+2E_b(X,Z)-E_l(Z).                            \tag{10}
 \end{split}
\]
Indeed \(w\) vanishes on the disks so \(\int w\,dZ=0\). Thus \(E_b(Q,Z)\) equals the pairing of \(l(D_x)w\) with \(Z\), since on nonzero modes \(b\widehat Q=-(1-l)\widehat w\). Subtracting the right side from the left in (10) gives \(N\sum_{k\ne0}l|\widehat w-\widehat Z|^2\). This remains valid on resonant modes \(s=0\).

For the triangular array at this parameter write \(q\) for the unit charge on the centered disk and \(\zeta=\partial_\mu q\). Both have dihedral symmetry and \(\zeta\) has mass zero. They give equality in (10) for \(A\). More importantly the periodic field
\[
               j(D_x)q+b(D_x)\zeta=C_*:=j(0)+c'_A(\mu)
                  \quad\text{on the centered disk}               \tag{11}
\]
is constant there. Here the symbols act on the full triangular array. Differentiate the nonzero-mode potential of (2), which equals \(c_A-w_A\), and add the zero mode \(j(0)\). The identities hold up to the circle by continuity of the potentials or by the differentiated resolvent.

All constants needed from (11) are uniform. First \(c'_A\le\sum_{A^*\setminus0}s^{-2}\le C\) by \(|\widehat q|\le1\). Testing (11) with \(\zeta\) and applying Cauchy–Schwarz gives
\[
        \sum_{A^*\setminus0}\frac{|\widehat\zeta|^2}{s}
               \le \sum_{A^*\setminus0}\frac{|\widehat q|^2}{s^3}\le C.
                                                                    \tag{12}
\]
Hence the single-disk \(\zeta\) has bounded \(H^{-1}(\mathbb R^2)\) norm by a fixed cutoff inside a cell. It acts uniformly on smooth tests there. The same is true of rotations and their angular derivatives, by transferring these derivatives to the test. In particular (4) applies to \(\zeta\). All off-site pairings between rotated copies of \(q,\zeta\) with kernels \(j,b,l\) satisfy the smooth seminorm bounds of MESH §3 at separation \(\sigma\). Indeed \(q\) has mass one, (12) controls \(\zeta\), and the kernels and their derivatives are uniformly rapidly decreasing away from zero. These remarks also apply to the \(C^2\)-valued off-site fields in (11).

## 6. Replacing the array and absorbing its field error

Use only the good centers, with **unit** weights. At each place the rotated pair \(R_i q,R_i\zeta\), with the center translated to \(x_i\). Denote the two resulting arrays by \(X,Z\), respectively. The symbol \(Z\) in (10) will mean this array. From MESH (6),
\[
                    \Phi_P(X,Z)=N\Phi_A(q,\zeta)+O(D).          \tag{13}
\]
For the off-diagonal part use the smooth ordered interactions just described. Their simultaneous orthogonal invariance follows from radial symbols and dihedral symmetry of the profiles. The self term has the same value at every site and is uniformly bounded. To see the latter, subtract the bounded reference off-diagonal sum from \(\Phi_A(q,\zeta)=c'_A+j(0)\). This avoids any separate estimate of the singular self cross term. There are at most \(CD\) omitted sites.

Put \(\eta=Q-X\), of total mass \(\#B\), and \(W=j(D_x)X+b(D_x)Z\). We claim there is a function \(V\) on the full period torus with
\[
     V=W-C_*\ \text{on every closed disk},\qquad
                    \int(|V|^2+|\nabla V|^2+|\nabla^2 V|^2)\le CD. \tag{14}
\]
For each good site subtract the full reference field (11) centered and rotated there. The difference contains no self term, and is smooth on the ball of radius \(\sigma/4\). By the row bound of MESH (6), the sum of its squared \(C^2\) norms there is \(\le CD\). This comparison uses one copy of the reference orientation at every reference site. Multiply by fixed smooth cutoffs equal to one on the smaller disks, supported in these disjoint balls. Their sum has the asserted cost and agrees on all good disks by (11).

The bad centers stay at distance at least \(\sigma\) from good centers. On their \(\sigma/3\)-neighborhood the \(C^2\) norm of \(W-C_*\) is uniformly bounded by packing, smooth kernel decay and (12). Choose a periodic cutoff equal to one on the bad disks, supported in this neighborhood, with uniformly bounded first two derivatives. For example convolve the indicator of their centers' \(\sigma/5\)-neighborhood with a smooth unit-mass bump of radius \(\sigma/20\). The support area per period is at most \(C\#B\). Multiply the field there by this cutoff and add it to the good contributions. This proves (14) without any separation requirement among bad sites.

Since \(\eta\) is supported on the disks, Sobolev duality for \(j\asymp(1+\alpha)^{-2}\) gives
\[
 \left|\int W\,d\eta-C_*\#B\right|
       =\left|\int V\,d\eta\right|
       \le E_j(\eta)^{1/2}
           \left(N\sum_k j(k)^{-1}|\widehat V(k)|^2\right)^{1/2}
       \le C\sqrt{D E_j(\eta)} .
\]
The Fourier norm here includes the constant mode and its comparison to (14) is independent of the periods. Expanding \(\Phi_P(Q,Z)\) leaves the constant part (13), twice this field pairing, and the positive quadratic term \(E_j(\eta)\). Completing the square costs at most \(CD\). Using (10) at \(P\) and its equality at \(A\) proves (9).

## 7. Conclusion

For \(\lambda_P\ge\lambda_A\), (1), (8) and (9) give
\[
 \lambda_P^{-1}\ge c_P(\lambda_A-)
  \ge \lambda_A^{-1}+\big(\tfrac12-C\lambda_A\big)D/N .
\]
The factor is at least \(1/4\) for all sufficiently small \(r\), independently of the pattern. Thus \(D=0\) and the eigenvalues agree. At zero defect all weights are one, all distinct squared distances are in \(\ell^2\mathbb N_{>0}\), and (3) of MESH gives \(\psi*\mu_P=1\). Its §2 forces the full triangular lattice after a rigid motion. Conversely taking any period cell of this lattice preserves the first eigenvalue, for example by lifting the strictly positive ground state. If \(\lambda_P<\lambda_A\), integrate (9) up to \(\lambda_P\) instead. From (8) and the same choice of radii,
\[
    \lambda_P^{-1}\ge c_A(\lambda_P)+D/(4N)
       \ge\lambda_A^{-1}-C_1(\lambda_A-\lambda_P)+D/(4N),
\]
where \(C_1\) is the uniform bound for \(c'_A\) from §5. Shrink the radius range to have \(C_1\lambda_A^2\le1\). The identity
\(\lambda_A-\lambda_P=\lambda_A\lambda_P(\lambda_P^{-1}-\lambda_A^{-1})\)
gives the asserted quantitative bound since \(D\ge D_0(P,\Gamma)\).
