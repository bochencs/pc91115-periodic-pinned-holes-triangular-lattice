# Surface-order coercivity and unrestricted perturbations of a planar triangular crystal

## 1. Result and analytic inputs

This note takes a sharp positive-definite lower bound at **one reference potential** as input. Its conclusions apply to general small weighted \(C^2\) perturbations, including perturbations with nonzero pressure at the old lattice spacing. The proof needs no new Fourier interpolation for a perturbed potential. It controls arbitrary finite configurations, including ones with arbitrarily close pairs.

Use units in which the reference spacing is one. Let \(\Lambda=\mathbb Z(1,0)+\mathbb Z(1/2,\sqrt3/2)\), \(a=\sqrt3/2\) and
\[
 e(v)=\tfrac12\sum_{p\in\Lambda\setminus\{0\}}v(|p|),\qquad
 E_v(X)=\sum_{i<j} v(|x_i-x_j|).
\]
Fix \(0<s<1/4\) and \(q>3\). On \(r\ge s\) set
\[
 \|w\|_q=\max_{0\le k\le2}\sup_{r\ge s}
                    (1+r)^{q+k}|w^{(k)}(r)|.
\]
The assumptions on the reference \(v\) are as follows.

1. It is smooth, tends to \(+\infty\) at zero, is negative for \(r\ge1\), and has finite \(\|v\|_q\). Dilation \(v(br)\) is continuous at \(b=1\) in this norm. A finite analogous third-derivative bound suffices.
2. There is a continuous real radial positive-definite \(f\) on the plane with \(f(0)=-2e(v)\). On \([s,\infty)\), \(B=v-f\) is nonnegative and vanishes at all nonzero lattice lengths. Its zeros are confined to squared distances in a subset of \(\mathbb Z_{\ge1}\) omitting 2. Near 1, \(B(r)\ge c(r-1)^2\). Take \(s\) sufficiently small that \(v(r)\ge f(r)+2\) for \(0<r\le s\).
3. For any locally finite set containing 0 with all distinct distances in that zero set and at most three unit neighbors of 0, the half-sum of interactions from 0 exceeds \(e(v)\) by a fixed positive gap.

These are precisely the local inputs needed here. For the Mie examples of PC-6135 contribution #6981 they come from its (C2)–(C4) and its strict primal curvature on the first contact interval, using the length unit \(a_*\). In (C4) the required separation follows from the zero set itself. No quantitative bound on \(f\) at infinity is assumed. The numerical certificate at a chosen base potential is separate from the arguments below.

Define the capped reference \(v_0=f+1\) at \(0<r<s\) and \(v_0=v\) elsewhere. Let
\[
                      D(X)=E_{v_0}(X)-N e(v).
\]
The following three estimates hold for every finite set \(X\) of \(N\ge1\) distinct particles.

* \(D(X)\ge c\sqrt N\).
* One can remove at most \(CD(X)\) particles to get a separated set with a triangular mesh. At most \(CD(X)\) of the remaining particles lack a full nearly regular six-triangle star. The sum of squared deviations of mesh edge lengths from one is at most \(CD(X)\).
* For every \(w\) of finite \(\|w\|_q\), extend it by zero for distances \(<s\). If
\[
                 \sum_{p\ne0}|p|\,w'(|p|)=0,                 \tag{1}
\]
where lattice sums use \(\Lambda\), then
\[
          |E_w(X)-N e(w)|\le C\|w\|_q D(X).                 \tag{2}
\]
The last estimate applies to signed perturbations with no transform condition. The cutoff at \(s\) need not be continuous.

Consequently there is \(\eta>0\) with the following property. Suppose a smooth physical potential \(V\) tends to \(+\infty\) at zero, is strictly negative for all sufficiently large distances and satisfies
\[
       V(r)\ge f(r)+ 3/2\quad(0<r<s),\qquad
                         \max_{0\le k\le2}\sup_{r\ge s/2}(1+r)^{q+k}|V^{(k)}(r)-v^{(k)}(r)|<\eta .                   \tag{3}
\]
Then a spacing \(b\) near one gives, with \(V_b(r)=V(br)\), the global lower bound
\[
             E_{V_b}(X)-N e(V_b)\ge D(X)/2 .                 \tag{4}
\]
In particular the potential is stable, the unconstrained minimum \(e_N(V)\) is attained, and
\[
          c\sqrt N\le e_N(V)-N e(V_b)\le C\sqrt N .           \tag{5}
\]
The strict tail sign in (3) is only needed for attainment. For an actual open ball with that sign one can take a Mie base with attraction exponent \(q\) and the norm above.

For every \(R\ge1,\ 0<\delta\le1\), except at most
\[
         C\delta^{-2} R^2\log(2+R)
          \big(E_{V_b}(X)-N e(V_b)\big)                      \tag{6}
\]
centers, there is a centered rotated triangular lattice matching \(X\) around that particle to accuracy \(\delta\) in both directions through radius \(R\). A point within the radius on either side has a partner at distance at most \(\delta\) on the other side, allowing that partner outside the radius. For exact minimizers one may let \(R^2\log(2+R)=o(\sqrt N)\) and choose \(\delta\to0\) while retaining \(1-o(1)\) of the centers. Every sequence with \(o(N)\) excess over the minimum also admits diverging radii and vanishing error on this fraction. Undo the fixed length unit \(b\) to obtain the unscaled local limit in physical coordinates.

## 2. Counting defective particles without separation

Write \(B_0=v_0-f\) and \(H_i=\sum_j f(x_i-x_j)\). Positive definiteness gives
\[
 D=\tfrac12\sum_{ij} f(x_i-x_j)+\sum_{i<j}B_0(|x_i-x_j|).
\]
Both terms are nonnegative. Discard the set \(A\) of sites incident to a distance \(<s\) or with total incident slack above 1. Thus \(|A|\le 4D\). The remaining set \(S\) is \(s\)-separated, and every point of \(S\) is at distance at least \(s\) from every other point of \(X\).

The absolute row sums of the Gram matrix restricted to \(S\) are bounded by a constant. Indeed \(|f|\le|v|+B_0\) on these off-diagonal pairs, the slacks sum to at most one, and separation bounds the sum of \(|v|\). For a vector supported on \(S\), apply Cauchy–Schwarz in the full positive semidefinite form against the vector of all ones. Taking a supremum over unit vectors gives
\[
                      \sum_{i\in S}|H_i|^2\le CD .            \tag{7}
\]
Also \(\sum_{i\in S,j\in A}|v(|x_i-x_j|)|\le C |A|\) by packing around each \(j\). Consequently for each fixed \(\epsilon>0\) at most \(C_\epsilon D\) sites of \(S\) fail
\[
      \left|\sum_{j\in S\setminus\{i\}}v(|x_i-x_j|)-2e(v)\right|
                                                  \le\epsilon. \tag{8}
\]
Here we used \(H_i=f(0)+\sum_{j\ne i}(v-B_0)(|x_i-x_j|)\) on \(S\) and the global slack sum.

We justify a finite-radius criterion. A centered zero-slack limit satisfying (8) with zero error has at least four unit neighbors by assumption 3. Some pair of these makes a unit triangle with 0. Otherwise their pairwise inner products are at most \(-1/2\) since squared distance 2 is excluded. Four such vectors have sum of negative squared length. For unit triangle vectors \(b_1,b_2\), every other point \(z\) has \(k=2z\cdot b_1,\ m=2z\cdot b_2\) integers. Then \(3|z|^2=k^2-km+m^2\), so \(3\mid k+m\), and the coefficients \((2k-m,2m-k)/3\) are integers. Thus the set is in a rotated \(\Lambda\). Any vacancy strictly increases the interaction sum at 0 by negativity. The limit is therefore the full lattice.

For any fixed small tolerance this forces agreement with a rotated lattice through radius 5 whenever (8) holds with sufficiently small fixed \(\epsilon\) and all pairs in a sufficiently large fixed centered ball have slack below \(\epsilon\). Otherwise take the radius to infinity and \(\epsilon\downarrow0\). Separated sets have a locally convergent subsequence by successive compact-ball extraction. The slack has a positive lower bound in a neighborhood of \(s\), so its possible jump there causes no problem. The tails of (8) converge uniformly by packing. The resulting full lattice contradicts failure of local agreement. The number of failed centers is \(O(D)\) by (8), the slack bound and bounded multiplicity at fixed radius.

Choose tolerance so small that each passing point has precisely six neighbors within \(1\pm h\), for fixed \(0<h<10^{-2}\) in the quadratic interval, forming an almost regular hexagon. Consecutive neighbors are joined by edges of lengths in the same interval. The six triangles with the center have empty closed circumdisks except for their vertices, by the strict gap on the regular lattice. These assertions follow by taking the initial tolerance sufficiently small compared to \(h\). Call the failed sites \(F\). Take the union of these six triangles over all passing sites, counting each triangle only once. The interiors are disjoint. Indeed lifting sites to \((x,|x|^2)\) makes each such empty-circle triangle a strict lower face. Write \(\Omega\) for the union. A boundary edge has both ends in \(F\), since otherwise an endpoint has its full star. Site degrees are bounded by separation. Thus
\[
   {\rm Per}(\Omega)\le CD,\qquad
   \#\{T\}=2N+O(D),\qquad
   \sum_{\text{edges }e}(|e|-1)^2\le CD .                    \tag{9}
\]
The middle identity counts incidences. The last uses \(B_0\). If \(D\) is a sufficiently small multiple of \(N\), area is at least \(cN\) and the planar isoperimetric inequality gives \(D\ge c\sqrt N\). Larger \(D\) already satisfies the bound.

For \(w\) in (2), the sum involving discarded sites costs \(O(\|w\|_q D)\). For pairs with \(S\) this is immediate. For pairs in \(A\), use squares of diameter below \(s\), with counts \(n_j\) from \(A\). Then \(\sum n_j^2\le |A|+2D\) by close-pair slack. Apply \(2n_j n_l\le n_j^2+n_l^2\) and the summable row bound for the spatial weight. No separation of discarded sites was used.

## 3. Charts and a local rotation estimate

On each mesh triangle \(T\) let \(G_T\) be the gradient of the affine map from a unit equilateral triangle to \(T\), using a consistent positive orientation. Different reference labels conjugate
\[
 H_T=(G_T^{\mathsf T}G_T-I)/2
\]
by lattice rotations, preserving its trace and norm. Values of the quadratic form on the three unit edge directions determine a symmetric matrix. By (9),
\[
         \sum_T |H_T|^2\le CD,\qquad
         J_T=\det G_T=1+\operatorname{tr}H_T+O(|H_T|^2).
                                                                    \tag{10}
\]
All gradients and inverse gradients have norm below 2. This follows by taking \(h\) small.

Here are details of the chart construction used at scale \(R\ge1\). A disk of radius \(1000R\) about a passing site, with no failed site within \(1002R\), lies entirely in the mesh by the boundary description. Each vertex met inside the disk has six incident triangles. Develop the physical mesh there to the equilateral tessellation by putting the center at 0 and extending by adjacency. The extension is single-valued on the disk. Indeed each open edge has a consistent planar chart and each interior vertex has one by its six triangles. Continuing along homotopic paths gives the same chart by subdividing a homotopy into small rectangles contained in these neighborhoods. The disk is simply connected. This gives a local homeomorphism \(P\) with piecewise affine slope of norm below 2, and likewise for its local inverses.

A path starting at 0 in reference space of length at most \(300R\) lifts uniquely from the center, since lifted length is at most twice that and continuation stays in a compact subdisk. This follows first on local inverse neighborhoods, then by the Cauchy criterion at a possible terminal time. Straight reference radii define a continuous inverse branch \(y\) on \(B_{200R}\) by local continuation along each compact radius. For a physical point within \(80R\) the image of its radial segment lies there. Uniqueness of the lift along this image shows that \(y\) recovers the original point. Thus in the smaller region vertices and triangles in both directions correspond exactly. For any physical point inside the disk, distance of its image from 0 is at most twice its physical distance. All lattice placements in an overlap differ by a lattice isometry locally; a given lifted segment can therefore be computed using either chart whenever it stays there.

We give a two-dimensional rigidity argument to state the needed constants independently of the chart size. On concentric disks of radii \(r,2r\) for a positive-orientation piecewise affine map \(y\), some \(Q\in SO(2)\) satisfies
\[
    \int_{B_r}|\nabla y-Q|^2
          \le C \int_{B_{2r}}\operatorname{dist}^2(\nabla y,SO(2)).
                                                                    \tag{11}
\]
Rescale to \(r=1\), regard \(y\) as complex-valued and put \(g=y_z,\ h_1=y_{\bar z}\). The right-hand integral before the constant equals twice the sum of the squared norms of \(|g|-1\) and \(h_1\). On the plane let \(T\) be the Fourier multiplier with symbol \(\sigma(\partial_z)/\sigma(\partial_{\bar z})\) away from 0. It is an \(L^2\) isometry. Then \(H=g-T(1_{B_2}h_1)\) is holomorphic in \(B_2\) by the distributional Cauchy–Riemann equation. The norm of \(|H|-1\) is bounded by the sum of the original norms. For that sum small enough, \(H\) is uniformly close on \(B_1\) to the unit phase of \(H(0)\). This qualitative statement follows by normal compactness on smaller disks from the \(L^2\) bound and the fact that any limiting holomorphic function has constant modulus one. Rotate by the inverse phase and write \(H=1+u\) after rotation. By integration of \(u^2\) over \(B_1\) and reality of \(u(0)\), \(\|\Im u\|_2\le\|\Re u\|_2\). Use
\(2\Re u=|H|^2-1-|u|^2\) and absorb \(\|u\|_\infty\|u\|_2\). This gives the desired linear norm estimate. When the original sum is bounded below by the fixed threshold, a triangle inequality with any unit phase suffices. This proves (11).

A useful consequence in the chart of a site \(x\) is
\[
 \sup_{|z|\le 8R}|y(z)-x-Qz|
 \le C\sqrt{\log(2+R)}
       \left(\sum_{T:\,T\cap B_{100R}(x)\ne\varnothing}|H_T|^2
                           \right)^{1/2}.                         \tag{12}
\]
Apply (11) on reference radii \(20R,40R\) and use (10). For \(u=y-Qz\), compare its value at a point \(z\in B_{8R}\) to its mean on \(B_{16R}\) by integration on line segments. The bound is \(C\int_{B_{16R}}|\nabla u(w)|/|w-z|\,dw\), by polar integration from \(z\). Outside the unit disk about \(z\) use Cauchy–Schwarz. Inside that unit disk, the gradient is constant on each of a bounded number of whole unit triangles in \(B_{20R}\), so its supremum is bounded by a constant times its \(L^2\) norm there. Compare also at 0. This proves (12).

Exclude centers in \(A\) or within \(1002R\) of \(A\cup F\). There are at most \(CR^2D\) by packing on \(S\). Each remaining center has the chart and no discarded particles nearby. Sum the squared right side of (12) over centers, using multiplicity \(O(R^2)\). Where the bound is below \(\delta\), all reference vertices through radius \(R\) have physical partners, and all physical vertices through that radius lift to reference vertices of radius at most \(2R\). This proves (6) with \(D\) in place of the energy difference, and gives (6) once (4) holds.

## 4. Long-range comparison

We prove (2) for \(\|w\|_q\le1\), using ordered pairs. Only distances \(\ge s\) matter on \(S\). For the estimates on \(S\) alone extend \(w\) smoothly to zero on \(r\le s/2\) with a bounded \(C^2\) norm, for example by matching the quadratic Taylor polynomial at \(s\) and cutting off. Split the extension into dyadic radial functions \(W=W_R\), \(R=1,2,4,\ldots\), supported in \(R/2\le r\le2R\) except for the first term, using differences of smooth cutoffs equal to one through radius 1 and zero from radius 2. Write also \(W(x)=W(|x|)\). Thus
\[
 |D^j W|\le C R^{-q-j}\quad(0\le j\le2),\qquad
 I_R=\int_{\mathbb R^2} W,\qquad
 L_R=\sum_{p\ne0}|p|W'(|p|).
\]
For each scale we claim
\[
 \sum_{i,j\in S} W(x_i-x_j)
  =N\sum_{p\in\Lambda}W(p)
    +\tfrac14 L_R\sum_T\operatorname{tr}H_T
    +O(R^{3-q}D).                                               \tag{13}
\]
There is no diagonal contribution. The extra power of decay needed here compared to an absolute count of pairs near defects comes from subtracting a continuous density.

### 4.1. Area contribution

For a mesh vertex \(i\) put mass \(1/6\) uniformly on each of its incident triangles and call this measure \(\nu_i\). For an unused site put zero. The mass is one except at \(O(D)\) sites, and uniformly bounded everywhere. Write \(\rho\,dx=\sum_{i\in S}\nu_i\). Then \(\rho=1/(a J_T)\) inside each triangle, and zero outside the mesh. By (9)–(10)
\[
 \int\rho^2=\sum_T\frac{1}{2a J_T}
       =\frac{N}a-\frac1{2a}\sum_T\operatorname{tr}H_T+O(D),
 \qquad
 \|\rho-a^{-1}1_\Omega\|_2^2\le CD .
\]
A translated difference of the indicator has squared norm at most \(|h|{\rm Per}(\Omega)\), by sweeping the boundary segments through displacement \(h\). Therefore
\[
 \begin{split}
 \iint W(x-y)\rho(x)\rho(y)\,dx\,dy
 &= I_R\int\rho^2-\tfrac12\int W(h)\|\rho(\cdot+h)-\rho\|_2^2\,dh\\
 &=\frac{N I_R}a-\frac{I_R}{2a}\sum_T\operatorname{tr}H_T
                         +O(R^{3-q}D).                          \tag{14}
 \end{split}
\]
The displayed identity does not require any sign restriction on \(W\).

### 4.2. Discrete sum minus area contribution

Subtract the left side of (14) from the left side of (13), pairing \(i,j\) with \(\nu_i,\nu_j\). Pairs with a failed endpoint cost \(O(R^{2-q}D)\) by packing, counting all distances through \(2R+4\). For two passing endpoints the difference costs at most \(CR^{-q-1}\) since the two unit masses move by bounded distances. Thus all rows with \(i\) within \(2000R\) of \(F\) together cost \(O(R^{3-q}D)\). Indeed such rows have at most \(CR^2D\) possible origins. No cutoff is needed in the contributions from the remaining rows.

On the reference lattice let \(\nu_0\) be the uniform probability on the six triangles about 0, equivalently \(1/6\) on each. Its lattice translates sum to \(a^{-1}dx\). For any remaining origin \(i\), choose the chart of §3 with that origin at 0. Its row difference is exactly
\[
 \sum_{p\in\Lambda}\left[
      W(y(p)-y(0))
      -\iint W(y(p+v)-y(u))\,d\nu_0(u)d\nu_0(v)
                 \right].                                      \tag{15}
\]
Only \(|p|\le16R\) are used. Indeed the physical endpoints must be within \(2R+4\) of each other at their vertices. Their reference separation is at most twice that. Conversely points in the reference range belong to the inverse branch, and all stars there are complete. Outside \(16R\) terms are defined to be zero. The reference weights in (15) are exact because affine maps send uniform triangle probabilities to uniform triangle probabilities.

For either segment in (15) write its reference displacement as \(d\), with unit direction \(n\), and \(G\) for the gradient of \(y\) along it. Use parameter \(0\le t\le1\). For an edge segment one may use the average of the two side expansions below, since the tangential derivative is the same. For \(d=0\) take all terms zero. For any one rotation \(Q\) on the chart,
\[
 W(y(z+d)-y(z))
 =W(d)+|d|W'(|d|)\int_0^1 n^{\mathsf T}H(z+td)n\,dt
     + O\left(R^{-q}\int_0^1|G(z+td)-Q|^2dt\right).             \tag{16}
\]
Here \(H=(G^{\mathsf T}G-I)/2\). To see this put \(\bar G=\int_0^1 G\,dt\). The squared-length identity is
\[
 |\bar G n|^2-1
 =2\int_0^1 n^{\mathsf T}Hn\,dt-\int_0^1|(G-\bar G)n|^2dt.
\]
Taylor's formula for \(z'\mapsto W(|d|\sqrt{z'})\) around 1 has first and second derivative bounds \(CR^{-q}\) on the relevant bounded interval of \(z'\ge0\), since \(|d|\le18R\) and \(W\) vanishes near zero. The square of the change in \(z'\) is bounded by \(C\int |G-Q|^2\), proving (16).

The sum of the absolute remainders in (16) is \(O(R^{2-q}D)\). Partition physical space into squares of side \(R\), choosing in each occupied square of remaining origins one such origin as a common chart center. All rows in this square use the same chart up to lattice isometries, since their starts are within \(3R\) in reference coordinates and the segments and stars stay in the chart. Choose \(Q\) from (11) with radii \(30R,60R\). For fixed \(p,u,v,t\), the evaluated positions over the starts are distinct points of a translate of \(\Lambda\). Each reference triangle is used at most a bounded number of times. The segment on an edge can use the two sides with half weights, and its isolated intersections with vertices are null in \(t\). Constant segments have zero remainder. Thus for fixed \(p\), integration and (11) bound the row sum of the gradient terms by a constant times the sum of \(|H_T|^2\) in the physical \(130R\)-neighborhood. Use \(O(R^2)\) choices of \(p\), bounded overlap of these neighborhoods and (10).

The constant term in (15) for each row is
\[
                   b_R=\sum_p W(p)-I_R/a.
\]
It satisfies \(|b_R|\le CR^{1-q}\) by moving the two endpoints within their reference stars. Replacing the remaining row count by \(N\) costs \(O(R^{3-q}D)\), including the discarded and failed points.

It remains to sum the linear terms. On the full reference plane sum the segment coefficients against a matrix field constant on each triangle. The coefficient matrix at each triangle is a scalar multiple of \(I\), the same for all triangles. Indeed the lattice symmetries preserve this rule, including the averaging on edge segments. Rotation by \(120^\circ\) fixing a triangle center forces its symmetric coefficient to be scalar. The trace per primitive cell, by summing translated copies of the segments from one origin, is
\[
 L_R-\frac1a\int_{\mathbb R^2}|x|W'(|x|)\,dx
                      = L_R + 2I_R/a.
\]
For the averaged term this uses \(\sum_p \nu_0(\cdot-p)=a^{-1}dx\) and radial integration by parts. There are two triangles per cell and the identity matrix has trace two. Thus the linear contribution per triangle is
\[
                     \tfrac14 (L_R+2I_R/a)\operatorname{tr}H_T.
\]

For precision in transferring this count, a triangle farther than \(3000R\) from \(F\) has a complete chart about a vertex with all possible contributing starts present. Every contributing segment in (16) stays within physical distance \(50R\) of its start. In the common chart the relevant reference starts are exactly those of the planar count. Indeed they have reference distance at most \(20R\) from that triangle, and hence lift within \(40R\), while all physical starts within \(50R\) are recovered by the chart. The same reasoning bounds the absolute coefficient matrix on every other triangle by \(CR^{2-q}\). If there is a contribution, use the chart of one contributing start. Any other contributing start is within \(100R\) physically. Alternatively extend the chart radii in §3 by a factor \(3/2\), possible since the chosen start is more than \(2000R\) from \(F\). The lifted segments then agree by uniqueness, and the count is bounded by the full planar count with absolute weights. For that count one may fix \(p,u,v,t\) and count the bounded number of translated starts meeting the triangle, then sum over \(O(R^2)\) choices of \(p\). There are at most \(CR^2D\) triangles within \(3000R\) of \(F\) by packing. The sum of \(|H_T|\) there is at most \(CRD\) by (10) and Cauchy–Schwarz. Hence completing the linear sum costs \(O(R^{3-q}D)\).

Adding (14) gives (13) with its exact coefficient. Summing over dyadic scales costs \(O(D)\) since \(q>3\). The coefficient sum is zero by (1). The discarded pairs were estimated at the end of §2, and division by two proves (2).

## 5. Choice of spacing and minimizers

To see strict bulk curvature let \(A(t)=e(v(t\,\cdot))\). For \(t\) near 1 apply the identity of §2 to lattice parallelograms dilated by \(t\). Divide by the particle count and let the side lengths tend to infinity. Absolute summability of \(v\) gives convergence of the left side. Retaining just the six nearest-neighbor slacks gives
\[
                    A(t)-A(1)\ge 3 B(t)\ge c(t-1)^2 .
\]
Real-space derivative bounds allow twice differentiating the series. Hence \(A'(1)=0,\ A''(1)>0\). For sufficiently small \(\eta\), (3) preserves strict convexity and opposite endpoint derivative signs on a fixed short interval about 1. The unique critical spacing \(b\) there satisfies \(|b-1|\le C\eta\). These assertions follow from uniform bounds on both differentiated series.

On \(r\ge s\) take \(w(r)=V(br)-v(r)\). Then (1) holds by the two critical spacing equations. Its norm is small by (3) and dilation continuity. For \(r<s\), continuity of \(f\) and the core condition imply \(V(br)\ge f(r)+1\) when \(br<s\). If \(br\ge s\) for such an \(r\), the same holds by closeness to \(v\) near \(s\) and \(v(s)\ge f(s)+2\). Thus \(E_{V_b}(X)\ge E_{v_0}(X)+E_w(X)\), with \(w\) set to zero in the core. Equation (2) proves (4).

All finite minima now exist. Induct on particle count. Two smaller minimizing clusters placed at a large finite distance have strictly negative cross energy, giving strict subadditivity. In a minimizing sequence the divergence at zero excludes collisions for fixed count. Pass to a subsequence where all distances have limits in \((0,\infty]\). More than one bounded-distance component would contradict strict subadditivity. A single component is compact up to translation and passage to another subsequence.

For the upper bound in (5), use \(N\) lattice points filling a parallelogram of side lengths comparable to \(\sqrt N\) with at most one incomplete row. Translating by any nonzero lattice vector \(p\) loses at most \(C\sqrt N |p|\) points, by counting strips along the sides and the incomplete row. The interaction error is bounded by \(C\sqrt N\sum_{p\ne0}|p|\,|V_b(|p|)|\), finite by \(q>3\). This proves (5). The argument following (12) gives (6). To get counting-measure convergence choose a particle with such an approximation, and pass to a subsequence of the rotations. On bounded sets the retained particles are separated and all discarded particles have been excluded there. Matching to vanishing tolerance is therefore bijective on every fixed compact observation region with a small buffer. Compactly supported continuous tests converge to their sums on the limiting lattice. Its full period group is that lattice since the origin belongs to it.

## 6. Scope

The result transfers a single strictly coercive triangular certificate to an open family, with no sign or moment constraint on the perturbation away from the core. The scalar equation for \(b\) removes the pressure term. None of (7)–(16) invokes optimality of \(X\), an imposed density, a choice of boundary condition, or a bound on the number of grains. The estimate does not identify the optimal surface coefficient, the minimizing macroscopic shape or the orientation of grains at distances comparable to the cluster diameter. The hypotheses still require a reference certificate, and this argument makes no three-dimensional claim.
