# Independent review of PC-091115

I checked the quantifiers in [proposal #9756](https://github.com/OpenRSI-Foundation/physics-commons/issues/9756), the local [LP](../LP.md), [MESH](../MESH.md) and their uses in [HOLES](../HOLES.md). I found no blocking step. The conclusion concerns the first eigenvalue itself at every sufficiently small radius, uniformly over all cell areas, lattice shapes and motifs. It improves the proposal's conditional inverse-eigenvalue estimate with additive error. It also implies uniqueness up to Euclidean motion of the point set.

## 1. Minorant and arithmetic

The transform of \(P_0\) follows by \(u=\lambda/t\), giving \(\int_0^1e^{-\lambda s u}\,du\). The radial Fourier transform is involutive with the stated convention. Substitution into \(K\) gives \(0<\widehat K\le 1/(4\pi^2|\xi|^2)\) off zero. On \(s\ge\epsilon\) the two terms have common denominator \(\lambda s\) and the exponentials cancel. Subtracting the proposed interpolant algebraically gives
\[
 40\pi(K-f)=10P_0-g_0-\mathcal T g_1,\qquad
 40\pi\widehat f=g_1+\mathcal T g_0-10P_1 .
\]
Thus the sign on side one, the factor of ten on both sources and the cutoff independence of the spatial slack agree. The cutoff changes no positive data. No derivative constraint on the pressure is needed here. In particular the earlier Morse argument concerning the dual origin is excluded.

The unsigned moment recursion has boundary term \(e^{-x}\lambda^k\) on both sides, since the side-one density is \(1/\lambda\) and the side-zero density is \(1/t\). Integrating the derivative of \((t/(x+t))^n\) gives \(J_n=n(I_{n-1}-I_n)\). Combining with \(J_n-J_{n+1}=xI_n\) gives the continued fraction as written. Its ratios lie strictly between zero and one, providing outward initial bounds for every positive \(x\).

I checked the finite-column signs, the order of direct and transformed waves in the common spectral arrays, the fit at positive nodes and the radius cells against [MORSE](../SUPPORTING_MORSE.md) §§2–7. The odd indices and all indices from 126 onward contain precisely the terms needed after removing the undamped direct slow part. The fast coefficient sum and the slower coefficient both fall below the bounds used in the contraction, so (M3) applies. The tighter estimate \(.024\cdot .054>.0003\) controls the unbounded part of the axis. The measured seam minimum exceeds .054. The residue cover supplies the triangular and dual triangular contacts.

The finite Taylor cells cover through \(21+1/8\), with contacts in this range only at centers. The weighted source tail uses positive exponents \(t-h\) in the uncut extension even on the side with a smooth cutoff. Every actual interval starts at or above \(2^{-10}\), so this use of the extension is valid. The midpoint dot-product enclosure uses the real part with the negative imaginary spectral coordinate and the positive imaginary kernel coordinate. At a contact the jets deleted from the finite approximation are restored by the exact vanishing jets and the second derivative bound for the correction. The derivative bound through \(2^{-10}\) costs below two units for the nonsource terms. The positive primal source grows toward zero. On the dual side the lower bound \(10e^{-\lambda/1024}/(2\lambda/1024)\) holds even in the transition zone of the cutoff. This covers the entire low-frequency interval and makes the small Fourier ball available to MESH.

I reran the following two commands locally with assertions enabled, from the LP directory.

~~~sh
python3 -B scripts/norms.py
python3 -B scripts/log_lp.py
~~~

Both exited successfully. The second program gave the following rounded diagnostics.

| Side | Initial cells | Final cells | Minimum certified normalized lower endpoint | Fast coefficient sum | Tail bound |
|---|---:|---:|---:|---:|---:|
| Spatial | 132 | 152 | \(8.63041959\cdot10^{-6}\) | 4.19933 | 0.00006618 |
| Fourier | 132 | 152 | \(9.66407931\cdot10^{-6}\) | 3.80367 | 0.00006066 |

In the two last columns I rounded upward. The coefficient \(\gamma\) was approximately .02489819733 on both sides. The polynomial identity and correction estimate give exact inequalities independently of the displayed decimals. This check used the supplied integer-interval implementation. I did not write a second arithmetic library or independently audit every elementary function in the shared arithmetic code.

## 2. Mesh and count per period

All counts must use the planar lift, quotienting the first index by the period group. This convention correctly counts short translates of the same representative. In (2) of MESH, after removing large weight errors and close pairs among the surviving weights, every remaining point near a removed large-error site belongs to a separated set. Packing bounds their number even if the removed sites cluster. Squaring the bad mass of a small square costs only bad squared weights and the close-pair slack. A truncation in interaction distance before averaging on expanding squares makes the convolution estimate independent of the torus aspect ratio. In (3) the weighted Fourier estimate uses the positive minimum of \(\widehat f\) on a fixed small ball. Absolute convolution row sums on separated sites suffice for removing good weight errors.

In a zero-error local limit the distance condition implies integrality of squared lengths in the additive span after scaling by \(\ell^{-1}\), by polarization. Two independent points force discreteness by the dual-basis bound. The reduced basis area bound and density one force covolume one in the original scale. The convolution identity then excludes every omitted lattice point using \(\psi(0)>0\). The uniform tolerance follows by contradiction on expanding balls. The nonzero jump at \(\sigma\) cannot create a spurious zero because both one-sided slacks there are bounded below. The compactness argument uses only separated good points. Arbitrary bad clusters do not enter it.

The six triangles of a passing vertex have strictly empty closed circumdisks except for their defining points. The covering by passing stars cannot create crossing edges or extra interior vertices, by the strict supporting-plane test. A boundary edge cannot have a passing endpoint. Thus the area outside the mesh is bounded using the fixed neighborhoods of failed points and (3), including the empty case. Twice the sum of edge errors differs from the triangle-incidence sum by the boundary contribution \(O(D)\). Since an equilateral triangle of side \(\ell\) has area \(1/2\), the single-edge derivative is \(1/(3\ell)\). The incidence count and the quadratic edge bound then give (5). This handles nonzero pressure.

## 3. Rotation-dependent comparison and the linear term

On the good part of the mesh the sixth-power average is smooth as an orientation modulo rotations by \(\pi/3\). Its derivatives are controlled uniformly on a small fixed tolerance box. Under reflection the average is conjugated in reflected coordinates, so the rotated dihedral reference profile is covariant. The same argument applies to the \(C^2\)-valued fields, with the norm invariant under changes of reference axes.

A disk of radius \(2000L\) at an included center contains no boundary edge or failed vertex. The flat development has trivial continuation around each vertex by valence six. A contraction within the disk proves consistency for any two edge paths. Inverse lifting of a reference segment of length at most \(500L\) has length at most \(1000L\). A physical radial segment of length at most \(200L\) develops inside that reference ball. Applying the selected inverse branch gives the original path by uniqueness. These bounds give an injective recovered patch even if a larger development could overlap itself. The cosine-law path construction has polynomial losses: each orientation is a sum of \(O(L^2)\) angles and each position is a sum of \(O(L^2)\) edge vectors with these angles. This avoids an exponential product of local distortion constants in differentiating the extension to incompatible lengths.

For an explicit double count, write \(a_L(e)\) for the scalar linear coefficient at the undirected reference edge \(e\) in the chart centered at zero, extended by zero outside the patch. Averaging over the centered dihedral group leaves the value at every compatible configuration unchanged, by simultaneous orthogonal invariance. Thus \(a_L(Se)=a_L(e)\) for each centered dihedral symmetry \(S\). The full coefficient at a reference edge \(e\) is
\[
                        \sum_{p\in A}a_L(e-p).
\]
Translation simply reindexes this finite sum, and dihedral symmetry takes each nearest-neighbor direction to every other one. It is therefore constant on edges. For a physical edge outside the \(30000L\)-neighborhood of failed vertices, the origin of any contributing patch is at most \(80L+O(\ell)\) away. These origins and the paths needed for their \(40L\) reference charts are covered by the common development about the edge. Their charts differ only by lattice isometries. The converse lifting gives each contributing reference origin once. If a short period identifies several of them, the ordered incidences with edges in the lift still have these multiplicities. Reindexing by edge orbits gives the same total as reindexing by origin orbits. Edges near failed vertices cost \(O(L^2D)\) times a polynomially bounded coefficient and a bounded length error. The common coefficient times the sum of all edge errors is controlled by (5). This proves the scalar cancellation without assuming the interaction symmetric under interchange of its two arguments. Only the squared row bound is needed for function-valued rows. The arbitrary Schwartz decay absorbs the finite polynomial losses in both bounds.

## 4. Use for the spectral problem

The zero-parameter comparison in HOLES pairs the zero-mass shape errors with the entire rotated reference field, so the singular self field cancels. The good site \(H^{-1}\) cost absorbs both the \(O(r^2)\) quadratic and the \(O(r)\) linear errors. At a bad site positivity suffices for close pairs, and the bad weighted square bound suffices for all other errors. The resulting coefficient of \(\sum(m_i-1)^2\) is \(I-f(0)\), which diverges for the fixed cutoff. I verified the fixed-defect inequality (8).

For the positive-parameter comparison the identity \(b\widehat Q=-(1-l)\widehat w\) on nonzero modes and \(\int w\,dZ=0\) give the exact residual \(N\sum_{k\ne0}l|\widehat w-\widehat Z|^2\), including resonance. At the triangular array differentiation of the constant potential yields \(j q+b\zeta\) in multiplier notation. Its test against \(\zeta\) gives the claimed norm by Cauchy–Schwarz with weights \(s^{-1},s^{-3}\). This ensures the uniform off-site derivative bounds needed by MESH. The combined self contribution is bounded by subtracting the reference off-site sum from the full equality. The good cutoff disks are disjoint in the lift, and the smoothed union cutoff at bad centers has area controlled by the bad count even for short periods. The dual norm in (14) includes the constant mode, so no reciprocal-length lower bound is required. The fixed defect controls the cost after completing the square. Finally integrating (9) to \(\lambda_A\) and using (8) forces zero defect if \(\lambda_P\ge\lambda_A\). The local-limit lattice argument applies directly to the lift at zero defect. I did not rely on the cited external Gaussian optimality conjecture.
