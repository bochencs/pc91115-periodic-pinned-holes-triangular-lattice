# A sharp minorant for the planar logarithmic energy with a low-frequency cutoff

Use the Fourier phase \(-2\pi i x\cdot\xi\), the triangular lattice \(\Lambda\) of spacing one, \(a=\sqrt3/2,\ \lambda=\pi/a\) and \(A=a^{-1/2}\Lambda\) of area one. For a radial function let \(s=a|x|^2\), and likewise \(s=a|\xi|^2\) on the dual side. Define the Fourier operator \({\cal T}\) in this convention so that \({\cal T}(e^{-ts})=(\lambda/t)e^{-\lambda^2 s/t}\).

Fix \(0<\epsilon\le2^{-10}\) and a smooth cutoff \(\chi\) on the nonnegative half-line, valued in \([0,1]\), one on \([0,1/2]\) and zero on \([1,\infty)\). Put
\[
 P_0(s)=E_1(\lambda s)=\int_\lambda^\infty e^{-ts}dt/t,\qquad
 P_1(s)=\frac{-e^{-\lambda s}}{\lambda(s+\epsilon\chi(s/\epsilon))},\qquad
 K=\frac{P_0-{\cal T}P_1}{4\pi}.
\]
The function \(K\) has the singularity \(-\log|x|/(2\pi)\) plus a smooth function near zero, and decays rapidly at infinity with all derivatives. Its Fourier transform is positive and satisfies
\[
 \widehat K=\frac1{4\pi}\left(\frac{1-e^{-\lambda s}}{\lambda s}-P_1(s)\right)
         \le\frac{1}{4\pi^2|\xi|^2}\quad(\xi\ne0),
\]
with equality for \(s\ge\epsilon\). Indeed transform inside the integral for \(P_0\) using absolute integrability.

**Claim.** There is a radial Schwartz function \(f\) such that \(K-f\ge0\) off zero, \(\widehat f\ge0\) everywhere. The two residuals vanish on all nonzero vectors of \(A,A^*\) respectively. In both cases their complete zero set is given by \(s\in\mathcal N\), the positive integers with residues
\[
                 0,1,3,4,7,9,12,13,16,19,21,25,27,28,31
                       \pmod {36}.
\]
Both residuals have strictly positive second derivative in \(s\) at one. In particular squared distance \(2\) in the spacing-one normalization is excluded, and \(\widehat f>0\) on \(0\le s<1\). The spatial residual is independent of \(\epsilon,\chi\). On every compact subset of \(0\le s<1\) the spectral lower bound is uniform in these choices.

## 1. Infinite interpolation

Use [MORSE](SUPPORTING_MORSE.md) §§2–5 with its Gaussian columns, data coordinates, \(h=.34\pi,\ H=.54\pi\), and fixed matrix bounds (M2). The only sources now are \(F_j=10P_j\). Solve for \(g_0,g_1\) exactly as there, with
\[
 f=(g_0+{\cal T}g_1-{\cal T}F_1)/(40\pi).
\]
The two normalized residuals (M1) are \(40\pi e^{hs}(K-f)\) and \(40\pi e^{hs}\widehat f\). The cutoff on \(P_1\) does not affect any of the positive contact data, so the interpolants \(g_j\) are independent of it. No pressure equation or equality at the dual origin is used.

For \(s\ge1\), the two damped sources \(e^{hs}F_j\) and their first two derivatives are bounded in absolute value by \(100 e^{-(\lambda-h)(s-1)}\). Indeed their unsigned densities are \(10/t,10/\lambda\) for \(t\ge\lambda\). Bound the two by \(10/\lambda\) and integrate with weights \(1,t,t^2\) at \(s=1\). This proves the required tail target norm \(<10^{-18}\) in (M2) by the same geometric estimate. The verifier below bounds the fast coefficient sum per side by 5, \(.024<\gamma<.025\), and the spectral mass per side by 150. Thus the contraction bound of MORSE §4 applies, with the same correction bound (M3). The infinite series and transforms are Schwartz, as is \(P_1\).

At \(s\ge21\), after excluding the direct slowly damped term \(\gamma P\), the remaining normalized second derivative divided by 2 has magnitude less than .0003. The finite wave part contributes less than .0001 by the verifier. The source and (M3) each contribute less than .0001 by their bounds above. The double zeros and \(.024\cdot.054>.0003\) then give strict positivity away from \(\mathcal N\) and quadratic contact at those nodes, by MORSE §5.

## 2. Reproducible finite bounds

Run the following from this directory with Python 3 and assertions enabled.

~~~sh
python3 -B scripts/norms.py
python3 -B log_lp.py
~~~

The second command uses [log_lp.py](scripts/log_lp.py), the fixed dyadic matrices in [arith.py](scripts/arith.py) and the fit and radial arithmetic from [morse.py](scripts/morse.py). It supplies the two sources above in place of the Morse sources. There is no parameter interpolation. All asserted bounds use integer interval endpoints before any decimal display. The output is in `scripts/log_lp.py` output.

For \(s\ge2^{-10}\), put \(x=\lambda s,\ b=e^{-x}\). Let \(M_{j,k}\) be the unsigned source moment before multiplication by 10, inserting \(t^k\) in its Laplace integral. Thus \(M_{0,0}=E_1(x)\), \(M_{1,0}=b/x\), and
\[
           sM_{j,k+1}=b\lambda^k+(k+j)M_{j,k}.
\]
This follows by integration by parts. To enclose \(E_1(x)\), set
\[
 I_n=\int_0^\infty e^{-t}\frac{t^n}{(x+t)^{n+1}}dt,\qquad
 J_n=\int_0^\infty e^{-t}\left(\frac{t}{x+t}\right)^n dt.
\]
Then \(I_0=e^x E_1(x)\), \(J_n-J_{n+1}=xI_n\), \(J_0=1\), and \(J_n=n(I_{n-1}-I_n)\) for \(n\ge1\) by integration by parts. Consequently
\[
 r_n=I_n/I_{n-1}=\frac{n}{x+2n+1-(n+1)r_{n+1}},\qquad
                 E_1(x)=b/(x+1-r_1).
\]
Use the rigorous starting enclosure \(0\le r_{n+1}\le1\). The number of backward steps affects precision only.

The cells on both sides partition \([2^{-10},7/8]\), then use centers \(j/4\) for \(4\le j\le84\) with radius \(1/8\). Thus every contact in the range is a center. For center \(c\) and radius \(r\), \(7r\le r_0=c-2^{-11}\). The sum of source Taylor coefficients in absolute value weighted by \(r_0^k\) is at most \(6000\), by evaluating the damped uncut Laplace integrals at \(s=2^{-11}\) and using \(10\cdot 2^{11}/\lambda<6000\). One uses the uncut analytic extension for this estimate only. For a contact put \(m=2\), otherwise \(m=0\). After deleting the first \(m\) terms and dividing by the offset to power \(m\), the degree-20 truncation costs less than \(10^{-10}r^{-m}\) by
\[
       6000/7^{21}+150e^{13/8}(13/8)^{21}/21!<10^{-10}.
\]
The evaluation of the Taylor coefficients by enclosed dot products and (M3) for the remaining infinite correction are precisely those of MORSE §§6–7. At a contact apply (M3) to the divided difference using the vanishing true jets. Horner interval evaluation with bisection certifies all 132 original cells per side. Each side used 152 final intervals. The smallest lower bounds exceed \(8.63\cdot10^{-6}\) and \(9.66\cdot10^{-6}\).

Finally at \(s=2^{-10}\) both normalized residuals exceed 10. For smaller \(s\), the normalized spectral terms excluding the source have derivative at most \(150\cdot13+1\) by (M3). The primal source increases as \(s\) decreases. Thus the primal inequality extends down to zero. On the dual side the normalized positive source contribution for \(s\le2^{-10}\) is at least \(10e^{-\lambda/1024}/(2\lambda/1024)>1000\). The remaining terms are bounded in magnitude by 151. This proves the claim.
