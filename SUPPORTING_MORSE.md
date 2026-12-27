# Planar Morse crystallization on a continuous interval

## 1. Result

Use the ordinary radial Morse potential
\[
              V_\alpha(r)=e^{2\alpha(1-r)}-2e^{\alpha(1-r)} .
\]
For every \(4.14\le\alpha\le8\), exact unconstrained planar minimizers exist for every particle count. The energy above the triangular bulk energy is of order \(\sqrt N\). The two-sided estimate (6) in [DEFECTS](SUPPORTING_DEFECTS.md) holds at the equilibrium spacing. In particular every sequence of exact minimizers admits particle-centered, unscaled, locally weak convergence on a subsequence to a rotated triangular lattice. The same local conclusion holds with \(o(N)\) energy excess. The full period group of the limit is that lattice. The proof gives the perturbation result of DEFECTS with the modification for bounded cores in §8 below.

The integer cover uses the modulo-36 Gaussian method of the earlier Mie contribution PC-6135 #6981. The present implementation treats the two incomplete Morse transforms directly. It uses all 14 nonzero residues and a new period-72 factor on each finite basis function. We include the infinite interpolation argument and all estimates needed to use the finite computations.

In the unit triangular lattice \(\Lambda\) of DEFECTS set
\[
 D_j(A)=\tfrac16\sum_{p\in\Lambda\setminus0}|p|e^{-jA(|p|-1)},
 \quad W(r)=D_1 e^{2A(1-r)}-2D_2 e^{A(1-r)},\qquad 4\le A\le8 .
\]
Then \(\sum_{p\ne0}|p|W'(|p|)=0\). We have \(1\le D_2\le D_1\), \(D_1<1.14,\ D_2<1.01\), using monotonicity and the sum at \(A=4\). In the verifier the exact multiplicities through squared length 400 use indices from \(-25\) to 25 since \(i^2+ij+j^2\ge3\max(i^2,j^2)/4\). Beyond that radius the number in \(m\le r<m+1\) is at most \(4(m+3/2)^2\) by disjoint half-unit disks. The sum of these bounds times \((m+1)e^{-4(m-1)}/6\) for \(m\ge20\) is below \(10^{-25}\) by a geometric bound. Put \(K=D_1/D_2,\ \alpha=A+\log K\). Then
\[
                 V_\alpha(Ar/\alpha)=(D_1/D_2^2)\,W(r).
\]
Continuity and the two endpoint inequalities show that the asserted \(\alpha\)-interval is covered.

## 2. Coordinates and targets

Write \(a=\sqrt3/2,\ \lambda=\pi/a\). Work in coordinates of the covolume-one lattice \(a^{-1/2}\Lambda\), putting \(s=a|x|^2\) and also \(s=a|\xi|^2\) on the Fourier side. Use the Fourier phase \(-2\pi i x\cdot\xi\). The radial transform \({\cal F}\) sends \(e^{-ts}\) to \((\lambda/t)e^{-\lambda^2 s/t}\) for \(\Re t>0\) and squares to the identity. The lattice dual is a rotation of the lattice.

For \(B=A,2A\) define
\[
 f_{B0}(s)=\frac{B e^B}{2\sqrt\pi}\int_\lambda^\infty
      t^{-3/2} e^{-B^2/(4t)-st}\,dt,\qquad
 f_{B1}(s)=-\frac{B e^B}{2\sqrt\pi\lambda^2}\int_\lambda^\infty
      t^{1/2} e^{-(s+B^2/(4\lambda^2))t}\,dt .
\]
Then \(e^{B(1-\sqrt s)}=f_{B0}-{\cal F}f_{B1}\). This follows by splitting the elementary Gaussian subordination integral at \(\lambda\) and inverting \(t\) on the lower interval. The full integral identity also follows by the substitution \(u=B/(2\sqrt t)\) and differentiation of the integral of \(\exp(-u^2-c^2/u^2)\) in \(c\ge0\), using \(u\mapsto c/u\). Let \(F_j=D_1 f_{2A,j}-2D_2 f_{A,j}\).

We construct \(g_0,g_1\) to make
\[
 R_j=(-1)^j e^{hs}(F_j-g_j-{\cal F}g_{1-j}),\quad
                    h=.34\pi,\quad H=.54\pi                         \tag{M1}
\]
positive at \(s>0\) except for double zeros on
\[
 \mathcal N=(I+36\mathbb Z)\cap\mathbb N_{>0},\qquad
 I=(0,1,3,4,7,9,12,13,16,19,21,25,27,28,31).
\]
Checking \(i^2+ij+j^2\bmod36\) on the 36 by 36 residue square gives precisely \(I\). Define \(f=g_0+{\cal F}g_1-{\cal F}F_1\). Then the two undamped quantities are \(W(\sqrt s)-f\) and \({\cal F}f\), respectively. We first certify the spatial inequality for \(s\ge1/4\).

## 3. Finite interpolation

Set \(\kappa=\pi/36\) and
\[
 P(s)=\prod_{m\in I}(2\sin\kappa(s-m))^2,\qquad
 P(n+z)=Q_n z^2(1+D_n^*z+O(z^2)).
\]
Here \(Q_n>0\) and \(D_n^*=\sum_{m\in I,\ m\not\equiv n}2\kappa\cot\kappa(n-m)\) are periodic. Use the two coordinate data at a contact
\[
 {\cal J}_{n,b}(u)=\frac{e^{bn}}{Q_n}
                (u(n),u'(n)+(b-D_n^*)u(n)).
\]
For each \(m\in I\) use two finite columns
\[
 C_{m,0}=\kappa^2 P(s)\csc^2\!\big(\kappa(s-m)\big)
       \cos^2\!\big(\kappa(s-m)/2\big),\qquad
 C_{m,1}=\kappa P(s)\cot\!\big(\kappa(s-m)\big)
       \cos^2\!\big(\kappa(s-m)/2\big).
\]
Apparent poles are removable. These are trigonometric polynomials with frequencies \(e^{i\pi t s}\), \(t=j/36,\ |j|\le31\). For the columns multiplied by \(e^{-Hs}\) the \(H\)-coordinate data are the two unit vectors at \(m\) and its translates by 72. They vanish at all other contacts, including \(m+36\). For infinite columns use
\[
                 U_{n,k}=P(s)/(s-n)^{2-k},
       \qquad n\in\mathcal N,\ n\ge36,\quad k=0,1 .
\]
With damping \(e^{-hs}\) their \(h\)-coordinate data are unit vectors at \(n\) only.

Write \(g_j\) as a finite-column sum with damping \(H\), plus \((-1)^{1+j}\gamma P\) and an infinite-column sum both with damping \(h\). The origin coefficients of the finite columns are fixed to \((m_*,0)\) on both sides. Define
\[
 b_j=-\frac{e^h}{Q_1}(F_j'(1)+hF_j(1)),\qquad
 m_*=\tfrac{11}{25}(b_0+b_1),\quad \gamma=\tfrac3{500}(b_0-b_1).
\]
These are choices of coefficients. The remaining equations require the expression in parentheses in (M1) to have zero value and derivative at every positive contact.

For the finite approximation set the infinite coefficients to zero and solve the equations for \(I\setminus\{0\}\) using \(H\)-coordinates. The matrix \(R\) consists of the negative transformed coordinate data of the 28 free finite columns. The columns \(R_0,R_P\) are defined the same way from the fixed first column and the slowly damped \(P\). The solutions for the sum and difference of the two free coefficient vectors are
\[
 (I-R)^{-1}(X_0+X_1+2m_*R_0),\qquad
 (I+R)^{-1}(X_0-X_1+2\gamma R_P)
\]
with \(X_j=({\cal J}_{n,H}F_j)_{n\in I\setminus0}\). This is 'fit' in the verifier. Write \(R_j^0\) for (M1) at this finite approximation. Every damped direct spectral term uses exponent \(b-i\pi t-h\); the transformed term has multiplier \(\lambda/(b-i\pi t)\) and exponent \(\lambda^2/(b-i\pi t)-h\), for damping \(b=h,H\).

## 4. Infinite interpolation and its error

Use maximum over the two sides of the sum of absolute coefficients on each side. Here and below all decimals denoting bounds can be taken as rationals. The checks in 'norms.py' give the following bounds, with derivation below.
\[
\begin{array}{lr}
 \|(I-R)^{-1}\|_1+\|(I+R)^{-1}\|_1 &<21\\
 \|[R_0,\ R,\ R_P]\|_1 &<34\\
 \text{maximum Fourier mass of one finite column}&<58\\
 \text{maximum Fourier mass of one infinite column}&<119\\
 \text{transformed infinite column to finite data}&<1500\\
 \text{transformed infinite column to infinite data}&<10^{-8}\\
 \text{transformed fast column to infinite data}&<7\cdot10^{-18}\\
 \text{transformed slow }P\text{ to infinite data}&<10^{-9}.
\end{array}                                                       \tag{M2}
\]
Finite matrix norms are column sums. Include damping before transformation. The last four bounds use finite data of damping \(H\) and infinite data of damping \(h\).

For details write \(P=\sum_{l=-15}^{15}p_l e^{i\pi ls/18}\). The undamped \(U_{n,k}\) are Fourier integrals over \([-5/6,5/6]\). Subtract the vanishing constant and, for \(k=0\), linear terms at \(n\), and integrate the exponential remainder once or twice. In the two bins of absolute frequency from \((j-1)/18\) to \(j/18\), \(1\le j\le15\), the total variation is at most
\[
  \frac{2\pi^2}{18^2}\sum_{l=j}^{15}(l-j+1/2)|p_l|,\qquad
  \frac{2\pi}{18}\sum_{l=j}^{15}|p_l|
\]
for \(k=0,1\), respectively. This follows by integrating the linear weight \(l/18-t\) or the constant 1 on the positive bin and using symmetry. For unit mass in a bin ending at absolute frequency \(t\), let its damping be \(\pi k'\) and the data damping \(\pi v\). Its transformed contribution at \(n\) in the two coordinates together is at most
\[
 \frac{1+\pi\,4/(3k')+|D_n^*|}{a k' Q_n}
       \exp\!\left[-\pi n\left(\frac{4k'}{3((k')^2+t^2)}-v\right)\right].
\]
Indeed \(|4/(3(k'-it))-v|\le4/(3k')\) in the indicated ranges. Sum over the finite nodes or by a geometric series on each residue from 36 onward. For the slow \(P\), first evaluate the signed frequency sum at each of the first 15 tail nodes and use this absolute bound only from 72. These are the calculations in 'inv_flux' and 'tail'.

The finite solution below has absolute coefficient sums \(<150\) on the fast columns including the two fixed ones and \(.08<\gamma<.15\). For the direct fast columns the aliases in the infinite data have norm per column bounded by
\[
 (1+H-h)e^{-72(H-h)}/(1-e^{-72(H-h)})<4\cdot10^{-20}.
\]
The infinite target data have norm \(<10^{-18}\). For instance \(|e^{hs}F_j(s)|\) with the component signs replaced by absolute values is below \(10^6\) at \(s=1/8\) by the integrals in §2. The multiplied derivative and second derivative at \(s\ge1\) are bounded by \(10^7 e^{-(\lambda-h)(s-1)}\), by retaining exponential decay beyond 1 and absorbing the derivative powers before 1. Use \(Q_n>.157,\ |D_n^*|<3\).

Given an infinite coefficient vector of norm \(t_*\), solve the finite equations again. The finite change has norm at most \(21\cdot1500\,t_*\) by (M2). Update the infinite coefficients using the equations there, whose direct infinite-column block is the identity. This affine map has Lipschitz constant at most
\[
        10^{-8}+21\cdot1500(7\cdot10^{-18}+4\cdot10^{-20})<10^{-7}.
\]
Its value at zero has norm at most \(10^{-18}+150(7\cdot10^{-18}+4\cdot10^{-20})+.15\cdot10^{-9}\). Consequently the exact solution exists with tail norm at most \(1.8\cdot10^{-10}\) and fast correction norm at most \(6\cdot10^{-6}\). The total Fourier masses before damping are finite. Gaussian damping and the transformed exponential decay justify termwise differentiation and the Schwartz bounds on all the interpolating functions on the plane. The same Schwartz bounds hold for \(F_1\) from its integral.

For \(k=0,1,2\) the normalized error obeys
\[
 \frac{|(R_j-R_j^0)^{(k)}(s)|}{k!}
 \le \frac{1}{k!}\left[
 1.8\cdot10^{-10}\,119(3^k+3.5\cdot13^k)
 +6\cdot10^{-6}\,58(3^ke^{-.62s}+2.2\cdot8^k e^{-1.10s})\right].
                                                                    \tag{M3}
\]
This uses precisely the frequency limits \(5/6,31/36\) and multipliers of §3. In particular the least transformed fast decay after extracting \(e^{-hs}\) is \(\pi((4/3).54/(.54^2+(31/36)^2)-.34)>1.10\).

## 5. The origin and the infinite part of the real axis

Let \(L=a^{-1/2}\Lambda\). Poisson summation for \(f\) gives
\[
 \sum_{x\in L} f(tx)=t^{-2}\sum_{y\in L^*}({\cal F}f)(y/t).
\]
Use the functions on the plane in this identity. The derivative on the left at one is zero by the definition of the \(D_j\) and the exact contact jets. All nonzero terms on the right have double zeros there. Differentiation gives \(({\cal F}f)(0)=0\), and then evaluation gives \(f(0)=-2e(W)\). This step requires neither of the positivity conclusions.

On \(s\ge21\) let \(n\ge21\) be a nearest contact. Then
\[
                    P(s)\ge .054(s-n)^2 .
\]
In fact on each half of each gap between successive contacts the quotient is log-concave. The squared sines with no zeros there have concave logarithms. The remaining factor, after division, is a constant times a squared sinc. Its logarithmic second derivative is nonpositive by \(|\sin u|\le|u|\). The endpoint values are \(Q_n\) and the midpoint quotients checked as 'seam' in 'norms.py'.

Remove \(\gamma P\) from \(R_j\). The remaining function still has zero value and derivative at \(n\). For \(s\ge21\) its second derivative divided by 2 has modulus less than \(.0032\). Indeed for the finite spectral part the bound is \(.003\) by 'basis', summing
\(\frac12|u|\,|z|^2 e^{-21\Re z}\)
over its waves \(u e^{-zs}\) other than the direct slowly damped term. The source term contributes less than \(10^{-4}\) by §4, and (M3) contributes less than \(10^{-4}\). As \(.08\cdot.054>.0032\), Taylor's theorem proves the required strict inequalities off the contacts and quadratic lower bounds there.

Sections 6 and 7 certify the two bounded ranges \(1/4\le s\le21\) on side zero and \(0\le s\le21\) on side one, including all contacts. This suffices. Indeed the nonnegative Fourier transform implies \(|f(x)|\le f(0)\), and
\[
 f(0)=-2e(W)\le2D_2\sum_{p\ne0}e^{-A(|p|-1)}
                      \le12D_1D_2<14.
\]
For \(0\le s\le1/4\) the number \(u=e^{A(1-\sqrt s)}\) is at least \(e^2\), giving \(W(\sqrt s)\ge u^2-2.02u>35\).

## 6. Computing the finite data with enclosures

Use Python 3 with integer arithmetic and assertions enabled. Run the following commands from this directory.

~~~sh
python3 -B norms.py
python3 -B morse.py
~~~

The second command uses four local workers with the 'fork' start method. The recorded outputs are `scripts/norms.py` output and `scripts/morse.py` output. The diagnostic decimals have no role in the positivity checks. The interval endpoint comparisons precede conversion to floats.

[arith.py](scripts/arith.py) uses dyadic endpoints of denominator \(2^{192}\). It applies directed integer division, integer square roots and Cartesian complex intervals. Machin's formula for \(\pi\) uses alternating remainders. The series for \(2\operatorname{arctanh}(1/3)=\log2\) has remainder at most the next numerator power times 2. Exponentials reduce by integer multiples of \((\log2)/64\) and the small argument is checked to have modulus at most \(1/40\). The tail is less than \(1/16\) of the last term in the 26th or 34th degree polynomial. Below \(-800\), or when scaling down more than 202 binary places after the reduction, one grid unit encloses the result with zero. Sines and cosines reduce by multiples of \(\pi/2\) to modulus at most \(4/5\), with error bounded by the last retained term. An interval argument uses the first derivative at its midpoint and a quadratic remainder, or the whole range. The matrix inversions use Gauss–Jordan elimination with every pivot interval excluding zero.

For [morse.py](scripts/morse.py), let \(M_k\) denote the unsigned integral for \(f_{Bj}\) with an extra \(t^k\). Put
\[
 u=s+B^2/(4\lambda^2),\qquad X=e^{B-\lambda u},\qquad
 R(z)=e^{z^2}\operatorname{erfc}(z).
\]
On side zero set \(x=\sqrt{\lambda s},\ y=B/(2\sqrt\lambda)\). The formulas in 'moments' are
\[
\begin{aligned}
 M_0&=\tfrac X2\big(R(x-y)-R(x+y)\big),\\
 M_1&=\tfrac{BX}{4\sqrt s}\big(R(x-y)+R(x+y)\big),\\
 s M_{k+1}&=(k-1/2)M_k+\tfrac{B^2}4 M_{k-1}
                       +\tfrac{BX}{2\sqrt\pi}\lambda^{k-1/2}\quad(k\ge1).
\end{aligned}
\]
The first two identities follow by differentiation in the lower endpoint \(\lambda\) and the limit at infinity. The recursion integrates the derivative of \(t^{k-1/2}e^{-B^2/(4t)-st}\). On side one set \(v=\sqrt{\lambda u},\ c=BX/(2\sqrt\pi\lambda^2)\). Direct integration by parts gives
\[
 M_0=c\big(v+\tfrac{\sqrt\pi}{2}R(v)\big)/u^{3/2},
 \qquad uM_{k+1}=(k+3/2)M_k+c\lambda^{k+3/2}\quad(k\ge0).
\]

The function 'mills' uses reflection \(R(-z)=2e^{z^2}-R(z)\). For \(|z|<3\) it can use
\[
 R(z)=e^{z^2}-\tfrac2{\sqrt\pi}
                \sum_{k\ge0}\frac{2^k z^{2k+1}}{(2k+1)!!}.
\]
The power series follows from the first-order differential equation, and the tail after \(k=95\) is smaller than that last term by the ratio test. For \(z>2\), the integrals \(I_n=\int_0^\infty t^n e^{-2zt-t^2}\,dt\) satisfy
\[
 I_n/I_{n-1}=(n/2)/(z+I_{n+1}/I_n),\qquad
 R(z)=1/\big(\sqrt\pi(z+I_1/I_0)\big).
\]
Start the backward recursion with the final inverse denominator in \([0,1/z]\) and enclose all 96 steps.

The finite spectral coefficients and exponential Taylor coefficients are multiplied using real dot products. Pair the real and negated imaginary parts of the first vector with the real and imaginary parts of the second. For midpoint vectors \(w,x\), the correction to their dot product is bounded by
\[
      \|{\rm rad}(w)\|_1\|x\|_\infty+2\cdot10^6\|{\rm rad}(x)\|_\infty .
\]
Here the last multiplier bounds the real-coordinate one-norm of the true spectral vector. The verified complex absolute sum is below 2000 on both sides.

## 7. Certifying the continuous parameter and radius intervals

**Interpolation in \(A\).** Take \(N_c=112\) and \(A_j=6+2\cos\theta_j\) for \(\theta_j=(2j+1)\pi/(2N_c)\), \(0\le j<N_c\). We interpolate each of the following functions of \(A\).

* The fast coefficients, \(\gamma\) and real and imaginary spectral coordinates of the finite approximation.
* For each fixed real offset \(x\) in a radial cell centered at \(c\), the function
\[
 G(A,x)=x^{-m}\left(R_j^0(c+x)-
       \sum_{l=0}^{m-1}\frac{(R_j^0)^{(l)}(c)}{l!}x^l\right).           \tag{M4}
\]
Here \(j\) denotes the side, \(m=2\) at a positive contact center, \(m=1\) at the dual origin, and otherwise \(m=0\). Use the removable value at zero.

All these functions are analytic on and inside the ellipse \(A=6+w+w^{-1}\), \(|w|=5/2\), with modulus at most \(10^{30}\). For a spectral coordinate continue the fixed real or imaginary part of each basis coefficient times the analytic scalar amplitude. These bounds can be checked as follows.

On the ellipse and its interior,
\[
 3.1\le\Re A\le8.9,\quad |\Im A|\le2.1,\quad
 |B|<19,\quad \Re B^2\ge 5.2 \quad(B=A,2A).
\]
The annulus estimate of §1 starting at \(m=1\) with exponent \(3.1\) gives \(|D_j|<100\). For \(s\ge1/4\) on side zero and \(s\ge0\) on side one, \(e^{hs} F_j(s)\) and its first two derivatives are bounded by \(10^{16}e^{-(\lambda-h)s}\). Indeed for the first side retain \(e^{-(t-\lambda)/4}\), and for the second retain \(e^{-.09(t-\lambda)}\) from \(\Re B^2/(4\lambda^2)>.09\). For both sides a common majorant after extracting \(e^{-(\lambda-h)s}\) is
\[
 300 e^{18}\int_\lambda^\infty(1+t)^3 e^{-.09(t-\lambda)}\,dt<10^{16}.
\]
This uses \(t\ge\lambda>3.6\), so even \(19t^{-3/2}/(2\sqrt\pi)\le1\). These estimates justify analyticity by locally uniform convergence. They give \(\|X_j\|_1<10^{20}\) and \(|m_*|,|\gamma|<10^{18}\) since \(H<\lambda\). By (M2) the fast coefficient sum is below \(10^{22}\). The Fourier mass of \(P\) is below 123 by 'norms.py'. Thus the spectral mass is below \(10^{25}\), including the transform multipliers of modulus below 3.5. All spectral exponents have nonnegative real parts and moduli below 13. The same estimates with the derivative factors up to \(13^2\) bound (M4) by real Taylor integration between \(c\) and \(c+x\), as claimed.

Writing \(\rho=5/2\), the interpolation error is at most
\[
             4\cdot10^{30}\rho^{1-N_c}/(\rho-1)<2\cdot10^{-14}.          \tag{M5}
\]
Indeed Cauchy's formula bounds the \(k\)-th cosine coefficient by \(2\cdot10^{30}\rho^{-k}\), and every omitted cosine interpolates to zero or a lower cosine with sign. For the interpolating polynomial in angle, the coefficient of \(\cos k\theta\), \(1\le k<N_c\), is
\[
             d_k=\frac{2}{N_c}\sum_{j=0}^{N_c-1} v_j\cos k\theta_j
\]
for data \(v_j\). The polynomial stays between the smallest and largest sample values up to
\[
                   \frac{(\pi/N_c)^2}{8}\sum_{k=1}^{N_c-1}k^2|d_k|
\]
by linear interpolation on each consecutive angle gap, using reflection at 0 and \(\pi\). The routine 'interpolation_margin' uses \(10>\pi^2\), plus \(10^{-10}\) for (M5). Its cosine dot products use midpoints, summing the sample radii since \(|\cos|\le1\) and adding the cosine radius times the sum of the absolute sample midpoints. This proves the enclosures in 'basis' used above.

**Taylor polynomials in the squared radius.** The generator 'cells' partitions the interval up to \(7/8\) beginning at \(1/4\) or 0. Then \(c=j/4,\ 4\le j\le84\) with half-width \(r=1/8\) covers through \(21+1/8\). At the origin use only the positive half. The script checks \(r\le1/8\), and \(7r\le r_0\) where \(r_0=c-1/8\) on side zero and \(r_0=c+.15\) on side one.

At each real sample \(A_j\), truncate \(R_j^0(c+x)\) after degree 20. For the source term the sum of absolute Taylor coefficients weighted by \(r_0^k\) is at most \(10^6\). In fact take the absolute component weights in the §2 integrals at \(s=c-r_0\), since all their real exponents \(t-h\) are positive. On side zero, the full subordination integral gives the bound
\[
              e^{h/8}\left(1.14e^{16(1-1/\sqrt8)}
                           +2.02e^{8(1-1/\sqrt8)}\right)<10^6 .
\]
On side one use \(B-B^2/(4\lambda)\le\lambda\) and \(B^2/(4\lambda^2)>.30\). Thus at \(s=-.15\) the remaining integrand is bounded by a constant times \(t^{1/2}e^{-.15(t-\lambda)}\), with constant at most \(4e^{1.15\lambda}\). This also bounds the claimed sum by \(10^6\).

The finite spectral mass is below 2000. Hence after deleting the first \(m\) terms and dividing by \(x^m\), the discarded series is bounded by
\[
       r^{-m}\left(\frac{10^6}{7^{21}}
            +2000e^{13/8}\frac{(13/8)^{21}}{21!}\right).
\]
The interpolation operator at the \(N_c\) nodes has sup norm at most \(2N_c\) by its cosine formula. Even after that multiplication the last display is below \(10^{-8}r^{-m}\).

In 'poly_lower', use the angle interpolation error from the second derivative of the interpolant on each retained Taylor coefficient, then sum with weights \(r^{k-m}\). The added \(10^{-10}\) terms cover (M5) applied once to the entire function (M4). The separate \(10^{-8}r^{-m}\) covers interpolation of the truncated tail. For any offset interval \([a,b]\) each sampled polynomial is bounded below by interval Horner evaluation. For \(m=0\) subtract (M3) at \(c+a\). For \(m>0\) the true contact jet vanishes up to order \(m-1\) by §§4–5. The correction to (M4) is therefore bounded by (M3) with \(k=m\) at \(c+\min(a,0)\), by Taylor integration including the center.

The verifier bisects if needed and requires a strictly positive lower endpoint everywhere. The local run has 183 initial cells and 224 final intervals. The smallest printed lower endpoint is about \(3.9949\cdot10^{-5}\) at the dual center \(75/4\). Thus all claims in §5 follow. In particular \(R_0(s)\ge c_0(s-1)^2\) near one with \(c_0>0\).

## 8. From the certificate to unconstrained minimizers

In the original unit of \(\Lambda\) the test function is \(x\mapsto f(x/\sqrt a)\). By §5 and Fourier inversion it is positive definite. The possible squared distances of distinct contacts belong to \(\mathcal N\), hence exclude 2 and give separation one. Below 9 the only possible squared lengths are \(1,3,4,7\).

Suppose the origin has at most three unit neighbors. At distances \(\sqrt3,2,\sqrt7\) respectively the counts are at most \(10,12,16\), since on a circle of radius \(r\) consecutive points have angular gap at least \(2\arcsin(1/(2r))\ge1/r\). The points at radius at least 3 have disjoint half-unit disks, yielding
\[
 \sum_{|p|\ge3}e^{-4(|p|-1)}
 \le \frac4\pi\int_{|x|\ge5/2}e^{-4(|x|-3/2)}\,dx
 =\tfrac{11}{2}e^{-4}.
\]
Together the non-unit exponential weights sum to at most
\[
 10e^{-4(\sqrt3-1)}+(12+11/2)e^{-4}+16e^{-4(\sqrt7-1)}<.9.
\]
Since \(W(1)=D_1-2D_2<-.86\) and \(W\) is negative for \(r\ge1\), the half interaction at the origin is at least
\[
        \tfrac32 W(1)-1.01\cdot .9>3W(1)\ge e(W).
\]
The gap is uniform. This verifies the last geometric hypothesis in DEFECTS.

The only change for the bounded Morse core is in attainment. The coercivity proof of DEFECTS uses just the strict core gap, which holds here throughout \(0\le r\le1/2\). In the compactness argument first allow coincidences at their finite continuous energy. For each particle count the infimum is finite. The strict binding inequality for any split follows by placing two previously attained minimizers sufficiently far apart, since the tail is strictly negative. A minimizing sequence of unbounded diameter would split along a subsequence into finitely many bounded clusters with divergent mutual distances, contradicting binding. Translation and compactness give a minimizer with coincidences provisionally allowed.

At a cluster with at least two particles in exactly the same position, move one particle by either sign of a small vector of length \(\tau\). The averaged change of all its interactions with particles at positive distance is \(O(\tau^2)\). Each coincident partner contributes \(W'(0+)\tau+o(\tau)\) with \(W'(0+)=-2A(D_1e^{2A}-D_2 e^A)<0\). Some sign decreases the energy. Thus all particles are distinct, completing the induction. This argument also covers perturbations with continuous finite core and negative right derivative in (3) of DEFECTS, retaining the tail sign for attainment. The original argument applies to divergent repulsive cores. No assertion about an arbitrary polynomially weighted perturbation preserving an exponential tail sign is needed.

Finally scale length and energy by §1. The limiting triangular spacing is \(A/\alpha\) in the original physical unit. The physical normalization depends on the given potential only. It is fixed as \(N\) varies.
