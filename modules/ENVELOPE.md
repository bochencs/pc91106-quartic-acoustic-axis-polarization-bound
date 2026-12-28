# PC-91106. An upper envelope for the cubic integral

This note bounds \(K\) in [REDUCTION §2](REDUCTION.md). Write
\[
 A=2\cosh h,\qquad M(q)=\sup_{m\ge m_0(q)}R(m,q),\qquad
 K(t)=72\int_0^\infty A^{-5/3} M(tA^{-2/3})\,dh ,
\]
where \(m_0>0\) satisfies \(m_0^2-1/m_0=q\). Use the two integer columns of [envelope.txt](envelope.txt) as \(1000t\) and \(10^6U(t)\). Between consecutive rows interpolate \(U\) linearly. The certificate gives
\[
\begin{array}{ll}
0\le U(t)-K(t)< 2\cdot10^{-5}, & -12\le t\le30,\\
0\le U(t)-K(t)< 5\cdot10^{-6}, & -3\le t\le12,\\
K(t)\le 0.87\,|t|^{-1/4}, & t\le-12,\\
K(t)\le 6/t^2, & t\ge15 .
\end{array}                                                        \tag{K1}
\]
The largest table entry is 1259478. The arithmetic proof below uses [certify.py](certify.py), Python-FLINT at 96 bits for outward-rounded intervals and NumPy for signed 64-bit integer arrays. [certify.log](certify.log) records the run. The proof concerns the scalar envelope. The remaining parameter integral in (2) of REDUCTION requires a separate bound.

## 1. Maximizing in one variable

Put \(u=m^3,\ k=1+2u\). This \(k\) equals \(m\) times the symbol in REDUCTION §2. Then
\[
 p=12(u^2-u-qm^4)/k^2,\qquad
 R=\frac{m [6u(1-2p-p^2/3)+3p-p^2]}{6 k^3(1+p)^3}.
\]
For \(m\ge m_0\), \(p\ge0\). The positive region ends at \(p=p_*(u)\), the positive zero of
\[
 k p^2+(12u-3)p-6u=0.
\]
The root lies between \(2\sqrt3-3\) and 3 and decreases strictly in \(u\). Indeed the derivative of this polynomial in \(u\) is \(2p^2+12p-6\), positive at the root. At fixed \(q\),
\[
 p_m=\frac{4[3u+(1-u)p]}{mk},\qquad
 R_m=\frac{G(u,p)}{2k^4(1+p)^4},
\]
\[
 G(u,p)=k^2p^3+(28u^2+12u-10)p^2+
              (140u^2-100u+5)p+20u(1-7u).                          \tag{K2}
\]
Thus \(p\) increases while \(0\le p\le3\). The positive region is one interval since \(p\to3\) as \(m\to\infty\). At its right end \(G<0\), by strict crossing. This sign holds at \(p_*(u)\) for each \(u>0\) by solving for \(q\) there.

For \(u\ge1/7\), the polynomial \(G\) in \(p\) has just one sign change, ignoring zeros. When its quadratic coefficient is negative, \(1/7\le u<1/2\) and the linear coefficient is negative. Thus \(G<0\) on \(0<p\le p_*(u)\), by Descartes' rule and the sign at the right end.

For \(0<u<1/7\), \(G(0)>0\) as a polynomial in \(p\), while \(G(u,1)=4(8u^2-16u-1)<0\). Its leading coefficient is positive. It therefore has exactly two positive roots counting multiplicities, one below 1 and one above it. Only the smaller root \(p_c(u)\) lies in the positive region of \(R\), by \(G(u,p_*(u))<0\). It decreases strictly from \(5-2\sqrt5\) to 0 as \(u\) increases from 0 to \(1/7\). To see this, for \(0<p<5-2\sqrt5\), the quadratic \(G(u,p)\) in \(u\) has negative leading coefficient and positive constant. At \(p=5-2\sqrt5\) the constant vanishes and the linear coefficient is negative. This confines the smaller root to that range by continuity, with at most one \(u\) per value of \(p\). The endpoint values follow from (K2).

Consequently the maximizer is unique. It equals \(m_0\) for \(q\ge q_*=-6/7^{2/3}\). For \(q<q_*\) it is characterized by \(u<1/7,\ 0<p<1,\ G(u,p)=0\). Indeed \(p\) increases and \(p_c\) decreases until their crossing, after which \(R\) decreases throughout the rest of its positive region. The smaller root is simple, so the crossing is transverse. At \(q=q_*\) the branches meet with \(R_m=0\). Hence \(M\) is continuously differentiable and smooth on each open branch.

## 2. Curvature and negative tail

The subroutine curvature_bounds checks, with strict inequalities on both open branches,
\[
 |M|<.052,\quad |M'|<.030,\quad |M''|<.080,\quad
 |qM'|<.050,\quad |q^2M''|<.200 .                                  \tag{K3}
\]
For \(q\le0\) put \(f(q)=72(-q)^{1/4} M(q)\). The same check gives
\[
             f(q)<3.6,\qquad f(q)<2.02\quad(q\le-4).               \tag{K4}
\]

Here are details for reproducing the check. On the endpoint branch the three derivatives of orders 0, 1 and 2 are
\[
 \frac{m^4}{k^3},\quad \frac{2m^5(2-5u)}{k^5},\quad
 \frac{20m^6(u-1)(7u-1)}{k^7},\qquad m=m_0 .
\]
Use \(z=u/k\in[1/9,1/2),\,c=1-2z\). In these coordinates the three quantities are
\((z^4c^5)^{1/3},\ 2(z^5c^7)^{1/3}(2-9z),\ 20z^2(3z-1)(9z-1)c^3\).
Also \(qM'=2M(3z-1)(2-9z)\) and \(q^2M''=20M(3z-1)^3(9z-1)\). Use boxes of width \(1/4096\) meeting that interval. Absolute upper bounds are taken before extracting the cube roots. For (K4), \(m\le1\) and \(f^4=72^4(1-u)u^5/k^{12}\) on the nonpositive part of this branch.

On the interior branch the envelope derivatives are \(R_q\) and \(R_{qq}-R_{mq}^2/R_{mm}\). Use the polynomials \(E,H,J,L\) in [analyze_slope.py](analyze_slope.py) or the identically named lower-case variables in the certificate. They satisfy
\[
 R_q=\frac{-2m^5E}{k^5(1+p)^4},\quad
 R_{qq}=\frac{-48m^9 H}{k^7(1+p)^5},\quad
 R_{mq}=\frac{6m^4 J}{k^6(1+p)^5},\quad
 R_{mm}=\frac{-2L}{m k^5(1+p)^5}.
\]
These identities follow by differentiation at fixed \(q\) before substituting the expression for \(p\). The auxiliary SymPy script checks them exactly. For \(Z=p k^2+12u(1-u)\), \(q=-Z/(12m^4)\). Cancel powers of \(m\) before forming \(qM'\), \(q^2M''\) and \(f^4\), so no division by zero occurs even on the first box.

The code partitions \(0\le m\le1\) in steps of \(1/4096\). On boxes meeting the interior branch, enclose \(p_c\) by monotonicity, bisecting (K2) at the endpoints 25 times on \([0,1]\). Extend \(p_c\) by zero above \(u=1/7\). Every such box passes \(L>0\) and (K3). For (K4), impose the stronger bound on every box not excluded by \(Z<48m^4\). All displayed decimal maxima in the log are diagnostic. The comparisons use interval bounds prior to conversion to floating point.

## 3. Integrating the envelope

First, \(K\) has Lipschitz derivative of constant at most \(0.57\), since
\(72\cdot .08\int_0^\infty A^{-3}dh=72\cdot .08\,\pi/32<.57\).
The piecewise second derivatives suffice by continuity of \(M'\). Write \(T=\tanh h\). At fixed \(t\) the second derivative in \(h\) of \(A^{-5/3}M(q)\) equals
\[
 A^{-5/3}\left[
 T^2(25M+24qM'+4q^2 M'')/9
 -(1-T^2)(5M+2qM')/3
 \right].
\]
Its absolute value is bounded by \(.37 A^{-5/3}\) using (K3).

Use midpoint quadrature at \(h=(2j+1)/2000,\ 0\le j<12000\). The midpoint sum including the step for \(A^{-3/2}\) is certified below .4239. Its second derivative has absolute value at most \((9/4)A^{-3/2}\), and \(A\ge e^h\). Thus the sum of cell suprema times the step is at most \(e^{.0015}(2/3)\). The midpoint error is at most this bound times \((9/4)10^{-6}/24\). The remaining integral is at most \((2/3)e^{-18}\). This proves \(\int A^{-3/2}<.424\), hence \(\int A^{-5/3}<.380\) by \(A\ge2\). For the latter weight the sum of cell suprema times the step is below \(.380 e^{.005/3}<.381\). The midpoint error for \(K\) is therefore at most
\(72\cdot.37\cdot.381\cdot10^{-6}/24<.424\cdot10^{-6}\).
The integral beyond 12 costs at most \(72\cdot.052\cdot(3/5)e^{-20}<.005\cdot10^{-6}\).

All arguments in the computation satisfy \(-32\le t\le128\). The subroutine maximum_samples constructs upper values of \(M\) at spacing .001 on \([-21,81]\). It uses floating point only to suggest an interval of width \(8/2^{44}\). For each exact \(q=i/1000\) it checks the branch by \(49i^3<-216\cdot10^9\), then both signs of the defining equation using Arb. On the interior branch it checks the full interval satisfies \(0<p<1,\ 7u<1\). Each stored upper sample exceeds \(M\) by less than \(2\cdot10^{-9}\).

At each midpoint the two integers in midpoint_weights store \(A^{-2/3}\) rounded down and \(A^{-5/3}\) rounded up, both with error less than \(2\cdot10^{-10}\). The subroutine integrate uses linear interpolation in \(q\) and rounds upward at \(10^{-9}\). The substitution error for the argument of \(M\) is at most \(.030\cdot128\cdot2\cdot10^{-10}\) in value. The interpolation error for exact samples is at most \(.080\cdot10^{-6}/8\). Including sample accuracy and rounding gives at most
\(72\cdot.381(2+1+.768+10)10^{-9}<.378\cdot10^{-6}\)
in the integral. Weight rounding adds at most \(72\cdot12\cdot.052\cdot2\cdot10^{-10}\). Each product is rounded upward at \(10^{-15}\). Together these latter costs are less than \(.010\cdot10^{-6}\). The absolute error before final rounding is below \(.817\cdot10^{-6}\). Round upward in millionths and add two millionths.

Interpolation in \(t\) needs at most \(.7\,(\Delta t)^2/8\) extra on either side. For step .001 add one more millionth, for step .01 add nine. At either transition use nine. The fine part extends to \([-3.010,12.010]\) so that (K1) holds on the stated central interval. In millionths the final upper excess there is bounded by \(.817+1+2+1+.0875<5\). Elsewhere apply the sharper constant .57 from the start of this section. The upper excess in millionths is at most \(.817+1+2+9+7.125<20\).

For the integer operations, the \(q\)-indices have magnitude at most 81000 and the \(t\)-indices at most 128000. The two weight integers are at most \(6.3\cdot10^9\) and \(3.15\cdot10^9\). Thus the interpolated bin and its successor stay in the stored array. The interpolating numerator has magnitude below \(5.21\cdot10^{17}\). Each unscaled product is at most \(52\cdot10^6\cdot3.15\cdot10^9\). The sum of 12000 rounded products after dividing by \(10^4\) is below \(2\cdot10^{17}\). All fit signed 64-bit integers. The final scaling and tail tests use Python integers.

## 4. Both unbounded tails

On \([-32,-12]\) use the same integral rule at step .05 in \(t\), adding 220 millionths since \(.7(.05)^2/8<.000220\). On each cell test the larger of the two upper bounds against \(.87|t|^{-1/4}\) at the larger absolute argument by raising both to the fourth power. This handles the whole cell.

For \(t\le-32\), write \(|t|^{1/4}K(t)=\int A^{-3/2}f(q)\,dh\). On \(h\le3\), \(A<21\) and \(q\le-4\). On \(h>3\) the mass of the weight is at most \((2/3)e^{-9/2}<.0075\). Thus (K4) gives \(2.02\cdot.424+(3.6-2.02)\cdot.0075<.87\).

For positive \(q\) the maximizing \(m_0>1\) gives \(M'(q)<0\). Consequently \(K\) decreases on the positive half-line. On \([15,128]\) the certificate compares the upper value at the left endpoint of each cell of length .1 to \(6/t^2\) at the right endpoint.

Finally \(72M(q)\le\min(8/3,9q^{-5/2})\) for \(q>0\), using \(M(0)=1/27\) and \(m_0\ge\sqrt q\). Split the integral at \(h=(3/2)\log t\). On the left the \(A\) factors cancel in the power bound. On the right use \(A\ge e^h\). This gives
\[
 t^2 K(t)\le (13.5\log t+1.6)/\sqrt t<6\qquad(t\ge128),
\]
by monotonicity of the right hand side there.

## 5. Reproduction

Run from the directory containing this file. The first command verifies symbolic identities and the second regenerates the table, checking all bounds with assertions enabled.

~~~sh
python3 -B analyze_slope.py
python3 -B certify.py
shasum -a 256 envelope.txt
~~~

The local table hash is ef93bfda4edf63c7826a4cfa9522b1e6b324b5e5bb19cb243b9542e41f4c1533.
