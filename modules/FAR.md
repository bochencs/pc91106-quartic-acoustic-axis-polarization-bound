# Distant parameter region for PC-091106

Use (2) in `REDUCTION.md`. Assume the scalar majorant
\[
 K(t)\le .87\,{\bf1}_{t<0}|t|^{-1/4}+S(|t|),\qquad
 S(y)=(1+y^2/6.4)^{-1}.
\]
At zero take the first term to be zero. For $L=\max(|b|^{1/2},g^{1/3},w^{1/4})\ge128$ the bound below gives $\mathcal I(b,g,w)<3.84$.

## 1. Normalization and sublevel estimate

Put $B=b/L^2,\ G=g/L^3,\ W=w/L^4$, so $|B|,G,W\in[0,1]$ with at least one equal to one. Set $Q=x^4+Bx^2+Gx-W$. By (3) and the substitutions $s=|u|^{2/3},\,u=Lx$ it suffices to prove
\[
 \int_\mathbb R L^{2/3}|x|^{-1/3} S\left(L^{8/3}|Q(x)|/|x|^{4/3}\right)\,dx<1.890.
\]
Indeed $\frac23(.87\sqrt2\pi+1.890)<3.84$. The negative part vanishes if the quartic is nonnegative.

On a compact interval where $|Q^{(m)}|/m!\ge c_m>0$ for $1\le m\le3$, the set $A=\{|Q|\le y\}$ inside it has length
\[
 |A|\le 2^{2-1/m}(y/c_m)^{1/m}.
\]
If the length is positive, take quantiles $x_j$ of its uniform law at $p_j=(1-\cos(j\pi/m))/2$, endpoints included. They lie in $A$ and $x_j-x_i\ge |A|(p_j-p_i)$ for $i<j$. The absolute divided difference of order $m$ at the $x_j$ is at least $c_m$ by repeated Rolle. The Lagrange formula bounds it above by
\[
 y|A|^{-m}\sum_j\prod_{i\ne j}|p_j-p_i|^{-1}
 = y|A|^{-m}2^{2m-1}.
\]
The sum is the leading coefficient of the shifted Chebyshev polynomial $T_m(2p-1)$ since its alternating values at $p_j$ match the signs of the denominators.

## 2. Rational bounds

For $0<l<h$ consider either $x\in[l,h]$ or its reflection. Reflect by changing $G$ to $-G$. Use $c_m$ as above for the resulting quartic, now allowing $m=0$. A positive $c_0$ gives the integral bound
\[
 B_0=6.4(h-l)h^{7/3} L^{-14/3}/c_0^2.
\]
For $m=1,2,3$ use $S(z)=\int_z^\infty -S'(y)\,dy$ with sublevel threshold $yh^{4/3}L^{-8/3}$. This gives
\[
 B_m=2^{2-1/m} M_m L^{(2m-8)/(3m)} h^{4/(3m)} l^{-1/3} c_m^{-1/m}.
\]
Here $M_1=4, M_2=1.78, M_3=1.43$ bound
\[
 \int_0^\infty y^{1/m}(-S'(y))\,dy
 =6.4^{1/(2m)}\frac{\pi/(2m)}{\sin(\pi/(2m))}.
\]
The identity follows by integration by parts and the beta integral. The bounds follow with $\pi<22/7$. Every $B_m$ decreases with $L$.

For $|x|\ge3$, $|Q|\ge(2/3)|x|^4$. Integrating $14.4 L^{-14/3}|x|^{-17/3}$ over both tails gives less than $10^{-8}$. For $h=3/2^k$, $l=h/2$, $k\ge40$, at least one of $c_0,c_1,c_2$ may be taken as $1/2$ according as $W=1, |G|=1, |B|=1$. Insert this value and $L=128$ in the corresponding bound. Each gives at most $l^{1/3}$ because $l<2^{-39}$. The total for these intervals on both sides is below $2\cdot 2^{-13}/(1-2^{-1/3})<.0012$.

## 3. Finite check

Run `python3 -B far.py` with the standard library. On each side use the same dyadic intervals for $0\le k<40$. For each parameter box enclose the polynomial and each of its first three normalized derivatives by adding the individual monomial ranges. Use the distance of the resulting interval from zero for $c_m$. Round each applicable $B_m$ up in units of $10^{-9}$ by integer comparisons using $B_0^3$ or
\[
 B_m^{3m}=2^{6m-3} M_m^{3m} h^4/(L^{8-2m} c_m^3 l^m).
\]
The script first rounds up the scaled power to an integer, then takes its ceiling root. Newton descent from a power of two gives the floor root, as the real Newton map stays above the true root and decreases above it. The last comparison rounds upward as needed.

Take the smaller of the best available interval bound and the sum for its two halves, to depth seven. Stopping early always charges the full interval bound. The five faces below cover the normalized parameter range, with the negative $B$ face split in two. Unspecified parameters range over their full intervals.

| Conditions | Upper sum in units of $10^{-9}$ |
|---|---:|
| $B=1$ | 987383439 |
| $B=-1,\ G\le1/2$ | 1815979591 |
| $B=-1,\ G\ge1/2$ | 1886314527 |
| $G=1$ | 293727545 |
| $W=1$ | 355042203 |

Each sum is below $1.887$, leaving more than enough for both tails.

## 4. Independent check of the reduction

I checked §§1–3 of the reduction separately. The angular integral of the absolute value before the $h$ integration is $1/(A\sqrt{A^2+|F|^2})$. Integrating gives a bounded function and an $O(1/|F|)$ bound. The real change of coordinates has absolute determinant $\sqrt2$, with $uv(u^2+v^2)=x^4-y^4$. For fixed $u$ the depressed cubic has one upper root by continuity from $t=\phi=0$. There is no real root since $A>0$. The residue of $-(P+iA)^{-2}$ is $6z/(3z^2+t)^3$. The factors $2\pi i,4/\pi,3/2$ then give $72i$ multiplying $z/(3z^2+t)^3$. Substitution of $3x^2=y^2-t-A/y$ recovers the stated $R(m,q)$, including the negative sign of its $p^2$ coefficient.

For a quartic negative somewhere there are at least two real roots. Replacing the possible nonreal pair by a real double root preserves the negative set up to points and cannot create a quadruple real root. The imaginary part of the analytic product in (3) is integrable on the real axis, including infinity since its leading term is real there. Its contour contribution on the large upper semicircle tends to $i\pi$. The negative-set phases are $-\pi/4,-3\pi/4$ and both give the stated coefficient. This check does not establish the separate envelope for $K$.
