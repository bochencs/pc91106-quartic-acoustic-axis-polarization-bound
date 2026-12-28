# Real projections and the outer bound for PC-091106

## 1. Averaging scalar projections

Put $W(z)=4/(4+|z|^2)$ and $A_*=\max_b\int_0^\infty W(t^2-bt)\,dt$. We seek
\[
 \pi^{-1}\int_{\mathbb C}W(F)\,dA\le A_*,\qquad F=z^3\bar z+Q(z,\bar z),
 \quad \deg Q\le2,
\]
allowing all complex coefficients. Define
\[
 V(x)=4\int_0^\infty\Re(2\cosh h-ix)^{-2}\,dh .
\]
Then the angular average of $V(\Re(e^{-i\theta}z))$ equals $W(z)$. Indeed for $A=2\cosh h$ the angular average of the inverse square is $A/(A^2+|z|^2)^{3/2}$ by the elementary circle integral and differentiation. Substitute $s=2\sinh h$. The absolute average before integrating in $h$ is $1/(A\sqrt{A^2+|z|^2})$. This justifies Fubini after composition with $F$, since $|F(z)|\sim |z|^4$ at infinity.

For fixed $\theta$, put $z=e^{i\theta/2}(x+iy)$, $u=2^{-1/4}(x+y)$, $v=2^{-1/4}(x-y)$. The Jacobian is $dA=du\,dv/\sqrt2$. The projected leading term $x^4-y^4$ equals $uv(u^2+v^2)$. It suffices to show
\[
 J(P)=\pi^{-1}\int_{\mathbb R^2}V(P)\,du\,dv\le\sqrt2 A_*,
 \quad P=uv(u^2+v^2)+2auv+Hv^2+Bu^2+Gv+Du+E. \tag{1}
\]
Here all six lower coefficients are real and independent. Absolute integrability for each such projection follows by polar coordinates. The leading angular function has simple zeros. On small neighborhoods of these zeros we may substitute $P$ for the angle with Jacobian $O(r^{-4})$ for large $r$. Elsewhere $|P|\gtrsim r^4$. In both cases use $\int_0^\infty |2\cosh h-iP|^{-2}dh\le C/(1+|P|)$. For the axial choice $P=uv(u^2+v^2)-\sqrt2 b uv$, every projection of $z^2(|z|^2-b)$ is this same polynomial after rotation. Hence equality in (1) is possible.

## 2. One-dimensional majorant

Fix $u\ne0$ and substitute $w=\sqrt[3]u\,(v+H/(3u))$ with the real cube root. Then $P=w^3+tw+\phi$ for
\[
 t=\frac{u^4+2au^2+Gu-H^2/3}{|u|^{4/3}},
 \quad\phi=Bu^2+Du+E-\frac{H(u^3+2au+G)}{3u}+\frac{2H^3}{27u^2}.
\]
For $A=2\cosh h$, the cubic $w^3+tw+\phi+iA$ has exactly one root $z=x+iy$ in the upper half-plane, counted with multiplicity. Deform $(t,\phi)$ continuously from $(0,0)$. No root crosses the real axis. Thus this root is simple. The double pole formula gives
\[
 \int_{\mathbb R}\frac{dw}{(A-iP)^2}=\frac{12\pi i z}{(3z^2+t)^3}.
\]
The imaginary part of the cubic equation gives $3x^2=y^2-t-A/y$. Set $m=y/A^{1/3}$, $q=t/A^{2/3}$ and let $m_0$ be the unique positive root of $m^3-qm=1$. Then $m\ge m_0$. With
\[
 k=2m^2+1/m,\quad p=12m^2(m^2-q-1/m)/k^2,
\]
direct expansion gives
\[
 \Re\frac{iz}{(3z^2+t)^3}=A^{-5/3}R(m,q),\qquad
 R(m,q)=\frac m{k^3}\frac{1+(1/(2m^3)-2)p-(2+1/m^3)p^2/6}{(1+p)^3}.
\]
Indeed $3z^2+t=-A^{2/3}k+6ixy$ and $p=(6xy)^2/(A^{4/3}k^2)$.

Define $K(t)=72\int_0^\infty A^{-5/3}\sup_{m\ge m_0}R(m,q)\,dh$. The supremum eliminates the entire remaining phase. With $b=2a$, $g=|G|$, $w=H^2/3$ and $s=|u|^{2/3}$, the result is
\[
 J(P)\le \mathcal I(b,g,w):=\sum_{\pm}\int_0^\infty
 K\left(s^4+bs\pm g/\sqrt s-w/s^2\right)\,ds. \tag{2}
\]
This estimate is independent of $B,D,E$. Interchanging $u,v$ yields the same inequality with $G,H$ replaced by $D,B$. Thus an outer estimate on (2) and a local argument for (1) cover the full family.

## 3. A uniform bound for the negative part at large detuning

Let $Q(x)=x^4+bx^2+gx-w$ with $w\ge0$, and suppose $Q$ takes negative values. Then
\[
 \int_{Q<0}|Q|^{-1/4}\,dx\le\sqrt2\pi. \tag{3}
\]
When all four roots are real, form the analytic product $\prod_j(z-r_j)^{-1/4}$ in the upper half-plane with arguments in $(0,\pi)$. It behaves as $1/z+O(z^{-2})$ at infinity. All real singularities are integrable since a quadruple root precludes negative values. The integral of the imaginary part on the line is $-\pi$ by the large semicircle and small indentations. On the negative set it equals $-|Q|^{-1/4}/\sqrt2$ pointwise and elsewhere is nonpositive. If a nonreal conjugate pair occurs, replace the pair by a double root at its real part. This preserves the negative set up to measure zero and decreases the modulus there. This proves (3) in both cases.

Consequently the part $\alpha\,{\bf1}_{t<0}|t|^{-1/4}$ of any majorant for $K(t)$ costs at most $2\alpha\sqrt2\pi/3$ in (2). This follows by returning to $u$ and cancelling the factor $|u|^{-1/3}$ exactly.
