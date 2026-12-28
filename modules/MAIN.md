# The sharp polarization bound at a quartic acoustic axis

**PC-091106.** The answer is affirmative. We give a computer-assisted proof for arbitrary simultaneous detunings. We also prove stability and a uniform error bound in the elastic problem.

## 1. Results and proof structure

Write
\[
 W(z)=\frac4{4+|z|^2},\quad
 A(b)=\int_0^\infty W(t(t-b))\,dt,\quad
 A_*=A(b_*)=\max_{b\in\mathbb R}A(b).
\]
The maximizer $b_*$ is unique. Put $F_*(z)=z^2(|z|^2-b_*)$. For every polynomial $F=z^3\bar z+Q(z,\bar z)$ with arbitrary complex coefficients of total degree at most two in $Q$, we obtain
\[
 \Phi(F):=\frac1\pi\int_{\mathbb C}W(F(z))\,dA(z)
 \ \le\ A_*-c\min(1,\|F-F_*\|^2).                                  \tag{A}
\]
Here and below $c>0$ may decrease and the polynomial norm is the Euclidean norm of the coefficients in $z,\bar z$.

Use the matrices, engineering strain convention, statistic and Frobenius norm of the question. For each $M<\infty$ there are $k_M,C_M>0$ such that for $0<k<k_M$ and $\|C-C_*\|\le M\sqrt k$,
\[
 \frac{P_C(k)}{\sqrt k}\le A_*-c\min(1,\|F_k-F_*\|^2)+C_M\sqrt k .       \tag{B}
\]
The effective polynomial $F_k$ is defined in §4. In particular the requested limsup is at most $A_*$. The normalized statistic tends to $A_*$ exactly when $F_k\to F_*$. For limsup equality it suffices and is necessary to have this convergence along some sequence. The axial family in §6 attains the bound.

Two optional refinements give the next term. [AXIAL](AXIAL.md) computes the axial correction $5\pi k/12$. [BUDGET](BUDGET.md) optimizes the correction for a fixed Frobenius budget. Neither refinement is needed for (A) or (B).

The reduction to a complex polynomial, the escaping-coefficient argument, axial tuning and the scalar maximum are due to Zhang and Cui, proposal #9733 §§7–13. Soga's partial result #10314 treats a small constant coefficient or sufficiently small linear coefficients. Our argument uses the inverse angular average $V$ from [REDUCTION](REDUCTION.md) instead of dropping the imaginary part along each ray. It retains a two-dimensional real polynomial with principal part $uv(u^2+v^2)$.

The proof uses four estimates in the following order.

1. [REDUCTION](REDUCTION.md) gives the real projection and an upper bound by a three-parameter integral after one cubic residue calculation.
2. [ENVELOPE](ENVELOPE.md) bounds the scalar function $K$ occurring in that integral.
3. [OUTER](OUTER.md) proves strict improvement outside one rectangular box, using [FAR](FAR.md) at infinity. The baseline subtracted in this step uses the contour inequality (3) of REDUCTION.
4. [LOCAL](LOCAL.md) estimates the real projection in the box. Its two-dimensional comparison keeps the interaction of the two quartic phases.

Sections 2–3 below combine these estimates and establish (A). Sections 4–6 deduce (B) and sharpness. For the limsup inequality alone, the nonnegative deficits in §§2–3 can simply be discarded.

## 2. Scalar optimum and real projections

For completeness, the axial optimum follows by an integration by parts. Put $p=t(t-b)$ and $Y=A+iB_0=\int_0^\infty 2i/(p+2i)\,dt$. Differentiation and integration of the derivative of $(bt-4i)/(p+2i)$ give
\[
 (8i-b^2)Y'=4i+bY,\qquad (64+b^4)A'=32+8bB_0-b^3 A.
\]
Indeed the numerator of the derivative of $(bt-4i)/(p+2i)$ is $-bt^2+8it-2ib$, so after subtracting $bY$ the integral on the left is its boundary difference times $2i$. The function $A$ increases for $b\le0$. For large positive $b$ split at $b/2$ and use $|p|\ge (b/2)\min(t,|t-b|)$ to get $A=O(1/b)$. At every positive stationary point,
\[
 B_0=b^2A/8-4/b,\qquad B_0'=-bA/8,\qquad
 (64+b^4)A''=-3b^2A-32/b<0 .
\]
Thus there is exactly one such point. On every compact interval $A_*-A(b)\ge c_I(b-b_*)^2$.

Adopt the notation of (1) of REDUCTION and set
\[
 J(P)=\pi^{-1}\int_{\mathbb R^2}V(P)\,du\,dv,\quad
 P=uv(u^2+v^2)+2auv+Hv^2+Bu^2+Gv+Du+E.
\]
Test (4) of OUTER first with $(b,g,w)=(2a,|G|,H^2/3)$ and then with $(2a,|D|,B^2/3)$. If either triple lies outside the exception, $J(P)<3.8771<3.8773<\sqrt2 A_*$. Otherwise
\[
 -63/32\le a\le-49/32,\qquad |G|,|D|\le11/64,\qquad
 |H|,|B|\le\sqrt{57/2048}<.17.
\]
In particular $|G\pm D|\le11/32<\sqrt2/4$. The assumptions of (L1) in LOCAL hold, for every $E$. It gives
\[
 J(P)\le \frac{A(\sqrt2 p_1)+A(\sqrt2 p_2)}{\sqrt2}
             -.04\big(D^2+G^2+2(B-H)^2\big),\qquad
 p_{1,2}=-a\mp(H+B)/2.
\]
Hence with $\xi=(a+b_*/\sqrt2,H,B,G,D)$ the deficit in this box is at least $c\|\xi\|^2$, independently of $E$.

## 3. Stability including the constant coefficient

Write $J(\xi,E)$ for the last projection integral. At $\xi=0$ it is the cosine transform at $E$ of the positive finite measure $|T_0(b_*/\sqrt2,0;s)|^2 d\mu(s)$ of (L3) in LOCAL. Its total mass is $\sqrt2 A_*$ by (L6). This representation applies at the maximizing axial parameters. Indeed they give $J=\sqrt2 A_*$ at $E=0$ by angular averaging, so the strict outer estimate places them in the box. The measure has a density. Its cosine transform is strictly smaller than the total mass for $E\ne0$ and tends to zero at infinity. Restricting the integral of $1-\cos(sE)$ to a compact subinterval of $(0,\infty)$ with positive mass gives
\[
 J(0,0)-J(0,E)\ge c_1 \min(1,E^2).
\]
The difference $J(\xi,E)-J(\xi,0)-J(0,E)+J(0,0)$ has modulus at most $C\|\xi\|\min(1,|E|)$. To see this use the rotated double integral before expansion in (L3). The parameter segment from $0$ to $\xi$ lies in the same box. On the rotated contours differentiation in $\xi$ introduces a factor bounded by $Cs(|x|+|y|+|x|^2+|y|^2)$. Use $|e^{isE}-1|\le(2+s)\min(1,|E|)$. The quartic bound (L4) with $r=.34$ leaves the integrable exponential $e^{-(2-.84)s}$ times polynomial factors at infinity. Near zero use $s^{1/4}x,s^{1/4}y$ as integration variables. The extra factor then has nonnegative powers of $s$ and the prefactor in the two moments cancels the Jacobian. This proves the stated estimate by integration along the segment.

For $\|\xi\|\le c_1\min(1,|E|)/(2C)$ use this comparison and $J(\xi,0)\le J(0,0)$. Otherwise use the quadratic bound in $\xi$ from §2. Together with the strict outer estimate,
\[
 \sqrt2 A_*-J(P)\ge c_2\min(1,\|\xi\|^2+E^2).
\]
For each projection in REDUCTION §1 the six real differences $(\xi,E)$ are a linear image $T_\theta(F-F_*)$ in real coefficient coordinates. The operators have uniformly bounded norm by compactness. Their common kernel is zero, since vanishing for every angle implies that every real projection of the polynomial vanishes identically. Thus the angular mean of $\|T_\theta D_0\|^2$ is bounded below by $c_3\|D_0\|^2$ on this finite-dimensional space. Integrate the last projection bound first for $\|D_0\|\le1$, where truncating the square at 1 costs at most a constant factor. For larger norms use radial monotonicity of the truncated squares. REDUCTION §1 now yields (A).

## 4. The splitting and a uniform polarization estimate

Use the north chart $n=(x,y,1)/h$, $z=x+iy$, $r=|z|$, $h=\sqrt{1+r^2}$. In $B(x,y,1)^TCB(x,y,1)$ subtract the mean of the first two diagonal entries times the identity. Write the result as
\[
 \begin{pmatrix}T(A)&v\\v^T&D\end{pmatrix},\quad
 T(A)=\tfrac12\begin{pmatrix}\Re A&\Im A\\\Im A&-\Re A\end{pmatrix},
 \quad w=v_1+iv_2 .
\]
Here $A$ denotes a splitting coordinate. Take the positive solution $G$ near 3 of $G=D+|w|^2/(2G)$ and define
\[
 \lambda_*=D-G,\qquad \mathscr L=A-w^2/G .
\]
At $\lambda_*$ the real Schur complement is $T(\mathscr L)$. The block elimination is a congruence with uniformly bounded factors and inverses on a small fixed polar cap. Therefore the two small singular values after subtraction of $\lambda_*$ are comparable to $|\mathscr L|$. Inertia puts the two corresponding eigenvalues on opposite sides of $\lambda_*$ when the complement is invertible.

At $C_*$ the unshifted matrix has planar block $(2+r^2)I+3(x,y)^T(x,y)$, coupling $3(x,y)^T$ and last entry $5+2r^2$. The tangential eigenvalue is $2+r^2$. At this value the remaining determinant is $3r^4$ and the radial-axial coupling is nonzero for $r>0$. At the equator the normalized eigenvalues are $1,2,4$. Thus outside the two caps all gaps stay uniformly positive by continuity. There the chiral perturbation moves each eigenline by $O(k)$, by projection onto the orthogonal complement of the original real line. Real vectors give zero expectation of $J_n$, so the contribution is $O(k^2)$. The same argument applies to the separated third mode in the caps.

Put $\rho=k^{1/4}$. At the reference $A=3z^2$, $w=3z$, $D=3-r^2/2$, so $G=3+r^2+O(r^4)$ and $\mathscr L=z^2r^2+O(r^6)$. By Taylor expansion of the difference from the reference,
\[
 \mathscr L(z)=z^2r^2+\sum_{j=0}^3 Q_j(z)+O_M(r^6+\rho^2 r^4),
 \qquad
 F_k(Z)=Z^2|Z|^2+\sum_{j=0}^2 \rho^{j-4} Q_j(Z).                     \tag{6}
\]
Here $Q_j$ is real-homogeneous of degree $j$ with complex coefficients of size $O_M(\rho^2)$. The remainder estimate holds with two derivatives after scaling $z=RZ$ on every bounded disk, with $r$ replaced by $R$. This follows from smooth dependence of the chart and the positive root on the stiffness.

We record a relative polarization error useful for (B). Set $d=r+\rho^2$, $S=\left(\begin{smallmatrix}0&-i\\i&0\end{smallmatrix}\right)$ and $a_0=(y,-x)^T$. The shifted full matrix after multiplication by $h^2$ has added chiral term
\[
 k h\begin{pmatrix}S&i a_0\\-i a_0^T&0\end{pmatrix}.
\]
For either close mode the eigenvalue is $\lambda_*+\delta$ with $|\delta|\le C(k+|\mathscr L|)$ by the real comparison and Weyl's inequality. Normalize its planar component $p$ to unit length. Its third component in this convention is
\[
 q=-\frac{(v^T-ikh a_0^T)p}{G-\delta}=O_M(d).
\]
The denominator is bounded away from zero. Since $v=O_M(d)$, eliminating $q$ leaves $p$ an eigenvector of a traceless matrix
\[
 T(\mathscr L+\Delta)+k(1+\eta)S,\quad
 |\Delta|\le C_M d^2(k+|\mathscr L|),\qquad |\eta|\le C_M d^2 .
\]
Indeed the denominator change costs $O_M(d^2|\delta|)$ in the real rank-one term, the new real term is $O(k^2 r^2)$, and the imaginary cross term is $O_M(krd)$. The scalar part does not affect the planar line. Squaring the traceless matrix or using its spectral projectors gives
\[
 |p^*Sp|^2=\frac{k^2(1+\eta)^2}{k^2(1+\eta)^2+|\mathscr L+\Delta|^2/4}
           =W(\mathscr L/k)(1+O_M(d^2)).
\]
In particular $|p^*Sp|\gtrsim k$ uniformly in the cap. For the full polarization the expectation is
\[
 \frac{p^*Sp+2\Re(i p^*a_0 q)}{h(1+|q|^2)}.
\]
The part of the cross term from $v$ is a real multiple of $p^*Sp$ with coefficient $O_M(rd)$, since $i(a_0 v^T-v a_0^T)$ is a multiple of $S$. The remainder is $O(k r^2)$. Thus each close mode has squared expectation $W(\mathscr L/k)(1+O_M(d^2))$.

## 5. Normalization and uniformity in the detuning

The chart area element is $h^{-3}dx\,dy$. Opposite caps agree by conjugation. With two close modes and two caps the factor becomes $1/\pi$ after setting $z=\rho Z$ and dividing by $\sqrt k$. The discarded contribution is $O_M(k^{3/2})$.

First bound the lower coefficients of $F_k$ by a fixed $N$. On the rescaled cap, writing $R=|Z|$, (6) gives
\[
 \mathscr L(\rho Z)/k
 =F_k(Z)+\rho H_3(Z)+O_M(\rho^2(R^6+R^4)),\qquad H_3=Q_3/\rho^2 .
\]
For sufficiently large $R$ and a sufficiently small fixed cap the modulus is at least $R^4/2$, also along the segment from $F_k$ to this expression. The constants may depend on $M,N$. This follows by comparison with the leading quartic, using $\rho R=r$. Therefore the relative error $O_M(d^2)$ and the area correction cost $O_{M,N}(\rho^2)$ after integration. Along the segment the gradient and Hessian of $W$ are bounded by $C_{M,N}(1+R)^{-12}$ and $C_{M,N}(1+R)^{-16}$, respectively. Taylor expansion and extension of the main integrals to the entire plane yield
\[
 \frac{P_C(k)}{\sqrt k}
 =\Phi(F_k)+\frac{\rho}{\pi}\int_{\mathbb C}dW(F_k(Z))[H_3(Z)]\,dA(Z)
             +O_{M,N}(\rho^2).                                      \tag{7}
\]
Indeed the first-order remainder uses the gradient times $\rho^2(R^6+R^4)$, and the quadratic error uses the Hessian times $O_M(\rho^2 R^6+\rho^4(R^{12}+R^8))$. Both are integrable with the stated error. The tails beyond the cap cost $O_{M,N}(\rho^6)$ or less.

Removing the linear part of $F_k$ makes the correction integral in (7) vanish by oddness. The Hessian bound also holds while scaling that linear part from zero to its full value. Hence the integral is $O_{M,N}(\|F_k-F_*\|)$. On this bounded set (A) absorbs the term with the factor $\rho$ at a cost $O_{M,N}(\rho^2)$ by Young's inequality. This proves (B) here.

For completeness consider sequences on which the coefficient norm escapes. Put
\[
 R_0=\max(\|Q_1\|^{1/3}, |Q_0|^{1/4}),\qquad \delta_0=k/R_0^4 .
\]
After extraction $R_0/\rho\to\infty$, $R_0\to0$ and $\delta_0\to0$. On each fixed disk $\mathscr L(R_0 Z)/R_0^4$ converges in $C^2$ along a subsequence to
\[
 F_\infty(Z)=Z^3\bar Z+\alpha Z+\beta\bar Z+\gamma
\]
with at least one nonzero lower coefficient. At a zero where the full real derivative vanishes one has $Z^3+\beta=0$, so there are at most three such zeros. They are nonzero. At each, $\partial_Z\partial_{\bar Z}F_\infty=3Z^2\ne0$, giving a nonzero second directional derivative of one real component. Slicing in a disk of radius $\epsilon$ about each such point gives sublevel area at threshold $t$ bounded by $C\epsilon\sqrt t$, uniformly along the subsequence for large indices. Indeed remove the interval where the first derivative has magnitude below $\sqrt t$ and use monotonicity on the two remaining pieces. On the compact remainder finitely many boxes give area at most $C_\epsilon t$ by first derivatives or a positive lower bound on the modulus.

In this scaling the normalized integral over the fixed disk is bounded by a constant times
\[
 \delta_0^{-1/2}\int\min(1,\delta_0^2/|\mathscr L(R_0 Z)/R_0^4|^2)\,dA(Z).
\]
Dyadic summation from threshold $\delta_0$ bounds the limsup by $C'\epsilon$. Outside a sufficiently large fixed rescaled disk the quartic dominates to the cap boundary, giving $O_M((\rho/R_0)^6)$ by integrating $k^{3/2}r^{-8}$ against area. Sending $\epsilon$ to zero proves the vanishing along escaping sequences.

In particular for fixed $M$ there are $N_M$ and $k_M>0$ such that beyond the coefficient bound $N_M$ the normalized statistic is below $A_*/2$ for $k<k_M$. Otherwise choose a sequence escaping to infinity with $k\to0$. Combine with (7) for $N=N_M$ to prove (B).

## 6. Sharpness and equality

Along any sequence with $F_k\to F_*$, formula (7) gives convergence of the normalized statistic to $A_*$ by dominated convergence. The converse follows from (B). To realize this, subtract $b_*\sqrt k$ from each of the entries $11,22,12,21$ of the stiffness matrix, using matrix indices in the question. Leave the other entries unchanged. The change preserves transverse isotropy and preserves positivity for small $k$ by openness. It subtracts $b_*\sqrt k\,z^2$ from the planar splitting, leaves $w$ fixed and changes $D$ only by a quadratic term. Thus (6) gives $F_k=F_*$ and (7) gives $P_C(k)=\sqrt k A_*+O(k)$.

## 7. Checks

To reproduce the certificates follow ENVELOPE §5, LOCAL §3 and [INTEGER](INTEGER.md) §3. The last step includes the rational checks in FAR and OUTER. INTEGER independently proves (4) of OUTER using integer arithmetic after the scalar table. Its two box counts are 243,740 and 13,083. The alternative checks in OUTER §4 give the same conclusion. The proof uses no floating estimates of $b_*$. The scripts use local files and require no remote data.
