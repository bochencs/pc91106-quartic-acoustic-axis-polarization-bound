# Sharp second term for a fixed Frobenius budget

This additional result uses [README](README.md) and the direct axial calculation [AXIAL](AXIAL.md). Write $b=b_*$, $A=A_*$ and $M_0=2b/\sqrt{27}$. For fixed $M\ge M_0$ we have
\[
 \sup_{\|C-C_*\|_F\le M\sqrt k}P_C(k)
 = A\sqrt k + k\left\{\frac{5\pi}{12}-\frac{Ab}{3}
      +\frac A2 \sqrt{\frac{43}{90}(M^2-M_0^2)}\right\}+o(k).        \tag{8}
\]
An axially symmetric perturbation attains both displayed terms. For fixed $M<M_0$ the limsup of the normalized supremum is strictly less than $A$.

## 1. Variations at the reference

Let $\rho=k^{1/4}$, $\Delta=(C-C_*)/\rho^2$. For a subsequence with $F_k\to F_*$ and $\Delta$ converging, denote the limiting matrix by $D$. A dot on a chart quantity denotes first variation at $C_*$ in direction $D$, and subscripts on these variations denote homogeneous degrees. Use $D_{\rm ch}$ for the last shifted diagonal entry called $D$ in README. The first variation of the effective splitting satisfies
\[
 \dot{\mathscr L}=\dot A-\frac{6z}G\dot w+
             \frac{9z^2}{G^2}
       \frac{\dot D_{\rm ch}+3\Re(\bar z\dot w)/G}{1+9|z|^2/(2G^2)} .
\]
Convergence requires the constant and linear parts to vanish and the quadratic part to equal $-bz^2$. Thus $\dot A_0=0$, $\dot A_1=2zu$, $u=D_{35}+iD_{34}=\dot w_0$. Put $l=D_{46}+iD_{56}$. In real coordinates the linear constraints give
\[
 D_{15}=\Re u+D_{46},\quad D_{24}=\Im u+D_{56},\quad
 D_{14}=\Im u-D_{56},\quad D_{25}=\Re u-D_{46}.
\]
Consequently $\dot w_2=l|z|^2+z\Re(\bar z u)$ and $(\dot D_{\rm ch})_1=\Re(\bar z(u-2l))$. The cubic variation is
\[
 H=\dot{\mathscr L}_3=(2u/3-3l)z^2\bar z-\bar l z^3.                  \tag{9}
\]

Use the six coordinates
\[
 d=(n,j,c,z_0,s,f)=((D_{11}+D_{22})/2,D_{12},(D_{13}+D_{23})/2,
                      D_{33},(D_{44}+D_{55})/2,D_{66}).
\]
Their norm with weights $(2,2,4,1,2,1)$ is bounded by $\|D\|_F$. The real $z^2$ and $\bar z^2$ coefficients in the quadratic variation impose
\[
 \Lambda(d)=(n+j)/2-2c+z_0-3s=-b,\qquad N(d)=(n-j)/2-f=0.          \tag{10}
\]
Indeed the real coefficients from $\dot A_2$ are $(n+j)/2$ and $(n-j)/2-f$, respectively. The $z$ coefficient of $\dot w_1$ is $c+s$ and $(\dot D_{\rm ch})_0=z_0-s$. These identities follow by multiplying the strain matrix in the question.

The real $z^3\bar z$ coefficient of $J_D=\dot{\mathscr L}_4$ equals
\[
 C_4(d)=s-(n+f)/2+\tfrac53(c+s)-\tfrac76(z_0-s).
\]
To check it use $G=3+|z|^2+O(|z|^4)$. The degree-four variation is
\[
 \tfrac23 z|z|^2\dot w_1+
 z^2\left[(\dot D_{\rm ch})_2+\Re(\bar z\dot w_1)
                -\tfrac76|z|^2(\dot D_{\rm ch})_0\right],
\]
and the $|z|^2$ coefficient of $(\dot D_{\rm ch})_2$ is $s-(n+f)/2$.

## 2. Comparing with the axial family

Consider sequences with $P_C(k)/\sqrt k\ge A-O(\rho^2)$. By (B), $F_k-F_*=O(\rho)$. After extraction suppose $(F_k-F_*)/\rho\to T$ and $\Delta\to D$. The comparator $C^a$ is the axial family of README §6. Let $D^a$ be its constant scaled perturbation, with $C_4(d^a)=b/2$. We claim
\[
 \frac{P_C(k)-P_{C^a}(k)}{\sqrt k\,\rho^2}
 \ \longrightarrow\ -\frac A2(C_4(d)-b/2)+\mathcal H(T+H),\qquad
 \mathcal H(V)=\frac1{2\pi}\int_{\mathbb C}d^2W(F_*)[V,V]\,dA.         \tag{11}
\]

First replace each normalized statistic by the integral of $W(\mathscr L(\rho Z)/k)$ on the rescaled cap, with measure $dA/\pi$. The two errors agree to $o(\rho^2)$. Indeed the error densities divided by $\rho^2$ are bounded by $C(1+|Z|^2)(1+|Z|)^{-8}$ by §4 of README, including the area correction. At each fixed $Z=(X,Y)$ their limits are the same for both families. Here are details of the latter assertion. Set $j=\mathscr L(\rho Z)/k$, $V=v/\rho$, $U=(Y,-X)^T$, $m=\delta/k$ in the notation of README §4. The exact planar equation after elimination and division by $k$ is
\[
 \left[T(j)+h S -m I+\rho^2
 \left(-\frac{m VV^T}{G(G-km)}
       +\frac{ih(VU^T-UV^T)-k h^2UU^T}{G-km}\right)\right]p=0.
\]
The scaled eigenvalues are bounded. The limiting matrix has the two simple roots of $\det(T(F_*)+S-mI)=0$. Each root gives a smooth branch of $m$ and the planar line projection in $(\rho^2,j,V,G)$ near its limiting arguments by the implicit function theorem. In the full expectation the third component is $\rho$ times $-(V^T-ikh U^T)p/(G-km)$, and the off-diagonal block of $hJ_n$ is $i\rho U$. Thus the squared expectation including area is smooth in these same variables. At $\rho^2=0$ it equals $W(j)$ for every nearby $(j,V,G)$. The difference quotient tends to the partial derivative at $(0,F_*,3(X,Y)^T,3)$ for both families. Dominated convergence proves the comparison. The separated mode and the exterior are negligible by README §4.

For the remaining integrals use (6). At fixed $Z$, put $V_k=(F_k-F_*)/\rho+Q_3/\rho^2$. Then
\[
 j=F_*+\rho V_k+\rho^2\bigl(J_D(Z)+J_6(Z)+o(1)\bigr),
\]
where $J_6$ is the reference sextic. We have $V_k\to T+H$. For the comparator $V_k=0$ and $J_D$ is replaced by $J_{D^a}$. The differential of $\Phi$ at $F_*$ vanishes on degrees at most two by (A), and the linear integral of a cubic vanishes by parity. Thus the full-plane first variation in $V_k$ is zero. The tail of this first variation outside the cap, after multiplication by $\rho$, is $o(\rho^2)$ by the gradient bound in README §5. After subtracting the linear term, the difference quotient with denominator $\rho^2$ has an integrable majorant. Indeed (6) bounds the residual in the argument by $C\rho^2(|Z|^6+|Z|^4)$, while $V_k=O((1+|Z|)^3)$. Use the same gradient and Hessian bounds as in (7). Thus Taylor expansion under the integral is justified. The sextic cancels. Angular averaging extracts exactly the real spin-two coefficient of $J_D-J_{D^a}$ and the radial integral is $\int_0^\infty t^2 W'(t(t-b))\,dt=-A/2$. This gives (11).

## 3. The odd second variation

We show $\mathcal H(T+H)\le0$. Even and odd parts decouple by parity. The even part has nonpositive second variation by (A). Translation of the input variable permits adding $dF_*[\tau]$ for any constant vector $\tau$ to the odd variation without changing $\mathcal H$. Indeed translate the input of $F_*+\delta V$ by $\delta\tau$ and differentiate the unchanged integral twice at zero. The extra second-order change of the argument has degree at most two and zero first variation. These differentiations are dominated by quartic growth at infinity and the derivative bounds from README §5.

Write $Z=r e^{i\varphi}$. In the frame $e^{-2i\varphi}$ the real part of (9) is a first angular harmonic times $r^3$. The real cubic part of $e^{-2i\varphi}dF_*[\tau]$ is $4r^3\Re(\tau e^{-i\varphi})$, so choose $\tau$ to cancel that real cubic part. The remaining real part of the odd variation is $r$ times an angular function. At the real argument $p=t(t-b)$, $t=r^2$, the imaginary-direction second derivative of $W$ is negative and the mixed derivative is zero. The integral for the real part has the sign of
\[
 \int_0^\infty t W''(p)\,dt =\frac{2A''(b)+1/b}{b}<0 .
\]
For the identity integrate the derivative of $tW'(p)$ and use $\int W'(p)\,dt=1/b$ from stationarity. For the sign use §2 of README, which reduces the claim to $6A>b$. Splitting at $b/2$ gives $A\le 6\pi/b$, and $A>2.7417$ suffices. Hence the odd part also has nonpositive second variation.

## 4. The budget optimization

Use the weighted norm of §1. The representing vectors of $\Lambda$ and $N$ are orthogonal, with squared norms $27/4$ and $5/4$. Thus (10) requires $M\ge M_0$. For smaller $M$, (B) and compactness exclude even a sequence approaching the axial value. Let $\mu$ represent $C_4$ on $N^\perp$. Its coordinates are
\[
 \mu=(-13/40,3/40,5/12,-7/6,23/12,-1/5).
\]
The projection of $\mu$ onto the representing vector of $\Lambda$ is $-7/6$ times that vector. The orthogonal remainder has squared norm $43/90$. Hence over (10) and $\|d\|\le M$,
\[
 \min C_4(d)=7b/6-\sqrt{(43/90)(M^2-M_0^2)} .
\]
Every such tuple is realized by the transversely isotropic matrix with horizontal normal diagonal $n$, vertical diagonal $z_0$, off-diagonals $j,c,c$, shears $s,s,f$ and all other entries zero. Its norm is exactly the weighted norm, and $n-j=2f$. Taking the minimizing tuple and $C=C_*+\rho^2D$, the splitting is axial with vanishing constant and linear parts. The quadratic coefficient is $-b\rho^2+O(\rho^4)$ by (10) and the cubic vanishes. Thus $V_k\to0$ in (11). This realizes the claimed value, using (S1) of AXIAL. For the matching upper bound take any sequence within $o(k)$ of the supremum. The realized value ensures the hypothesis of §2. Apply (11) on subsequences and use §3 and the minimum above. This proves (8).
