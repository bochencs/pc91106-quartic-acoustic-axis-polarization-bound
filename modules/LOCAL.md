# PC-91106. A comparison on the central parameter box

Write \(K_0(w)=\int_0^\infty e^{-w\cosh r}\,dr\),
\(W(t)=4/(4+t^2)\), and
\[
  V(t)=4\int_0^\infty s K_0(2s)\cos(st)\,ds,\qquad
  A(b)=\int_0^\infty W(t^2-bt)\,dt,\qquad A_*=\max_b A(b).
\]
For the real polynomial
\[
 P(u,v)=uv(u^2+v^2)+2auv+H v^2+B u^2+Gv+Du+E
\]
we prove the following bound, with no restriction on \(E\).
\[
 \begin{gathered}
 -1.98\le a\le-1.47,\quad |H|,|B|\le .17,\quad
                 |D+G|,|D-G|\le \sqrt2/4\\
 \Longrightarrow\quad
 \frac1\pi\int_{\mathbb R^2} V(P(u,v))\,du\,dv
 \le \frac{A(\sqrt2 p_1)+A(\sqrt2 p_2)}{\sqrt2}
           -.04\big(D^2+G^2+2(B-H)^2\big)
 \le \sqrt2 A_* ,                                                   \tag{L1}\\
 p_1=-a-(H+B)/2,\qquad p_2=-a+(H+B)/2 .
 \end{gathered}
\]
All decimals are exact. The accompanying [verify.py](verify.py) checks two integral inequalities by interval arithmetic.

## 1. Expansion in the mixed term

Set \(u=(x+y)/\sqrt2,\ v=(x-y)/\sqrt2\). In these coordinates
\[
 P=f_{p_1,g_1}(x)-f_{p_2,g_2}(y)+qxy+E,\qquad
 f_{p,g}(x)=x^4/2-px^2+gx,\quad
 g_1=(D+G)/\sqrt2,\quad g_2=(G-D)/\sqrt2,\quad q=B-H .
\]
In particular each pair \((p,g)\) lies in
\[
       1.30\le p\le2.15,\quad |g|\le1/4,\quad
       |q|\le\min(.34,2(2.15-p)).                                    \tag{L2}
\]
The last inequality uses \(|H+B|+|B-H|\le.34\).

Take \(\theta=1/20\) and use the oriented line \(L=e^{i\theta}\mathbb R\). Define
\[
  T_m(p,g;s)=s^{1/4}\int_L(\sqrt s\,x)^m e^{is f_{p,g}(x)}\,dx,\qquad
  d\mu(s)=\frac4\pi\sqrt{s}\,K_0(2s)\,ds .
\]
Suppress parameters when unambiguous and use the index \(j=1,2\) to distinguish the two pairs. The required integral is
\[
 \int_0^\infty\operatorname{Re}\left[e^{isE}
        \sum_{m=0}^\infty\frac{(iq)^m}{m!}T_{m,1}\overline{T_{m,2}}\right]
                                                       \,d\mu(s).     \tag{L3}
\]

Here are convergence details. By integrating in \(s\), one has
\(V(t)=4\int_0^\infty\operatorname{Re}(2\cosh r-it)^{-2}\,dr\), so \(|V(t)|\le C\log(2+|t|)/(1+t^2)\) by splitting at \(\log(2+|t|)\). The spatial integral converges absolutely. Indeed on a large square annulus of scale \(R\) the dominant coordinate has derivative of magnitude \(\gtrsim R^3\), and slicing gives a bound \(O(R^{-2})\) by the integrability of \(V\).

Insert the factor \(e^{-\delta(x^2+y^2)}\) with \(\delta>0\) before Fourier inversion. For fixed \(s\) rotate \(x,y\) simultaneously by opposite angles from zero to \(\theta,-\theta\). This preserves the integral. Differentiation in the angle gives the difference of two total derivatives with zero boundary terms. Indeed \(xy\) stays real, and along this deformation the quartic decay absorbs all lower terms outside a fixed box, uniformly since \(\sin(4t)\gtrsim t\) for \(0\le t\le\theta\). The Gaussian handles the endpoints and all derivatives at fixed \(\delta,s\).

For quantitative bounds write \(\xi=|x|\) on \(L\). The logarithm of the modulus of the exponential divided by \(s\) is at most
\[
             -.099\,\xi^4+.215\,\xi^2+.0125\,\xi .
\]
For a mixed-term majorant use \(|xy|\le(|x|^2+|y|^2)/2\). The inequality
\[
 -.099\,\xi^4+(.215+r/2)\xi^2+c\xi
 \le -.005\,\xi^4+(.215+r/2+c/3)^2/.376+3c/4                         \tag{L4}
\]
follows by completing a square. For \(c=.0125\) the last two terms total less than .14, .42 and .80 for \(r=0,.34,.64\), respectively. Also \(\mu'(s)\le1.2e^{-2s}\) by \(\cosh t\ge1+t^2/2\). Consequently
\[
  \sum_{m=0}^\infty\frac{r^m}{m!}|T_m|^2
   \le49 e^{2 b_r s},\qquad (b_0,b_{.34},b_{.64})=(.14,.42,.80).     \tag{L5}
\]
Indeed integrate the absolute product on two copies of the rotated line and use
\(\int_{\mathbb R} e^{-.005 \xi^4}\,d\xi<7\).
This proves absolute domination for the rotated expansion, also with the Gaussian. Let \(\delta\) decrease to zero to obtain (L3).

Set \(U=T_0,\ V_2=T_2,\ F=T_0(p,0;s)\). One has
\[
                         \int |F|^2\,d\mu=\sqrt2 A(\sqrt2 p).         \tag{L6}
\]
To see this let the two parameter pairs be \((p,0)\) and set \(q=E=0\). In polar coordinates the polynomial becomes \((r^4/2-pr^2)\cos(2\varphi)\). The angular average of \(V(t\cos(2\varphi))\) is \(W(t)\). Indeed the mean of \((c-it\cos(2\varphi))^{-1}\) is \((c^2+t^2)^{-1/2}\) for \(c>0\) by the tangent substitution. Differentiate in \(c\), set \(c=2\cosh v\), and integrate in \(v\) using \(y=2\sinh v\). Finally put \(r^2=\sqrt2 t\).

## 2. A cancellation independent of the constant term

For any \(\lambda\in\mathbb C\) with \(z|\lambda|^2<1,\ z=q^2/2\), replace the pair \(U,V_2\) by
\[
   U'=\frac{U-z\bar\lambda V_2}{\sqrt{1-z|\lambda|^2}},\qquad
   V'_2=\frac{V_2-\lambda U}{\sqrt{1-z|\lambda|^2}} .
\]
The form \(U_1\overline{U_2}-z V_{2,1}\overline{V_{2,2}}\) on the two parameter pairs is unchanged. Its modulus is at most the arithmetic mean of \(|U'|^2+z|V'_2|^2\) on the two pairs, or equivalently the mean of
\[
        |U|^2-q^2\left(\frac{|V_2|^2}{2}
                       -\frac{|V_2-\lambda U|^2}{1-z|\lambda|^2}\right).
\]
This estimates terms 0 and 2 together before any absolute value on the individual terms. For the remaining terms simply bound the product of the moduli by the mean square. Use
\[
 \lambda=\tau+i(.2-\tau/2),\qquad \tau=\min(s,1.5)
\]
on the interval \(\mathcal I=[2^{-36},10]\). Outside that interval estimate terms 0 and 2 separately by their mean squares. In (L2) choose any bound \(Q\ge |q|\) with \(Q\le.34\). One can use a different \(Q\) for each parameter pair. Write
\(Z_0=(U-F)/g^2,\ Z_1=T_1/g\) with continuous extension at zero. Define
\[
 \begin{split}
 L_1&=-2\operatorname{Re}(F\overline{Z_0})-g^2|Z_0|^2-Q|Z_1|^2,\\
 L_2&=\frac{|V_2|^2}{2}-\frac{|V_2-\lambda U|^2}{1-Q^2|\lambda|^2/2}
                       -\sum_{m=3}^{20}\frac{Q^{m-2}|T_m|^2}{m!}.
 \end{split}
\]
The denominator is positive. Section 3 verifies on the boxes covering (L2) that
\[
              \int_{\mathcal I} L_1\,d\mu>.09,\qquad
              \int_{\mathcal I} L_2\,d\mu>.09 .                     \tag{L7}
\]

For each parameter pair, terms of order \(m\ge21\) inside \(\mathcal I\), after division by \(q^2\), cost less than
\[
          \frac{1.2\cdot49}{.34^2\cdot .40}(.34/.64)^{21}<.0022
\]
by (L5). Terms of order \(m\ge2\) outside \(\mathcal I\) cost less than
\(1.2\cdot49(2^{-36}+e^{-11.6}/1.16)/.34^2<.0041\) in the same units. When \(q=0\) all those terms vanish.

For \(L_1\) outside \(\mathcal I\), Taylor's formula along the real segment in \(g\) yields
\[
 |F|\le 7e^{.14s},\quad |Z_0|\le 33s^{3/2}e^{.14s}/2,\quad
 |Z_1|\le33s e^{.14s},
\]
using (L4) and \(\int_{\mathbb R}\xi^2 e^{-.005\xi^4}\,d\xi<33\).
Thus \(\int_{\mathcal I^c}|L_1|\,d\mu<.002\), by integrating
\[
 1.2e^{-1.72s}(231s^{3/2}+33^2s^3/64+.34\cdot33^2s^2).
\]
For \(s\ge10\) bound each power by its value at 10 times \(e^{.3(s-10)}\).
The resulting upper estimate in (L3) is the mean of the two expressions
\(\int|F|^2d\mu-.08(g^2+q^2)\). This proves (L1) by (L6).

## 3. Verification of the two integrals

The checker needs Python with python-flint. Run `python3 -B verify.py` with assertions enabled. Only the printed diagnostics use binary floating point. Arb balls at 96 bits provide all comparisons. The mesh and computations are specified here to allow independent reproduction.

For \(t=p\sqrt s\), multiply all \(T_m\) by the common unit phase \(e^{it^2/4}\). This preserves \(L_1,L_2\). Denote the rephased moments by the same letters below. After scaling \(x\) by \(s^{-1/4}\), the zeroth moment at \(g=0\) is
\[
 R(t)=e^{it^2/4}\int_L e^{i(y^4/2-ty^2)}\,dy,\qquad
 R''=-t^2R/4 .
\]
The equation follows by differentiation and integration by parts in \(y\). Rotating the line to angle \(\pi/8\) at zero gives
\[
 A=R(0)=2^{-3/4}\Gamma(1/4)e^{i\pi/8},\qquad
 B=R'(0)=-i\,2^{-1/4}\Gamma(3/4)e^{3i\pi/8}.
\]
The two power series solving the equation give
\[
       R(t)=A\,{}_0F_1(3/4;-t^4/64)
                  +Bt\,{}_0F_1(5/4;-t^4/64).
\]
At a ball center \(z\) the code evaluates this and its derivative by the series differentiation identity. For radius \(h\) and \(c=\sup t^2/4\), Taylor's formula bounds \(|R|\) on the ball by
\(M=(|R(z)|+h|R'(z)|)/(1-ch^2/2)\), with a positive denominator checked cell by cell. It then uses \(R(z)+[-h,h]R'(z)\) plus an error disk of radius \(ch^2M/2\). Each real component of \(R'\) on the ball is enclosed via \(R'(z)+[-h,h]R''\), using the equation and the new enclosure of \(R\). The gamma values above also suffice to check the elementary moment bounds used in §§1–2.

Write \(Y_j=T_{2j}(p,0;s)\) after the common phase. Differentiation and integration by parts give
\[
  Y_0=R(t),\qquad Y_1=\sqrt s\,(tR(t)/2+iR'(t)),\qquad
  Y_{j+1}=psY_j+i(2j-1)sY_{j-1}/2\quad (j\ge1).
\]
For \(Z_2=(V_2-Y_1)/g^2\) use
\[
 \begin{split}
 Z_0&=-s\sum_{j\ge0}\frac{(-g^2s)^jY_{j+1}}{(2j+2)!},\\
 Z_1&=i\sqrt s\sum_{j\ge0}\frac{(-g^2s)^jY_{j+1}}{(2j+1)!},\\
 Z_2&=-s\sum_{j\ge0}\frac{(-g^2s)^jY_{j+2}}{(2j+2)!}.
 \end{split}
\]
Keep \(0\le j<30\). For the absolute Taylor majorants take \(|g|=1/2\) in the linear term before expanding. Equation (L4) with \(r=0,c=1/2\) gives the exponential factor \(e^{.77s}\). The three absolute majorants at that radius are at most this factor times
\(4\cdot7,\ 2\cdot13 s^{1/4},\ 4\cdot33\sqrt s\), respectively. The middle constant uses \(\int_{\mathbb R}|\xi|e^{-.005\xi^4}\,d\xi<13\). Every omitted term is smaller by a factor at most \(2^{-60}\) when \(|g|\le1/4\). Hence \(500 e^{.77s}2^{-60}\) is an admissible absolute error for each sum on \(\mathcal I\). Finally the exact recurrence
\[
       T_{m+3}=psT_{m+1}-g s^{3/2}T_m/2+i m s T_{m-1}/2
                    \qquad (m\ge0)
\]
gives the moments through order 20. It follows by integrating a derivative on \(L\). Omit the last term at \(m=0\). The code stores each odd moment divided by \(g\), so only the parameter \(g^2\) is needed.

Divide \(p\) from 1.30 to 2.15 into intervals of length .02 with the last interval shortened. For a left endpoint \(p_0\) use \(Q=\min(.34,2(2.15-p_0))\). Use four equal subintervals of \([0,1/16]\) for \(g^2\). For \(s\) start with dyadic endpoints \(2^{-36}\) through \(2^{-9}\). For each \(j=-9,\ldots,3\), divide \([2^j,2^{j+1}]\) into \(\min(256,\max(8,128\cdot2^j))\) equal pieces, stopping at \(s=10\). There are 891 intervals. In each use monotonicity between the two endpoint values of \(K_0(2s)\). The products of interval enclosures with cell lengths enclose the integrals. The two strict inequalities in (L7) held on all \(43\cdot4=172\) parameter boxes.
