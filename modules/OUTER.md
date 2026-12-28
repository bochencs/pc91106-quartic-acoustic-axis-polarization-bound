# The three-parameter bound

Use (2) of [REDUCTION](REDUCTION.md). This note proves
\[
  \mathcal I(b,g,w)<3.8771\quad\text{outside}\quad
  [-63/16,-49/16]\times[0,11/64]\times[0,19/2048].                 \tag{4}
\]
Here $g,w\ge0$. The proof uses the linear interpolation and tails in (K1) of [ENVELOPE](ENVELOPE.md). Define $L=\max(\sqrt{|b|},g^{1/3},w^{1/4})$.

## 1. Rational majorants and benchmark

Subtract the negative tail at all negative arguments. Write
\[
 R(t)=\left(K(t)-.87\,{\bf1}_{t<0}|t|^{-1/4}\right)_+,
\]
taking the subtracted term to be zero at zero. Put $S(y)=1/(1+y^2/6.4)$. We use
\[
\begin{split}
 R(t)&\le S(|t|),\\
 R(y)&\le .95/(1+.30y+.115y^2) \qquad(y\ge0),\\
 R(-y)&\le\min(.50,.95/(1+.18y+.14y^2))\qquad(y>0).                 \tag{5}
\end{split}
\]
On each table cell, bound the interpolant by the larger endpoint value. For each right-hand side take the larger absolute argument. On negative cells use that same argument for the subtracted term. This last bound extends through the open endpoint at zero from the left. Test the actual zero using the positive side. All these checks are rational after taking fourth powers of positive quantities. Beyond the table, (K1) suffices. At $y=30$ both positive-side bounds exceed $6/y^2$ and the ratios to $6/y^2$ are increasing.

[bounds.py](bounds.py) verifies (5). It also gives
\[
 A_*\ge A(157/64) \ge 12644829986660189975/4611686018427387904
   >2.7417,\qquad \sqrt2 A_*>3.8773.
\]
We used the lower sum of Soga, #10314 §4, with step $1/16384$ up to $32$. On each interval use the right endpoint for $t^2$ and the larger squared endpoint distance to $157/64$ for $(t-157/64)^2$. Round weights down in units of $2^{-48}$.

For $L\ge128$ the first line of (5) and [FAR](FAR.md) give $\mathcal I<3.84$ directly. The following two checks treat all remaining $L$.

## 2. Intermediate sizes

Assume $(3/2)^3\le L\le128$. By (3) in REDUCTION the subtracted tail costs at most $.87\cdot 2\sqrt2\pi/3$. For $l=L^{1/3}$ set $s=l^2v^2$ and
\[
 Q(X)=X^4+\beta X^2+\gamma X-\omega,\qquad
 (\beta,\gamma,\omega)=(b/L^2,g/L^3,w/L^4).
\]
Then $\max(|\beta|,\gamma,\omega)=1$. Reflect $\gamma$ for the minus sign in (2). For each sign the residual integral is
\[
      l^2\int_0^\infty 2v\,R(l^8Q(v^3)/v^4)\,dv.
\]
For $v\ge3/2$ we have $Q(v^3)/v^4\ge v^8-v^2-1/v-1/v^4\ge v^8/2$. The two tails cost at most $(48/7)(2/3)^{28}<.00009$ by (K1).

[middle.cpp](middle.cpp) covers the four normalized faces and $j/16\le l\le (j+1)/16$ for $24\le j<81$. It bisects rectangular parameter and radial intervals. Every parameter split covers its parent and each accepted test uses a complete radial partition for both signs. For $v\in[x,y]\subset [0,3/2]$ let $[u-r,u+r]=[x^3,y^3]$. Enclose $Q$ between its two extreme parameter corners. At each corner apply the exact Taylor bound
\[
 |Q(X)-Q(u)|\le r\bigl(|4u^3+2\beta u+\gamma|+
     r(|6u^2+\beta|+r(4u+r))\bigr).
\]
If the resulting interval lies on one side of zero use its distance to zero times $(j/16)^8/y^4$ in (5), choosing the appropriate sign. Otherwise charge $.95$. Multiply by $(y^2-x^2)((j+1)/16)^2$. The checker accepts only sums below $1.296$.

Here are explicit roundoff allowances. Both C++ programs require IEEE binary64, nearest rounding, no fast math, no contraction and assertions enabled. The radial depth is at most 16, so the endpoints are multiples of $3/2^{17}$, including any coarser endpoints. Their cubes are exact since $(3\cdot2^{16})^3<2^{53}$. The half-sum and half-difference have relative error at most $2^{-53}$, with zero represented exactly. In every case $u,r\le4$. The normalized parameter endpoints have dyadic depth at most 48.

The code adds $10^{-10}$ to the Taylor variation. In the two endpoint expressions, replace every operation by its absolute majorant and expand. The sum of monomial magnitudes is bounded by
\[
 (u+r)^4+(u+r)^2+(u+r)+1+10^{-10}<4200
\]
using $u,r\le4$ (or use the sharper $u+r\le 3.376$). To allow the initial rounding of $u,r$, use their relative error bound $2^{-53}$ for each occurrence. The sum or difference inside an absolute value uses the same estimate, by $\big||a|-|b|\big|\le |a-b|$. Each expanded term uses fewer than 50 rounding factors including repetitions from squaring. Thus the error is at most $4200((1+2^{-53})^{50}-1)<3\cdot10^{-11}$, safely inside the padding.

For the remaining operations all quantities in the cost formula are nonnegative. The difference $y^2-x^2$ is exact. The scaled variable has magnitude below $10^{32}$ by $y\ge 3/2^{17}$ and $l\le81/16$. Positive nonzero computed distances cannot underflow. For example the dyadic inputs of the last padded subtraction are of magnitude at most $4200$ with the variation term at least $10^{-10}$, so near cancellation the possible nonzero differences exceed $10^{-30}$. Counting 100 rounding factors or their reciprocals covers powers, constants, division and the depth-16 sum, with relative error below $10^{-12}$. The true residual including both tails is therefore less than $1.2961$. Adding the subtracted term gives less than $3.877$.

## 3. Compact range

If $L\le (3/2)^3$, the domain lies inside $[-12,12]\times[0,64]\times[0,256]$. Use $s=v^2$ in (2). For $v\ge 5/2$ the argument
\[
 T(v)=v^8+bv^2\pm g/v-w/v^4
\]
is at least $v^8/2$. The tail over both signs is at most $(48/7)(2/5)^{14}<.00002$.

[compact.cpp](compact.cpp) covers this box by bisection. It skips only boxes contained in the exception of (4). Each other box must have a certified upper sum below $3.877$. For each test it uses a uniform partition of $[0,5/2]$ into $2^k$ intervals, $k\in\{5,7,9,11,13\}$. The first interval costs $1.26$ times its measure for each sign. On every other interval $[x,y]$ enclose $T$ by ordinary interval operations. There are two upper bounds available.

First take a maximum on the argument interval. At each thousandth on $[-12,30]$ round the table interpolant up in millionths. Call the resulting integers $V_j$, with $j=12000+1000t$. On the low side of the peak use the prefix maximum up through an index past the upper end, with a floor of $.468$ for the negative tail. On the high side use the suffix maximum starting before the lower end. The suffix in use contains the sample at $t=15$, which dominates the positive tail beyond 30. Across the peak charge $1.26$. On intervals lying wholly in a tail one may instead apply (K1) directly. Assertions check the index directions and peak location.

The second bound retains linear dependence on the parameters until after integration. Let $c_i=(i-600)/50$ and $d=(t-c_i)/.02$. For $|d|\le1/2$, $1\le i\le2099$, set
\[
 10^6 P(t)=B+40+(C-A)d/2+
                (A+C-2B)(d^2/2+1/8),\qquad
 (A,B,C)=(V_{20i-20},V_{20i},V_{20i+20}).
\]
The pieces match in value and derivative. The integer checks give $A+C-2B\le80$, hence $P''\le.2$ on each piece. At all thousandths the spline exceeds the raised data by at least $10^{-6}$. Between adjacent thousandths its possible drop below its chord is at most $.2(10^{-3})^2/8$. Therefore it majorizes $K$. For $T\in[-11.9,29.9]$, using a nearby center and $\Delta\ge |T-c_i|$, we have the bound
\[
 K(T)\le P(c_i)+P'(c_i)(T-c_i)+\Delta^2/10.
\]
It remains valid across multiple pieces by continuity of $P'$. The averages of $v^8,v^2,1/v,1/v^4$ for $2v\,dv$ on $[x,y]$ are respectively
\[
  \frac{y^8+y^6x^2+y^4x^4+y^2x^6+x^8}{5},\quad
  \frac{x^2+y^2}2,\quad\frac{2}{x+y},\quad\frac1{x^2y^2}.
\]
These give an affine upper bound for each cell. Write each parameter as center plus half-width times a common variable in $[-1,1]$. Sum the four coefficients separately, including both signs. Bound the total by the constant coefficient plus the sum of the three absolute linear coefficients.

Each interval endpoint uses the next adjacent binary64 number in the outward direction after arithmetic, including square roots. The radial endpoints, their squares, the first cell width, and the sums $x+y$ are exact dyadics. An ordinary floating comparison may choose between two valid bounds or choose a finer partition. It cannot approve a box. Acceptance uses the upper endpoint and a downward-rounded threshold. The integer spline checks use 64-bit intermediates.

## 4. Reproduction

From the directory containing this file, after generating the table with ENVELOPE, run the following commands.

~~~sh
python3 -B bounds.py
clang++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off middle.cpp -o middle
./middle
clang++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off compact.cpp -o compact
./compact
~~~

The local run certified 17,718 interpolation cells. It accepted 244,808 intermediate parameter boxes with maximum computed sum 1.295999806231, then 13,232 compact boxes with maximum upper sum 3.876996532565. The strict comparisons in the programs precede decimal output.
