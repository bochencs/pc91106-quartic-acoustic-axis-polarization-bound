# Integer certificates and independent outer-domain audit for PC-091106

Take the scalar table (K1) of [ENVELOPE](ENVELOPE.md). I checked [OUTER](OUTER.md) at f4e7dcff2eb7. The following independent implementation gives (4), including the same exceptional box, by integer arithmetic after (K1). It uses the reduction in that note, [bounds.py](scripts/bounds.py) and [FAR](FAR.md). It can replace both binary64 computations.

## 1. Intermediate region

Keep the notation of OUTER §2. On each of the four normalized parameter faces use $j/16\le l\le (j+1)/16$ for $24\le j\le80$. These intervals overlap at their endpoints and cover $1.5\le l\le\sqrt[3]{128}$. Use the two signs of $\gamma$ separately. Partition $v\in[0,3/2]$ by midpoint bisection to at most 16 levels. Every retained interval has the form $[x,y]/2^{17}$ with integers $0\le x<y\le3\cdot 2^{16}$. Write $X=v^3=u+e$ with
\[
 u=(x^3+y^3)2^{-52},\qquad |e|\le r=(y^3-x^3)2^{-52}.
\]
All parameters are exact multiples of $2^{-52}$ since the parameter depth is at most 48.

The function called `separate` bounds $\sigma Q(X)$ below, with $\sigma\in\{-1,1\}$. Use the parameter corner giving its lowest value for nonnegative $X$. For a lower bound take
\[
 \sigma Q(u)+r\{-|4u^3+2\beta u+\gamma|+r\min(0,C_\sigma)\},\quad
 C_+=6u^2+\beta-4ur,\quad C_-=-6u^2-\beta-4ur-r^2.
\]
Indeed the term after the linear Taylor polynomial is $e^2(6u^2+\beta+4ue+e^2)$. This bound retains the favorable sign of its even part.

Use signed integers in units of $2^{-52}$, rounding products down by arithmetic right shift. Here $0\le u\le27/8$ and $0\le r\le27/16$. The approximate $u^2$ has error below one unit. Squaring it costs at most $1+2u^2$ units relative to $u^4$. The total center error is below 27 units. The linear coefficient costs at most $4(1+u)+2<20$ units and each curvature costs at most $6+4+1=11$. Absolute value and minimum with zero are 1-Lipschitz. Including the two remaining products, the total error is at most
\[
               27+r(20+11r)+r+1<128.
\]
Subtract 128 units. A positive result $d$ therefore gives the lower bound $d\,2^{-52}$ on $|Q|$ with certified sign.

If both signs fail, take $t=0$ in the positive bound of (5). Otherwise a lower argument for $|l^8Q/v^4|$ in units of $2^{-14}$ is
\[
           t=\min\left(2^{25},\left\lfloor
                  d j^8/(4y^4)\right\rfloor\right).
\]
Both rational functions in (5) decrease on the nonnegative half-axis. The script rounds their values up in units of $2^{-24}$ using
\[
 \left\lceil\frac{190\cdot2^{28+24}}{200\cdot2^{28}+a\,2^{14}t+c\,t^2}\right\rceil,
 \qquad (a,c)=(60,23)\ \text{or}\ (36,28).
\]
On the negative side also take the minimum with $2^{23}$. Multiply by $(y^2-x^2)(j+1)^2$ to obtain the charge in units of $2^{-66}$. Every accepted box has a full radial partition for each sign with total below $1.298$. Rejection may stop at the first sign. Early stopping in the radial recursion uses the entire parent charge. Subdivision of the parameter box keeps both children. The choice of split coordinate and of trial depth affects only running time.

All products used before rescaling by 52 bits use signed 128-bit arithmetic. In real units the center polynomial and all displayed intermediate quantities have moduli below $512$, so they fit in the signed 64-bit variables after rescaling. The product $d j^8$ has fewer than 115 bits. The rational denominator is below $2^{56}$ and the numerator below $2^{60}$. The sum of both integrals before the tail is at most $2(3/2)^2(81/16)^2$ using the trivial rounded charge at most one. Thus the scaled sums fit in 128 bits. The tail and subtracted part give
\[
  \mathcal I <1.298+.00009+\tfrac{2}{3}(.87)\sqrt2\pi<3.876 .
\]

## 2. Compact region

Use the same compact domain, exception, scalar table, $C^1$ quadratic majorant and radial moments as in OUTER §3. The checker repeats every integer knot test. At the junction $d=1/2$ the two neighboring quadratics both give $(B+C)/2+40$ in millionths and have slope $50(C-B)$ in millionths per unit. Since their second derivatives are bounded above by $.2$, the tangent remainder is at most $.1$ times squared displacement across any number of cells in the spline domain.

Set $N=2^{32}$. Parameter endpoints are integers in units of $1/N$, as are the center and radius of each parameter interval. The program checks divisibility for each split and each integral. Radial endpoints are $x/m,y/m$ with $m=2^{k+1}$, $5\le k\le13$, $x=5i$, $y=5(i+1)$. The square and the measure of a cell are exact in units of $1/N$. The first cell for both signs is charged $2(1.26)$ times its measure.

For positive $x$, round endpoint values of $v^8,v^{-1},v^{-4}$ down in units of $1/N$, adding one unit where an upper bound is needed. Combine with the signed parameters using exact products before shifting back to scale $N$. The lower and upper endpoints of the resulting argument interval each round outward. For a direct upper bound the program uses either the largest table value in the indicated prefix or suffix, or the analytic tails.

* The prefix floor $468000$ in millionths dominates $.87/12^{1/4}$. The suffix floor $6667$ dominates $6/30^2$. The prefix ends at the ceiling of the upper argument in thousandths and the suffix starts at the floor of the lower argument. A box extending from below $-12$ to a nonnegative argument uses $1.26$.
* For a strictly negative tail take $Y$ equal to the negative upper argument, so $Y\ge12$. Choose $e$ from $-2$ upward so $j=\lfloor Y/2^{4e}\rfloor$ first falls below 16384. Then $1024\le j<16384$. The program bounds $10^6 K$ by $2^{-e}$ times the least integer $p$ with $j p^4\ge870000^4$. For a lower argument of at least 15 it rounds the positive rational tail upward in units of $10^{-6}/N$.

On every cell where the argument lies in $[-11,29]$ with width less than three one may use the integrated tangent bound instead. Use $c=(i-600)/50$ for a nearby knot. The scaled center in code is an integer differing from $Nc$ by less than one. The maximum scaled distance to the two argument endpoints is increased by one before applying the tangent remainder. With $d=A+C-2B$, the knot height and slope in millionths are $B+40+d/8$ and $25(C-A)$. The program stores height multiplied by $N$ and the slope unchanged.

Retain a common variable in $[-1,1]$ for each of $b,g,w$. The four monomial averages are rounded down in units of $1/N$. For example for $v^8$ the integer is
\[
 \left\lfloor\frac{x^8+y^8+x^2y^2(x^4+x^2y^2+y^4)}
                            {5(m^8/N)}\right\rfloor .
\]
The other three are $N(x^2+y^2)/(2m^2)$, $\lfloor2Nm/(x+y)\rfloor$ and $\lfloor Nm^4/(x^2y^2)\rfloor$. Thus the error of the mean argument for the **actual** parameters is at most $1+12+64+256=333$ units. Rounding down the constant term and the three affine coefficients costs at most four additional units in total. The knot position costs at most one. The program adds $340$ times the absolute slope in the units of the scaled height. This covers all these errors without depending on the variables. The quadratic remainder is rounded upward separately.

The direct scalar bound and the compensated affine bound are both valid throughout the parameter box. Select one per cell and sign. Multiply by the cell measure, sum both signs, and only then charge the three absolute coefficients of the common variables. The resulting upper sum uses units of $10^{-6}/N^2$. A partial sum reaching five causes rejection only. Acceptance compares the full sum to $3.877$ by integers. Only parameter boxes wholly inside the stated exception are skipped.

For range checks, $x,y\le40960$, so $5y^8<2^{125}$. The largest inverse fourth power multiplied by $N$ is below $2^{79}$, giving products below $2^{120}$ even with the largest scaled parameter. A positive lower argument is below $2^{18}$ before scaling, as the fourth-power inverse term is nonpositive. Its scaled square fits signed 128 bits. Each normalized linear coefficient of a mean argument within the spline test is bounded by the width of the argument enclosure plus the above rounding cost, since varying that one parameter over its interval stays in the enclosure. All integrated costs fit signed 128 bits even before the early rejection. Each coordinate comparison for the split uses at most three factors of size at most $257N$ and a factor of four.

## 3. Reproduction and checks

Run from this directory after obtaining (K1).

~~~sh
python3 -B scripts/bounds.py
python3 -B far.py
clang++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined annulus.cpp -o annulus-check
./annulus-check
clang++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined tight.cpp -o tight-check
./tight-check
~~~

The local signed-integer checks completed under the undefined-behavior sanitizer.

| File | Parameter boxes | Other counts | Largest upper sum rounded up |
|---|---:|---:|---:|
| [annulus.cpp](annulus.cpp) 0c9f6c20ae26 | 243740 | 465843090 radial calls | 1.297998641018 |
| [tight.cpp](tight.cpp) 8b13dd74fd32 | 13083 | 38581 partitions tested | 3.876993976219 |

The compact tail adds less than $.00002$. These estimates and FAR cover the entire domain outside the exceptional box. If both variable orders fall inside that box then $a\in[-63/32,-49/32]$, $|B|,|H|\le\sqrt{57/2048}<.17$, and $|G|,|D|\le11/64$. In particular $|G\pm D|\le11/32<\sqrt2/4$, so [LOCAL](LOCAL.md) applies.

I also checked the scalar maximization, power cancellation at $m=0$, derivative bounds, midpoint and interpolation errors, and index ranges in ENVELOPE §§1–4. The endpoint and interior derivative identities passed the separate symbolic script. Rerunning [certify.py](scripts/certify.py) a5137c685e8e with Arb precision raised from 96 to 144 bits reproduced the same table byte for byte, SHA-256 prefix ef93bfda4edf. This checks implementation stability. Both integer computations still depend on the analytic proof of (K1) and the angular reduction. Neither computation uses the original double-precision box decisions.
