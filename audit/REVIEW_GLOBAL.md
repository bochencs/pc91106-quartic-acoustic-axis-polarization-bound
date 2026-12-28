# Independent review of PC-091106

## Scope and conclusion

I checked the formal problem at https://openrsi.foundation/openrsi-physics/#commons/p/PC-91106, [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9733) and [the prior solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/10314). The latter assumes either a small constant coefficient or small linear coefficients. The proof reviewed here handles both simultaneously without a size restriction.

The following components imply the stated limsup inequality for every admissible stiffness family. I found no mathematical obstruction to that conclusion. I tested the numerical bounds separately from the arguments that connect them. All computations used local files.

| Component | SHA-256 prefix |
|---|---|
| [REDUCTION](modules/REDUCTION.md) | 1e0cacf2e54e |
| [LOCAL](modules/LOCAL.md), [verify.py](scripts/verify.py) | 12faf326465f, 4ad37da0c6a0 |
| [ENVELOPE](modules/ENVELOPE.md), [certify.py](scripts/certify.py) | 72acc069a03b, a5137c685e8e |
| [analyze_slope.py](scripts/analyze_slope.py), [table](scripts/envelope.txt) | a2828ad2fb26, ef93bfda4edf |
| [FAR](modules/FAR.md), [far.py](scripts/far.py) | c3efed5a9fd5, 803b4a86b1f1 |
| [OUTER](modules/OUTER.md), [bounds.py](scripts/bounds.py) | f4e7dcff2eb7, 0a036b33b772 |
| [middle.cpp](scripts/middle.cpp), [compact.cpp](scripts/compact.cpp) | 154368910497, c3d6c5a12fc1 |

## 1. Physical normalization and sequences

The unnormalized elastic matrix in the north chart at the reference tensor has planar block \((2+r^2)I+3vv^T\), coupling \(3v\), and bottom entry \(5+2r^2\). In the radial and axial plane the shifted determinant at \(2+r^2\) is \(3r^4\). The two eigenvalues in that plane are distinct away from the pole. At the equator the three eigenvalues are \(1,2,4\). This gives a uniform gap off any fixed pair of polar caps for all sufficiently small perturbations.

With the scalar subtraction of proposal §4, the Schur denominator solves \(G=D+|w|^2/(2G)\) near 3. At the reference tensor \(D=3-r^2/2,\ w=3z\), so \(G=3+r^2+O(r^4)\). Thus \(L=3z^2-9z^2/G=z^2|z|^2+O(r^6)\). Congruence at the shifted energy gives blocks \(T(L),G\) and preserves inertia. The conjugating factors and their inverses stay bounded. The two small singular values are comparable to \(|L|\), so the elastic gap has the stated scale. The chiral bound follows by expanding in the real elastic eigenbasis, with the trivial bound at gaps below \(4k\).

For \(\rho=k^{1/4}\) and bounded scaled coefficients, each fixed disk in \(z=\rho Z\) gives the planar limit \(T(F)+J\). The physical squared-frequency prefactor \(k^2\) has no effect. The additional chart factor multiplying \(kJ_n\) is \(1+r^2\), tending to 1. The pair has squared eigenvalues \(1+|F|^2/4\), and each projector has squared expectation \(W(F)\). The third polarization contributes zero in the limit. The area factor tends to \(\rho^2=\sqrt k\) after scaling. The equal north and south caps and the two polarizations produce the coefficient \(4/(4\pi)=1/\pi\).

The proof needs no a priori convergence of the stiffness coefficients. Along a sequence realizing the limsup use \(R\) from proposal §10. If \(R/\rho\) is bounded, extract a coefficient limit. The exterior beyond \(MR\) costs \(O(M^{-6}(\rho/R)^6)\), by integrating \(r^{-7}\). If \(R/\rho\to\infty\), then \(Q/R^2\to0\) and at least one scaled linear or constant coefficient survives along a further subsequence. The derivative \(\partial_{\bar Z}G_0=Z^3+e\) vanishes at only finitely many points. At a critical zero the mixed derivative \(3Z^2\) can vanish only at zero, incompatible with a surviving lower coefficient. The small disks there give total sublevel area \(C\eta\sqrt u\) with \(C\) independent of the small radius \(\eta\). The complement gives \(C_\eta u\) for small thresholds. With \(\delta=k/R^4\), sum on thresholds \(2^j\delta\) with weights \(4^{-j}\), then divide by \(\sqrt\delta\). The limsup is \(O(\eta)\), hence zero. This verifies the escaping case even for nonsmooth \(k\)-dependence. The physical implication only requires the upper bound for the polynomial problem. For sharpness, the perturbation \(-b_*\sqrt{k}\) in each of \(C_{11},C_{22},C_{12},C_{21}\) realizes the axial limit and preserves positive definiteness for small \(k\).

## 2. Real projection and possible multiple roots

Averaging \((A-i\Re(e^{-i\theta}z))^{-2}\) gives \(A/(A^2+|z|^2)^{3/2}\). The average absolute value is \(1/(A\sqrt{A^2+|z|^2})\). The substitution \(s=2\sinh h\) gives \(W\) after integrating the first identity with factor 4. The second identity and quartic growth justify absolute exchange. For a fixed projection the angular zeros of the leading quartic are simple. In those sectors integration of \(O(1/(1+|P|))\) costs \(O(r^{-4}\log r)\) per circle before the area factor \(r\). This also gives absolute convergence. The Jacobian from \((x,y)\) to \((u,v)\) is \(\sqrt2\). The resulting target for \(J\) is therefore \(\sqrt2 A_*\).

For \(u<0\) the depressed cubic change reverses orientation, giving the positive factor \(|u|^{-1/3}\). The line \(u=0\) has zero area. A real root of \(P+iA\) is impossible. At \(t=\phi=0\) the three arguments are \(-\pi/6,\pi/2,7\pi/6\). The number in the upper half-plane, with multiplicity, stays one under every finite deformation of the real parameters. A repeated lower root has no effect. The double pole of \(-(P+iA)^{-2}\) gives residue \(6z/(3z^2+t)^3\).

For a check on the real part, scale \(z=A^{1/3}(X+im)\), set \(k=2m^2+1/m\), and put \(h=6Xm/k\). Then \(h^2=p\). The numerator after multiplication by the conjugate cube is proportional to
\[
 m(1-3p)+X(3h-h^3)=m\left[1+\left(\frac1{2m^3}-2\right)p-\frac{2+1/m^3}{6}p^2\right].
\]
This recovers both signs in REDUCTION. Each sign of \(u\) contributes \(|u|^{-1/3}|du|=(3/2)\,ds\), so the factor in \(K\) is \(12\cdot4\cdot3/2=72\).

For a quartic negative somewhere there are at least two distinct real roots. A possible conjugate pair can be replaced by a double real root, with the negative set preserved up to a point and the modulus reduced. No resulting root has order four. At the real roots the circular indentation terms vanish even at multiplicity three. The imaginary part of the analytic inverse fourth-root product is nonpositive on the line, with factor \(-1/\sqrt2\) on the negative intervals. The large arc contributes \(i\pi\). This gives (3), including repeated real roots. If the quartic is nonnegative, the negative-tail charge vanishes.

## 3. Local comparison

The orthogonal change in LOCAL gives \(q=B-H\), \(g_1=(D+G)/\sqrt2\), \(g_2=(G-D)/\sqrt2\). The identity \(|B-H|+|B+H|\le.34\) supplies both variable truncations in (L2). The mixed term stays real along the opposite contour rotations. With the Gaussian present the angle derivative is a sum of spatial total derivatives. Quartic decay dominates the lower powers uniformly, with the Gaussian controlling the real-line endpoint. The contour formula then admits dominated convergence by (L4)–(L5), including \(s\downarrow0\). Polar integration when both phases agree gives \(r^2=\sqrt2 t\), confirming (L6).

The common change of \(U,V_2\) preserves the Hermitian form of signature \((1,-q^2/2)\). One applies it with the actual \(q\) before replacing \(|q|\) by the separate upper limits \(Q\). The denominator is at least \(1-.34^2(1.5^2+.55^2)/2>.85\). The odd term \(m=1\) has coefficient \(|q|g^2|Z_1|^2\). The remaining terms cost the \(m\ge3\) sum in \(L_2\). At \(q=0\) these costs vanish. At \(g=0\) the analytic series for \(Z_0,Z_1,Z_2\) have finite values. No estimate divides by an actual zero.

The phase-corrected integral satisfies \(R''=-t^2R/4\). At zero the contour rotation yields the two gamma factors and their phases as printed. In the centered Taylor enclosure the coefficient \(c\) bounds the entire interval and \(ch^2<1\). The recurrence at \(g=0\) needs \(Y_{31}\), which the code supplies. The Horner loops retain \(j=0,\ldots,29\). Expanding absolutely at radius \(1/2\) bounds each omitted sum by \(500e^{.77s}2^{-60}\) after reducing to radius \(1/4\). In the general recurrence the odd outputs are divided by \(g\). Accordingly the \(g^2\) multiplier belongs on the middle term for odd \(m\), and on the norm of the new moment for even \(m\). The last index is 20. The mesh has endpoints at \(1.5\) and 10, so the definition of \(\lambda\) introduces no unsplit kink.

I reran all 172 parameter boxes on 891 frequency cells. The [local output](local.log) matched the supplied log exactly. The assertions compare Arb lower bounds before printing. An independent 128-bit evaluation of the exterior \(L_1\) loss, the exterior \(q^2\) loss, and the interior high-moment loss gives respectively less than .001758, .004020 and .002166. The certified .09 for both integrals leaves more than .08. Taking the mean of the two losses gives the coefficient .04 in (L1) because \(g_1^2+g_2^2=D^2+G^2\).

## 4. Envelope and integration error

For \(u=m^3\), the positive interval ends at the positive root of \((1+2u)p^2+(12u-3)p-6u=0\). This root is in \((2\sqrt3-3,3)\) and decreases with \(u\). A crossing of that root at fixed \(q\) must be from below because \(p_m>0\) for \(0\le p\le3\). The endpoint therefore has \(G<0\). For \(u\ge1/7\), the sign-change argument for \(G\) is valid also at \(u=1/7\), after discarding the zero constant term. For \(0<u<1/7\) the signs at \(0,1,\infty\) yield two simple positive roots. The smaller stays below \(5-2\sqrt5\). At fixed \(p\) strictly between zero and that limit the quadratic in \(u\) has opposite signs at zero and infinity and only one positive root. This proves monotonicity. The crossing is transverse and the two formulas for \(M'\) coincide at \(q_*=-6/7^{2/3}\). Thus a jump in the bounded second derivative gives no extra term in either interpolation or midpoint quadrature.

The auxiliary symbolic script verified all five derivatives of \(R\) and both endpoint derivatives. I also checked the conversion \(z=u/(1+2u)\), \(q=m^2-1/m\), and the interior cancellation \(q=-Z/(12m^4)\). In the first interval meeting \(m=0\) the bisection at zero selects the nonzero limiting root. The numerator of \(R\) cancels the apparent singular powers in \(q M'\), \(q^2M''\) and \(f^4\). The code evaluates these canceled expressions. The bound on \(L\) in the interior controls the denominator in the differentiated maximizer condition. The derivative cut for the stronger negative tail is \(Z\ge48m^4\). The conservative test includes any undecided box.

For the weights, \(72\cdot .080\int(2\cosh h)^{-3}\,dh=72\cdot .080\,\pi/32<.57\) on the positive half-line. The coefficients \(25,24,4\) and \(5,2\) in the second derivative with respect to \(h\) follow by the chain rule. The stated .37 bound follows from (K3). The quadrature error, omitted integral, scalar interpolation and integer rounding allowances sum to less than .817 millionths before final rounding. The number of samples and all signed products fit the stated array ranges. In particular, \(128000(6.3\cdot10^9)<81000\cdot10^{10}\), with room for the next bin. The negative extreme \(-32000\) is also in range. The branch classifier uses 64-bit cubes of the scalar indices with maximum absolute value \(81000\). The last power comparisons for negative arguments use unbounded Python integers. The two transitions at \(-3.010,12.010\) receive the larger .01-mesh allowance. At \(h\le3\), \(32/(2\cosh3)^{2/3}>4\). The large negative-tail estimate is \(2.02(.424)+1.58(.0075)=.86833\). For the positive tail the final elementary formula is decreasing for \(t\ge128\) and already below 6 at 128.

I regenerated the table from scratch in the review directory, then compared it byte for byte to the input used by the outer programs. Both agreed. The [regeneration output](certify.log) records the 102001 scalar samples, 17719 table nodes and peak at \(-1.487\).

## 5. Coverage of the outer parameter domain

The residual has a jump in the definition at zero. The negative-side bound is used only at strictly negative arguments. The positive check supplies the actual value at zero. The arbitrary-sign interval containing zero costs .95. Both the original rational checker and [independent.py](independent.py) verified the 17718 cells. For \(t\le-12\) the residual vanishes. At \(t\ge30\) the two comparisons against \(6/t^2\) continue by monotonicity of their ratios.

For \(L\ge128\), the substitution \(u=Lx\) gives the factors \(L^{2/3}|x|^{-1/3}\) in the measure and \(L^{8/3}|x|^{-4/3}\) in the argument. The overall factor \(2/3\) remains outside. The quantile spacing in FAR uses the length of a sublevel set, so it also applies if the set has several components. Alternating signs in the leading-coefficient identity give \(2^{2m-1}\) for the shifted Chebyshev nodes. Raising \(B_m\) to \(3m\) yields \(h^4l^{-m}L^{2m-8}c_m^{-3}\) times \(2^{6m-3}M_m^{3m}\). The nonderivative bound cubes to the \(h^7L^{-14}\) expression in the code. Each rational endpoint range encloses its monomial, including negative linear coefficients. For the short intervals near zero one of the normalized coefficients has modulus one. Its corresponding \(c_0,c_1,c_2\) is at least \(1/2\) as claimed. Even the slowest decay, the \(m=2\) case, has coefficient \(2^{3/2}(1.78)128^{-2/3}2^{2/3}\sqrt2<1\) times \(l^{1/3}\). The integer-root routine starts above the positive root and terminates at the floor before its exact ceiling check. My five sums in \(10^{-9}\) units were 987383439, 1815979591, 1886314527, 293727545 and 355042203.

For \(27/8\le L\le128\) put \(l=L^{1/3}\). The slabs cover \([24/16,81/16]\), whose upper endpoint cubed is \(129.746337890625>128\). Four faces cover every normalized triple. At a given positive \(X\), both parameter corners in the code bound \(Q(X)\) by monotonicity even after reflecting the linear coefficient. The Taylor variation at the two corners includes the linear, quadratic, cubic and quartic terms. I checked the roundoff count in OUTER separately. The radial cubes are exact since \((3\cdot 2^{16})^3<2^{53}\). The expanded absolute majorant using \(u,r\le4\) is \(8^4+8^2+8+1+10^{-10}<4200\). Fewer than 50 multiplicative roundoff factors along each monomial include the duplicated squaring inputs, initial \(u,r\) and all sums. Thus the error bound \(4200((1+2^{-53})^{50}-1)<3\cdot10^{-11}\) fits within the padding. This controls the sign test. After that step the rational costs are decreasing functions of nonnegative distances, and all arithmetic on their magnitudes uses positive terms. The exact dyadic area, depth-16 pairwise summation and reciprocal operations fit within the \(10^{-12}\) relative allowance. Any early rejection requests refinement. It cannot certify a partial sum below the threshold. For \(v\ge3/2\), the argument is at least \(l^8v^8/2>15\). Integration on both sides gives \(48(2/3)^{28}/7\).

For \(L\le27/8\), the powers \(L^2,L^3,L^4\) fit the limits \(12,64,256\). With \(v\ge5/2\), \(12/v^6+64/v^9+256/v^{12}<1/2\), so the two tails cost \(48(2/5)^{14}/7\). For the direct table bound the prefix maximum uses a floor .468 greater than \(.87/12^{1/4}\). The suffix contains the \(t=15\) value, larger than \(6/30^2\). The indices are selected on the conservative sides of the peak and checked by assertions. For the integrated affine bound, the four averages in OUTER follow by integrating against \(2v\,dv\). Each signed coefficient uses one common parameter displacement over the whole partition. Bounding their final sum by three separate magnitudes is valid. The test that chooses the better of two proven enclosures cannot affect validity. Division is only by intervals with positive lower endpoint. Adjacent floating-point rounding is outward on each primitive bound, with dyadic \(x^2,y^2,x+y\) exact.

### Quantifier in the spline check

The reviewed program tests local offsets \(-10\le j\le10\) at each coarse center. The Taylor bound in the integration loop can cross several such pieces. I initially questioned this use. The missing implication in that objection is derivative continuity. At a common interface the two values in millionths are both \((B+C)/2+40\), and both derivatives in the same units are \((C-B)/.02\). The bound on \(P''\) is one-sided, which suffices for both the chord and Taylor estimates. On all relevant segments \(P'(t)-.2t\) is nonincreasing. Therefore no enlarged loop is required for the stated theorem.

For an independent check I also tested the single upper parabola based at **each** center against **every** thousandth in the entire table. If \(j\) is the signed offset in thousandths, the comparison before dividing by \(800\cdot10^6\) is
\[
 800(B+40)+100(A+C-2B)+20j(C-A)+80j^2-800(V_{20i+j}+1)\ge0.
\]
All \(2099\cdot42001=88160099\) comparisons passed with minimum 15560 at center \(-1.500\) and argument \(-1.501\). The minimum before reserving one millionth is 16360. Between successive thousandths the parabola lies at most .025 millionths below its chord. The raised endpoint data interpolate above the original linear interpolant. This independently justifies the larger range. The native code and my supplemental check exercise different quantifiers.

## 6. Numerical reproduction and final interface

I compiled the current C++ sources with Apple Clang 21.0.0 on arm64 using C++17, optimization level 3, no fast math, contraction disabled and assertions enabled. I used Python-FLINT 0.9.0 and NumPy 2.5.5 for the Arb programs. No external code from the proposed problem or prior solution was run.

| Program | Independent local rerun of the supplied source |
|---|---|
| bounds.py | 17718 cells, axial lower sum \(12644829986660189975/4611686018427387904\) |
| middle.cpp | 244808 boxes, 464395785 radial calls, maximum 1.295999806231 |
| compact.cpp | 13232 boxes, 39382 tests, maximum 3.876996532565 |

The supplemental [independent checker](independent.py) uses a separate detuning \(2513/1024\), rounding a lower sum down at scale \(2^{-45}\). It gives \(A_*>2.74191097\) and hence \(\sqrt2 A_*>3.8773\). Its conservative upper totals for the compact, intermediate and distant ranges including the charged tails are below 3.877019, 3.872953 and 3.835662 respectively. Only the compact range admits a local exception.

Apply (2) first in the stated order and then with \(u,v\) interchanged. If both triples fall in the exception, then
\[
 -1.96875\le a\le-1.53125,\qquad |B|,|H|\le\sqrt{57/2048}<.17,\qquad
 |D\pm G|\le 11/32<\sqrt2/4.
\]
This lies in LOCAL, including equality at all endpoints and arbitrary \(E\). In every other case OUTER yields the strict inequality. Dividing by the Jacobian factor \(\sqrt2\) and averaging proves the bound for all complex coefficients of the lower polynomial. The smaller physical class follows from §1.

The independent script supplements the supplied certificate. It checks the full set of parabola comparisons, the residual inequalities, the constant budgets and the benchmark. I did not separately reimplement the entire Arb frequency calculation, the envelope maximization or both adaptive subdivisions. The run uses the published record.

## 7. Stability and the finite-wave-number estimate

I checked [the assembled proof](modules/MAIN.md), SHA-256 prefix 6baf3d8aa1e6, after the preceding component checks. Its stronger conclusions (A)–(B) also hold.

At the stationary point the integration-by-parts identity for \(Y\) gives \(B_0'=-bA/8\). Differentiation then gives the negative second derivative as stated. For nonconstant coefficients in the local box, the pair \(p_1,p_2\) controls both \(a+b_*/\sqrt2\) and \(B+H\). The explicit negative terms in LOCAL control the remaining coordinates. For the constant direction, the cosine transform has a nonzero absolutely continuous measure by (L6). Its deficit is quadratically positive near zero, positive on compact sets avoiding zero and uniformly positive near infinity. On the rotated lines the mixed difference with \(\xi\) costs \(C\|\xi\|\min(1,|E|)\), since the linear and quadratic factors from differentiation become \(O(s^{3/4})\) and \(O(s^{1/2})\) after rescaling near zero. Together these estimates control the sum of the squared coordinate errors up to the stated truncation. The angular mean of the squared projections has zero kernel by continuity in angle and invertibility of the planar variable change. This handles the full twelve-dimensional real coefficient space.

For the relative error, put \(d=r+\rho^2\). The denominator shift in the elastic Schur term costs \(O_M(d^2(k+|\mathscr L|))\). The imaginary rank-two cross term is antisymmetric times \(i\), with coefficient \(O_M(krd)\). The resulting two-vector of splitting coefficients and the chiral coefficient together have relative norm error \(O_M(d^2)\), uniformly even if \(\mathscr L=0\). For the full expectation the real coupling term is again proportional to \(p^*Sp\). The additional \(O(kr^2)\) is relative \(O_M(d^2)\) because \(|p^*Sp|\gtrsim k\) on the cap. The bounded-coefficient segment in (7) has quartic growth uniformly outside a fixed disk, so the gradient and Hessian decay as powers 12 and 16. All error powers are integrable against planar area, including the Hessian times \(R^{12}\). The cubic term is odd at zero linear coefficients. The mean-value estimate and Young's inequality give the stated \(O_{M,N}(\rho^2)\) upper error. The escaping-coefficient argument in §1 applies to the new choice \(R_0\) because \(\|Q_2\|=O_M(\rho^2)\). A diagonal sequence establishes the finite cutoff \(N_M\). The coefficient of the truncated deficit can be kept universal by decreasing it before choosing the \(M\)-dependent remainder bound.

In [AXIAL](AXIAL.md) I give a separate calculation for the sharpness family. The positive second coefficient \(5\pi/12\) shows that the normalized error order in (B) cannot generally be improved. The independent numerical checks are in [independent.log](independent.log).

## 8. The sharp budget correction

I also checked [BUDGET](modules/BUDGET.md), SHA-256 prefix 7693a5dc732a, including its boundary value \(M=2b_*/\sqrt{27}\). Equation (11) retains the negative \(mVV^T\) term, the imaginary cross term and the negative quadratic term in \(h\). At \(k=\rho^4\) the reference expansion, the smooth elimination of the third axis and the integrable remainder bounds agree with the axial calculation.

Writing \(u=D_{35}+iD_{34}\) and \(l=D_{46}+iD_{56}\), the first cubic variation is \((2u/3-3l)z^2\bar z-\bar l z^3\). Translation by \(\tau\) changes the real cubic by \(4r^3\Re(\tau e^{-i\phi})\). After this real part is removed, the sign of \(\int t W''=(1/b+2A'')/b\) is strictly negative. The remaining translation term is linear and belongs to the quadratic stability test.

On the rotation average put \(a=n-f=(n+j)/2\). The metric is \(4a^2+5f^2+4c^2+z_0^2+2s^2\). The two linear forms \(\Lambda=a-2c+z_0-3s\) and \(Y=7s/3-f+2(c-z_0)/3\) have squared dual norms \(27/4\) and \(3+43/90\), with inner product \(-9/2\). Projection onto \(\Lambda=-b_*\) gives \(Y\ge 2b_*/3-\sqrt{43(M^2-4b_*^2/27)/90}\). The invariant perturbation at the minimum has no cubic and realizes the bound. This check concerns the fixed-budget second term. It requires no further numerical certificate.
