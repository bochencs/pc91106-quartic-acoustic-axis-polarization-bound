# PC-91106. Independent mathematical check of the two scalar bounds

I checked [REDUCTION](modules/REDUCTION.md) 1e0cacf2,
[ENVELOPE](modules/ENVELOPE.md) 72acc069,
[LOCAL](modules/LOCAL.md) 12faf326 and the interface with
[OUTER](modules/OUTER.md) f4e7dcff. I read certify.py a5137c68,
analyze_slope.py and verify.py 4ad37da0 against these derivations.
I did not rerun their interval grids or the external box search.
I found no blocking issue in these two bounds.

## 1. Original convention and reduction

The question in the [original note](https://github.com/OpenRSI-Foundation/physics-commons/issues/9733)
asks about the limsup over a possibly irregular family of stiffness
matrices. The upper direction needs only the reduction in §§7–11.
For bounded rescaled coefficients, the two caps and two shears give
\(4/(4\pi)=1/\pi\). The plane block has eigenvalue squares
\(1+|F|^2/4\), with opposite circular expectations of that inverse
square root in magnitude. These factors agree with the normalization
\(W(F)=4/(4+|F|^2)\). For an unbounded sequence of scaled coefficients,
take a subsequence with \(R/\rho\to\infty\) as in §10 of the question.
The limiting rescaled quadratic correction vanishes since it is
\(O(\rho^2/R^2)\). Thus \(3Z^2\) is the mixed derivative.
The origin cannot simultaneously be a critical zero, since some
nonzero constant or linear term survives. Hence the sublevel argument
of §11 applies. Attainment in the elastic problem uses only the real
axial perturbation in §9. The proofs below actually cover every
complex correction of degree at most two. The two classes settled
in [#10314](https://github.com/OpenRSI-Foundation/physics-commons/issues/10314) impose extra
smallness on the constant term or on the linear terms.

For \(A=2\cosh h\), the absolute angular mean of
\((A-i\operatorname{Re}(e^{-i\theta}z))^{-2}\) is
\(1/(A\sqrt{A^2+|z|^2})\). It is integrable in angle, space and
\(h\) after substituting \(z=F\), by quartic growth at infinity.
The signed mean is \(A/(A^2+|z|^2)^{3/2}\).
The change \(s=2\sinh h\) then recovers \(W\). Rotation by half the
projection angle leaves \(x^4-y^4\) as the real leading form.
The determinant of the next linear change to \(u,v\) has modulus
\(\sqrt2\). Thus the comparison value in those variables is
\(\sqrt2 A_*\).

Holding \(u\ne0\) fixed and depressing the cubic in \(v\) gives the
stated \(t,\phi\), with absolute Jacobian \(|u|^{-1/3}\) for \(dv\).
The polynomial \(w^3+tw+\phi+iA\) has exactly one upper root counted
with multiplicity by continuation from zero parameters, so this root
is simple. The residue of the negative reciprocal square is
\(6z/(3z^2+t)^3\). To check its real factor, write
\[
 \kappa=2m^2+1/m,\qquad d=6xy/(A^{2/3}\kappa),\qquad d^2=p .
\]
The numerator in the real factor, after extracting \(m/\kappa^3\)
and the power \(A^{-5/3}\), is
\[
 1-3p+(x/y)d(3-p)
 =1-3p+(2+1/m^3)p(3-p)/6 .
\]
This agrees with \(R\), including the sign for \(x<0\).
The constant is \(4\cdot12\cdot3/2=72\) since
\(|u|^{-1/3}|du|=3|ds|/2\) for \(s=|u|^{2/3}\).
The argument of \(K\) therefore uses \(b=2a,\ g=|G|,\ w=H^2/3\).
Interchange of the axes gives \(g=|D|,\ w=B^2/3\).

## 2. Envelope

The critical root at \(m_0^3=1/7\) gives
\(q_*=m_0^2-1/m_0=-6/7^{2/3}\). For \(u=m^3>0\)
the positive numerator cutoff \(p_*\) is the only positive
root of the given quadratic. The derivative of that quadratic
in \(u\) at \(p_*\) is positive. Thus \(p_*\) decreases, while
\(p_m>0\) on \(0\le p\le3\). At the zero of the numerator
the derivative of \(R\) is strictly negative. In the cubic \(G\)
of (K2), for \(u\ge1/7\) a negative quadratic coefficient implies
a negative linear coefficient. The Descartes count, ignoring the
constant zero at \(u=1/7\), gives no sign reversal before \(p_*\).
Below that threshold \(G(0)>0\), \(G(1)<0\), and the second positive
zero is beyond \(p_*\). On \(0<p<5-2\sqrt5\) the quadratic in \(u\)
has signs negative and positive on its leading and constant terms.
This gives a unique positive \(u\) for each smaller root.
The resulting root is monotone and simple. Therefore the transition
to the endpoint maximum is continuously differentiable by \(R_m=0\).

For the interior branch, differentiating at fixed \(m\) uses
\(p_q=-12m^4/(1+2u)^2\), and differentiating at fixed \(q\) uses
\(m p_m=4[3u+(1-u)p]/(1+2u)\).
These operations give the polynomial identities used by the checker.
In particular \(R_{qq}-R_{mq}^2/R_{mm}\) has numerator
\(m^9(-48H+18J^2/L)\) over \(k^7(1+p)^5\), with \(k=1+2u\).
Multiplication by \(q^2\) leaves only \(m Z^2/144\) in place
of the power \(m^9\). This also explains regularity of the checks
at the closed box endpoint \(m=0\). The endpoint branch uses the
operator \((m^2/k)\partial_m\). The substitution \(z=u/k\)
simplifies \(qM'\) and \(q^2M''\) as claimed. The box directions
in curvature_bounds use decreasing \(p_c\), extended by zero,
and test the stronger tail whenever \(Z\ge48m^4\) is possible.

The second derivative in \(h\) follows by applying
\(-\tanh(h)(5+2q\partial_q)/3\) to the weighted expression.
In particular its squared differential operator gives
\(25+24q\partial_q+4q^2\partial_q^2\) before division by nine.
Taking two \(t\)-derivatives instead gives the integrated factor
\(72\int A^{-3}=72\pi/32\).
These bounds apply across a branch transition by continuity
of the first derivative. With (K3), the four error contributions
in millionths are below \(.423,.0047,.3777,.0099\), totaling
less than \(.817\). I checked the further integer divisors, ceiling
directions, signs for negative Euclidean division, both transition
nodes and cell lengths. The small mesh covers the entire stipulated
\([-3,12]\) without using a transition node in this interval.
The fourth-power negative test uses the larger absolute endpoint.
The positive-tail test uses the left endpoint for the decreasing
function. Analytic tails give \(2.02(.424)+1.58(.0075)=.86833\)
and \((13.5\log128+1.6)/\sqrt{128}<5.932\).
These are strict.

## 3. Local integral

The orthogonal \(x,y\) change in LOCAL gives \(q=B-H\) and
\(g_2=(G-D)/\sqrt2\) because the second phase is conjugated.
With a Gaussian inserted, differentiation in the opposite
rotation angles is integration by parts on the two lines.
The cross term remains real, quartic decay dominates the lower
terms at large radius uniformly with their common factor in
the angle, and the Gaussian controls angle zero. Formula (L4)
uses \(\xi\le \xi^2/3+3/4\) and a quadratic maximum.
The four resulting exponents are less than
\(.138,.413,.783,.763\). The needed moments of the quartic
majorant are
\[
  \frac12(.005)^{-(j+1)/4}\Gamma((j+1)/4),\qquad j=0,1,2,
\]
bounded by \(6.82,12.54,32.59\). The weight bound follows
from \(2/\sqrt\pi<1.2\). Thus both the Fourier and contour
limits are justified. The radial substitution in the equal
case yields \(r^2=\sqrt2\,t\), which accounts for (L6).

The hyperbolic two-coordinate change preserves the form of
signature \((1,-q^2/2)\). The largest possible subtracted
denominator fraction is \(.34^2(1.5^2+.55^2)/2<.148\).
After the mean-square bound, enlarging \(|q|\) to \(Q\)
only lowers \(L_1,L_2\). The three tail bounds evaluated
directly from (L5) and the stated power majorant are less
than \(.00217,.00402,.00176\), respectively.
Thus (L7) leaves strictly more than \(.08\) in each coefficient.
Averaging the two pairs gives \(.04(D^2+G^2+2q^2)\).

For the common phase let \(I=e^{-it^2/4}R\).
Integration by parts gives \(I''=-it I'-iI/2\).
The rephased equation is \(R''=-t^2R/4\).
Its derivative at zero and the two series parameters agree with
the gamma integrals on the ray at angle \(\pi/8\).
The radius rule in center_moments follows by taking a supremum of
the integral Taylor remainder and then using the same enclosure
for \(R''\). The shifts \(Y_{j+1},Y_{j+1},Y_{j+2}\) in the three
Taylor sums agree with the powers of \(x\) after removing \(g^2,g,g^2\).
At \(|g|=1/2\) the three absolute bounds are at most \(500e^{.77s}\)
for \(s\in\mathcal I\), so the omitted powers cost at most the
factor \(2^{-60}\). In the subsequent recurrence the odd moments
are divided by \(g\). The middle term therefore uses \(g^2\)
when \(m\) is odd, and the final squared norm uses \(g^2\)
when \(m\) is even. This includes the continuous extension at zero.
The grid contains \(s=1.5\) at a cell endpoint, so the piecewise
phase is enclosed on both sides. The 43 parameter intervals, the
four \(g^2\) intervals, and the monotonicity of \(K_0\) between
frequency endpoints match the stated tests.

## 4. Parameter coverage and equality

Using (4) of OUTER in both directions, the only remaining box is
\[
 a\in[-63/32,-49/32],\qquad
 |H|,|B|\le\sqrt{57/2048}<.17,\qquad
 |D\pm G|\le11/32<\sqrt2/4 .
\]
It lies entirely inside (L1). There is no condition on \(E\).
Thus these estimates, conditional on the outer check, cover all
real projections with all six real coefficients free.

Moreover equality in (L1) forces \(D=G=B-H=0\). By the uniqueness
of the axial maximum in #9733 §13, \(p_1=p_2=b_*/\sqrt2\), hence
\(B=H=0\) and \(a=-b_*/\sqrt2\). The resulting expression in (L3)
is \(\int\cos(sE)|F|^2\,d\mu\). The rephased \(F\) extends
continuously to zero with nonzero limit, giving strict loss
if \(E\ne0\). Equality in the complex problem therefore requires
the axial real polynomial at almost every projection angle.
Undoing rotation gives
\(F(z)=z^2(|z|^2-b_*)\), since two independent real projections
already determine each complex coefficient. This is uniqueness
for the effective polynomial. It does not require uniqueness
of the underlying stiffness family.
