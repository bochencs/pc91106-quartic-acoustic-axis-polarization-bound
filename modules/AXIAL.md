# The sharp order of the finite-wave-number correction

Take the axial family from [the main proof, §6](MAIN.md). Equivalently let \(\epsilon=\sqrt k\), put \(b=b_*\), and subtract \(\epsilon b\) from entries \(11,12,21,22\) of the stiffness matrix. Then
\[
 P_C(k)=A_*\sqrt{k}+\frac{5\pi}{12}k+o(k).                          \tag{S1}
\]
In particular a uniform bound with \(o(\sqrt k)\) in place of \(C_M\sqrt k\) in (B) fails already for the fixed budget \(M=2b_*\).

## 1. Elastic gap at fixed rescaled radius

Use the chart of the main proof and put \(r^2=\epsilon t\). Rotate the horizontal coordinates so that the in-plane position is \((r,0)\). Before dividing by \(1+r^2\), subtract the tangential shear eigenvalue \(2+r^2\). On the radial and axial directions the remaining real block is
\[
 \begin{pmatrix}(3-\epsilon b)r^2&3r\\3r&3+r^2\end{pmatrix}.
\]
Its trace and determinant are \(3+(4-\epsilon b)r^2\) and \(3\epsilon^2 t(t-b)-\epsilon^3 b t^2\). Write \(p=t(t-b)\). At fixed \(t\) the smaller eigenvalue is the determinant divided by the trace up to \(O_t(\epsilon^4)\). Thus the signed physical gap from the tangential mode, divided by \(k\), is
\[
 q_\epsilon=p+\epsilon(2bt^2-7t^3/3)+O_t(\epsilon^2).             \tag{S2}
\]
This formula remains valid at either zero of \(p\).

The unit eigenvector of the large eigenvalue has radial-to-axial ratio \(r+O_t(\epsilon^{3/2})\). Its angle with \(n\) is \(O_t(\epsilon^{3/2})\). In this real elastic eigenbasis, \(J_n\) restricts to \(S\) times \(1+O_t(\epsilon^3)\) on the two shear modes, up to an orientation sign. Its coupling to the separated mode is \(O_t(\epsilon^{3/2})\). In the full Hermitian problem each close eigenvector has last component \(O_t(k\epsilon^{3/2})\). Schur elimination changes the shear matrix after division by \(k\) by \(O_t(k\epsilon^3)\). The model pair has gap \(\sqrt{4+q_\epsilon^2}\ge2\) in these units. The projector formula or elementary two-level perturbation therefore gives squared expectations \(W(q_\epsilon)+o_t(\epsilon)\) for both modes.

## 2. Justification of integration

Let \(U_\epsilon(t)\) be the mean of those two squared expectations times \((1+\epsilon t)^{-3/2}\) in a small fixed cap, extended by zero past its rim. Both caps together give
\[
 P_C(k)/\sqrt k=\int_0^\infty U_\epsilon(t)\,dt+O(k^{3/2}).
\]
For this family the cubic part \(Q_3\) in (6) vanishes by axial symmetry. The expansion (6) and relative error in §4 of the main proof give
\[
 |\mathscr L/k-e^{2i\varphi}p|\le C\epsilon(t^3+t^2),\qquad
 U_\epsilon(t)=W(\mathscr L/k)(1+O(\epsilon(1+t)))
\]
inside the cap. The segment joining the two arguments of \(W\) has modulus at least \(t^2/2\) for all sufficiently large \(t\), by taking the fixed cap small. Thus the difference quotient \((U_\epsilon-W(p))/\epsilon\) is bounded there by \(C(1+t)^{-3}\). The bounded interval follows from the same estimates with the global gradient bound. Outside the cap, \(1/\epsilon\le Ct\), giving the same integrable majorant.

## 3. Evaluation of the coefficient

Differentiate in the integral using the preceding domination and (S2). With \(I=\int_0^\infty tW(p)\,dt\), the coefficient of \(\epsilon\) is
\[
  \int_0^\infty W'(p)(2bt^2-7t^3/3)\,dt-\tfrac32 I .
\]
At the axial maximum \(\int t W'(p)\,dt=0\). Integration by parts of \(t W(p)\) and \(t^2 W(p)\) yields
\[
 \int t^2 W'(p)\,dt=-A_*/2,\qquad
 \int t^3 W'(p)\,dt=-I-bA_*/4 .
\]
Hence the coefficient is \((5/6)(I-bA_*/2)\). Since \(dp=(2t-b)\,dt\), the two passes over the negative range cancel and
\[
 I-bA_*/2=\tfrac12\int_0^\infty W(p)\,dp=\pi/2 .
\]
This proves (S1).
