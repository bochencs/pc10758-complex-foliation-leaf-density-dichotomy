# Open sets of affine polynomial vector fields without a dense leaf

**Theorem.** For every \(n\ge3,\ d\ge2\), there is a nonempty Euclidean open set of degree-\(d\) leading terms in \(n\) variables such that for every choice of lower-degree terms the resulting polynomial vector field on \(\mathbb C^n\) has no dense regular complex leaf.

This gives a negative answer to the polynomial question in [PC-010758](https://openrsi.foundation/openrsi-physics/data/commons/p/537.json), attributed there to [Ilyashenko's Problem 14](https://doi.org/10.1088/0951-7715/21/7/T01). The counterexamples have positive Lebesgue measure in the full coefficient space. The companion proof treats the residual entire assertion.

## 1. An outward region

Write \(x\in\mathbb C^3,\ w\in\mathbb C^{n-3}\), omitting the second block and its restrictions if \(n=3\). Our model is
\[
 X_0(x,w)=(J(x),0),\qquad J(x)=(x_2^d,x_3^d,x_1^d).
\]
We use [Gehlawat, Proposition 5.2 and Theorem 6.1(i)](https://arxiv.org/pdf/2609.35597). For a positive \(C^2\) function \(r\) on \(\mathbb C^3\setminus\{0\}\), homogeneous by \(r(ax)=|a|r(x)\), at every critical point of \(r\) restricted to a complex trajectory of \(J\) we have
\[
 r_{\tau\bar\tau}>|r_{\tau\tau}|,\qquad dx/d\tau=J(x).              \tag{1}
\]
Indeed take \(r=(\sum |x_i|^{d+1}+\epsilon\|x\|^{d+1})^{1/(d+1)}\) for sufficiently small positive \(\epsilon\) in Proposition 5.2. The final positive power preserves the Hessian comparison at critical points. The first coordinate axis is critical away from zero by direct differentiation. Earlier work concerns the projective plane, including [Alvarez–Deroin for degree two](https://arxiv.org/pdf/2303.09313). Homogeneous lifts alone would lie in a proper linear subspace of the affine coefficients. The following argument gives persistence under general affine perturbations and couplings in arbitrary dimension.

Take a field \(X\) close in all coefficients to \(X_0\), and put
\[
 u=x/r(x),\qquad y=w/r(x),\qquad \rho=1/r(x),\qquad
 K=\{r(u)=1,\ |y|\le1,\ 0\le\rho\le1\}.
\]
The set \(K\) is compact. Define near it
\[
 F=(F_x,F_w)=\rho^d X(u/\rho,y/\rho),\qquad
 g=\partial r(u)\,F_x.
\]
The first formula extends polynomially over \(\rho=0\). We use the complex-linear differential with \(dr(v)=2\Re(\partial r\,v)\). At the model \(F=(J(u),0)\), hence \(F_x\) stays bounded away from zero on \(K\) for nearby fields.

Consider the real flow
\[
 (\dot x,\dot w)=r(x)\overline g\,F=r(x)^{1-d}\overline g\,X(x,w).
\]
Its trajectories stay in regular complex leaves wherever \(X\ne0\). Homogeneity gives
\[
 \frac{d\log r}{dt}=2|g|^2,\quad
 (\dot u,\dot y)=\overline g\,F-2|g|^2(u,y),\quad
 \dot\rho=-2|g|^2\rho.                                              \tag{2}
\]
Write
\[
 A=\bar\partial_{u,y}g\,\overline F,\qquad
 B=\partial_{u,y}g\,F,\qquad
 E=D_{\mathbb R}g[(u,y,\rho)].
\]
The last expression is the real radial derivative. Since \(F\) is holomorphic in \(u,y\), \(A\) is real and equals the Levi form of \(r\) evaluated on \(F_x\). By (2),
\[
 \dot g=gA+\overline g\,B-2|g|^2E,\qquad
 \frac{d|g|^2}{dt}\ge 2|g|^2(A-|B|-2|g||E|).                       \tag{3}
\]
For the model, \(g=r_\tau,\ A=r_{\tau\bar\tau},\ B=r_{\tau\tau}\) at \(u\). Thus (1) makes the bracket in (3) positive on the compact zero set of \(g\) in \(K\). By continuity there is \(\delta>0\) such that for all nearby fields this bracket stays strictly positive on \(K\cap\{|g|\le\delta\}\).

Fix a sufficiently small \(0<c<\delta\) and then shrink the coefficient neighborhood so \(|F_w|<c\) on \(K\). At \(|y|=1,\ |g|\ge c\) we have
\[
 (|y|^2)^{\boldsymbol{\cdot}}\le 2|g|\,|F_w|-4|g|^2<0.
\]
Together with (2) and (3), this makes
\[
 \mathcal R=\{r(x)\ge1,\ |w|\le r(x),\ |g|\ge c\}
\]
positively invariant. All active inequalities are strict in the inward direction, also at corners. On \(\mathcal R\),
\[
 r(0)e^{2c^2t}\le r(t)\le r(0)e^{2\max_K|g|^2t},                    \tag{4}
\]
where \(r(t)=r(x(t))\). Since \(r\) is equivalent to the Euclidean norm of \(x\) and \(|w|\le r\), no finite positive time escape or approach to \(x=0\) is possible. The flow is defined for all \(t\ge0\) there and escapes to infinity uniformly.

## 2. Closed leaves

Take a point on the first coordinate axis with \(r(x)=2,\ w=0\). The model field is regular there and \(g=0\). On its complex leaf the real differential of \(g\) is invertible at this point. Indeed for the model \(g=r(x)^{-d}\partial r(x)J(x)\). The differential of the last two factors combined in complex time is \(h\mapsto r_{\tau\tau}h+r_{\tau\bar\tau}\bar h\), invertible by (1).

Use a local flow box with a fixed transversal and complex time on each plaque. By the inverse function theorem the transverse coordinates together with \(\Re g,\Im g\) form local real coordinates, also with the field as parameter. We may therefore choose \(c\) in Section 1 small enough that, after shrinking the coefficient neighborhood and transversal, each plaque contains a compact disk \(D\) parametrized by \(|g|\le c\), with \(r>1,\ |w|<r\). Choose \(c\) first using the model chart and \(\delta\), then require \(|F_w|<c\) by shrinking the coefficient neighborhood. The disk interiors together contain a nonempty open set.

The real flow \(\Phi^t\) points transversely out of \(D\) along \(\partial D\) by (3), and \(\partial D\subset\mathcal R\). The set
\[
 M=D\cup\bigcup_{t\ge0}\Phi^t(\partial D)
\]
lies in one regular complex leaf \(L\). It is open in the intrinsic topology of \(L\). Transversality fills the opposite side along the boundary, and local flow maps transport this open collar along the outgoing trajectories. It is also closed in \(\mathbb C^n\). Indeed (4) forces any converging sequence of points on the outgoing trajectories to come from bounded times on the compact initial circle.

The inclusion of \(L\) into the ambient space is continuous, so \(M\) is both open and closed in \(L\). Thus \(L=M\) by connectedness. Each such leaf is closed and lies in \(r(x)\ge1\), hence avoids a fixed Euclidean ball. A dense leaf would have to meet the nonempty open union of disk interiors and equal one of these closed leaves. This is impossible.

We have proved the result in a full coefficient neighborhood of \(X_0\). Take an open neighborhood of its leading term such that with all lower coefficients zero, each member lies in the preceding neighborhood. For any such leading term and arbitrary lower coefficients, \(R^{-d}X(R\,\cdot)\) converges in coefficient space to that leading term as \(R\to\infty\). Dilation and multiplication by a nonzero scalar preserve absence of dense leaves. This proves the theorem. \(\square\)
