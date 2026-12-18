# No three-qubit Bell transitivity with three binary settings per side

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90321 / Partial solution / 18 December 2026

## 1. Result and scope

Use the single-copy state problem of [1,2]. The parties each have
one qubit. Each edge is tested separately with arbitrary finite POVM
menus. Measurements at a shared vertex need not agree across edges.
There is no filtering, postselection or tensor-power activation.

**Three-setting obstruction (Theorem 4, §§7–8).** Every three-qubit
state has at least one pair local for **all** tests with at most
three binary settings per party. The pair can be chosen before the
settings. The proof covers both CHSH and $I_{3322}$, with unrestricted
measurement directions and marginal terms. Thus the null outcome
of the three-setting search in [2, §V.2] holds for *all* pure and
mixed three-qubit states, not just the sample. This leaves larger
menus and nonbinary outcomes open.

**Theorem 1.** The following statements are equivalent:

1. There are nonlocal $AB,BC$ marginals with a nonempty completion set
   such that **every** completion has nonlocal $AC$.
2. Some three-qubit density matrix has all three two-qubit marginals
   Bell-nonlocal.
3. Some three-qubit **pure** state has all three marginals nonlocal,
   and any two determine that state uniquely among all density matrices.

The passage from 2 to 3 keeps the very same three finite tests and
does not decrease any score. It may **change the given marginals**:
this is a theorem about existence, not a certification procedure
for an arbitrary given mixed completion. The argument works from any state in 2.

**Quantitative versions.** We show equality of the two optimized
margins (§4), give a state-independent spectral test for any fixed
three Bell operators (§2), and bound the effect of marginal errors
(§5). In particular, any positive simultaneous margin $\gamma$ in
our normalization yields a transitivity example tolerating errors
$\gamma^4/65536$ in both given marginals, with one fixed end test
working across the whole uncertainty set. Section 6 gives two-sided
additive approximation with explicit finite rational menus.

We **do not** exhibit a positive margin or show it must vanish.
The sign question in [1] remains open. The reduction removes
mixed states and the search over alternative completions. Chen
et al. [2, §V.2] searched pure states numerically and used generic
uniqueness. Results on generic uniqueness [3,4] do not by themselves
give a quantitative guarantee for the particular pure state obtained
without perturbing any scores. Our argument uses a qubit channel
on one endpoint. The restriction to three test scores in the pure
replacement step is also significant.

\newpage

## 2. Three tests only require pure states

For a finite Bell experiment a real coefficient array $c$ defines
a linear score on the probability table. Subtract its local maximum
$\beta(c)$, obtained by enumeration of deterministic assignments.
The resulting gap on a marginal is the expectation on the full
three-qubit state of a Hermitian matrix $H$: take the corresponding
linear combination of product effects, subtract $\beta(c)I$ and
insert an identity at the unused qubit. Finite-polytope separation
gives a strictly positive gap whenever a table is nonlocal.

**Lemma 1.** For any three Hermitian matrices $H_1,H_2,H_3$ in a
common finite dimension and any state $\rho$, a pure state in its
support attains the same or higher expectation of each matrix.

**Proof.** If $\rho$ has rank $r\ge2$, the Hermitian matrices on
its support have real dimension $r^2>3$. Find nonzero Hermitian $D$
on that support solving the three homogeneous equations
$$
 \operatorname{tr}D=\operatorname{tr}D(H_1-H_3)
 =\operatorname{tr}D(H_2-H_3)=0.
$$
Change sign if necessary to get $\operatorname{tr}(DH_3)\ge0$.
The perturbation adds the same nonnegative increment to all
three expectation values. Since nonzero traceless $D$ has both
signs, the positive ray $\rho+tD$ has a finite last positive
semidefinite point. Specifically on the support take
$t=-1/\lambda_{\min}(\rho^{-1/2}D\rho^{-1/2})>0$.
At this point the trace is one and rank drops. Iterate. $\square$

Hence for fixed tests the best common gap is
$$
 \max_{\|\psi\|=1}\min_i\langle\psi|H_i|\psi\rangle
 =\min_{\substack{p_i\ge0\\ \sum p_i=1}}
   \lambda_{\max}\left(\sum_i p_i H_i\right).                   \tag{1}
$$
Indeed replace pure states by all density matrices by Lemma 1.
Any weighted average upper-bounds the minimum. Conversely for
$t$ strictly larger than the optimal minimum, the compact convex
set of mixed expectation triples is disjoint from $[t,\infty)^3$.
Strict separation gives a nonzero normal with nonnegative entries
(otherwise the infimum on that orthant is unbounded below).
Normalize its sum to one and take $t$ down to the optimum.
Compactness supplies a minimizing weight vector.

\newpage

## 3. When do two marginals force a pure completion?

Let $D(\rho,\sigma)=\|\rho-\sigma\|_1/2$. Write the two-qubit
Bloch expansion with Pauli vector $\sigma=(X,Y,Z)$:
$$
 \rho_{AB}=\tfrac14\left(I\otimes I+(a\cdot\sigma)\otimes I
  +I\otimes (b\cdot\sigma)+\sum_{ij}T_{ij}\sigma_i\otimes\sigma_j\right).
$$
Define $C=T-ab^{\mathsf T}$ and write $s_2$ for its second
singular value in decreasing order. This is the **centered**
matrix, not the uncentered CHSH matrix.

**Lemma 2.** The distance to the separable states is at most
$3s_2/[2(1+2s_2)]$. In particular entanglement forces $s_2>0$.

**Proof.** Choose a unit vector $v$ perpendicular both to $b$ and to
a leading right singular vector of $C$. Then
$\|Tv\|=\|Cv\|\le s_2$. In a local basis on Bob where $v$ is the Y
axis, transposition flips just that direction. Thus the difference
between the state and its partial transpose is
$\tfrac12 (Tv\cdot\sigma)\otimes(v\cdot\sigma)$ in the corresponding
axes, with operator norm at most $s_2/2$. Therefore
$$
 \frac{\rho_{AB}+(s_2/2)I_4}{1+2s_2}
$$
is positive with positive partial transpose, hence separable by
[5, Theorem 3]. Use $D(\rho_{AB},I_4/4)\le3/4$ to obtain the bound.
$\square$

**Lemma 3.** A pure three-qubit state $\psi$ with $s_2(\psi_{AB})>0$
is uniquely determined by $\psi_{AB}$ and $\psi_{BC}$, including
against mixed completions.

**Proof.** Any state with the same $BC$ is
$(\Lambda_A\otimes{\rm id}_{BC})(\psi)$ for some qubit channel
$\Lambda$. Indeed purify that state using an extra system $F$;
the two purifications of $BC$ are related by an isometry on the
purifying side $A\to AF$, padding $F$ if needed. Trace $F$ out.
A channel with Bloch action $r\mapsto Mr+t$ transforms $a$ to
$Ma+t$ and $T$ to $MT+tb^{\mathsf T}$, hence $C$ to $MC$.
Preserving $AB$ forces $M$ to fix two orthogonal unit vectors.
For each such $x$, the outputs $t\pm x$ lie in the unit ball,
so $t=0$. The channel fixes the two antipodal pure states and
a nonorthogonal third pure state. In a dilation the first two
basis kets are unchanged times environment kets. Fixing a
superposition with both coefficients nonzero forces these
environment kets to coincide. Hence the channel is the identity.
$\square$

\newpage

## 4. Equivalent optimization problems

**Proof of Theorem 1.** From 1 take any completion to obtain 2.
For 2 choose one witnessing finite test on each edge. Lemma 1
gives a pure state preserving strict positivity on all three.
Nonlocality implies entanglement because separable states give
mixtures of product response laws. Lemmas 2 and 3 now give
uniqueness for every choice of the two edges. This proves 3,
which immediately implies 1. $\square$

For each two-qubit density matrix define
$$
 \nu(\rho)=\sup_{\text{finite menus}}\ \max_{\|c\|_1\le1}
          \big(c\cdot P_\rho-\beta(c)\big).
$$
The norm sums absolute values over the whole array including the
settings. For each fixed pair of menus the inner optimum is
$\min_{Q\in\mathcal L}\|P_\rho-Q\|_\infty$ by linear programming
duality, equivalently by separation of the polytope from an open
sup-norm ball. The value lies in $[0,1]$ and is positive exactly for
nonlocal states after taking the supremum. Each entry of the table
is the probability of an effect, so the gap of a fixed normalized
test, and therefore $\nu$, changes by at most the trace distance.

Put
$$
 \Gamma=\max_{\rho_{ABC}}\min_{ij\in\{AB,BC,AC\}}\nu(\rho_{ij}).
$$
The maximum exists by continuity. We claim
$$
 \begin{aligned}
 \Gamma
 &=\max_{\psi\ {\rm pure}}\min_{ij}\nu(\psi_{ij})\\
 &=\max_{(u,v)\ {\rm compatible}}
 \min\left\{\nu(u),\nu(v),\min_{\rho\in\mathfrak C(u,v)}
                     \nu(\rho_{AC})\right\}.
 \end{aligned}                                               \tag{2}
$$
Every inner completion minimum exists by compactness. For the
first equality, approximate the three separate suprema at a
maximizer by fixed tests, then apply Lemma 1. Continuity and
compactness on pure states give attainment. Every completion
bounds the second line from above by $\Gamma$. If $\Gamma>0$,
a maximizing pure state has all three marginals entangled and
gives a singleton completion set by Lemmas 2 and 3. If $\Gamma=0$
every compatible pair gives zero. Thus both equalities hold even
if a menu supremum itself is not attained.

For four arbitrary Hermitian tests Lemma 1 need not hold: take
the four qubit spin directions of a regular tetrahedron. All four
scores vanish on the maximally mixed state; nonnegative pure
scores would have to vanish since the directions sum to zero,
contradicting their span. This concerns the rank reduction step,
not a Bell counterexample.

\newpage

## 5. Robust completion

**Theorem 2.** Suppose $\psi$ is pure, $s=s_2(\psi_{AB})>0$, and
a state $\rho$ differs from its $AB,BC$ marginals by trace distances
at most $d_1,d_2$, respectively. With $u=\sqrt{2d_2}$,
$$
 D(\rho,\psi)\le u+8\kappa,\qquad \kappa=4(d_1+u)/s .           \tag{3}
$$

**Proof.** By purification alignment [6, §IV] there is an isometry
on $A$ as in Lemma 3 producing, after tracing its extra register,
a state $\rho'=(\Lambda\otimes{\rm id})(\psi)$ at distance at most
$u$ from $\rho$. Indeed the root fidelity of the $BC$ marginals
is at least $1-d_2$, so aligned purifications have trace distance
at most $\sqrt{1-(1-d_2)^2}$. The $AB$ distance from $\rho'$ to
$\psi$ is at most $d_1+u$. Testing against
$(x\cdot\sigma)\otimes(y\cdot\sigma-(b\cdot y)I)$, of norm at
most two for unit $x,y$, gives
$\|(M-I)C\|_{\rm op}\le4(d_1+u)$ because Bob's marginal did
not change. Use left singular directions of $C$ for the first
two axes of a right-handed frame. Then
$\|(M-I)e_i\|\le\kappa$ for $i=1,2$.

Write $D_0=I-(M+M^{\mathsf T})/2$ and $d'_i=(D_0)_{ii}$.
Since $\|t\pm Mx\|\le1$, $\|M\|_{\rm op}\le1$, $D_0\ge0$ and
$|x\cdot t|\le x^{\mathsf T}D_0 x$ for all unit $x$.
Complete positivity gives $d'_3\le d'_1+d'_2$: the normalized
Choi state has expectation $(1-M_{11}-M_{22}+M_{33})/4$ on the
Bell ket obtained by applying Z to the standard maximally entangled
ket. Hence $d'_1,d'_2\le\kappa$, $d'_3\le2\kappa$ and
$\|t\|\le\operatorname{tr}D_0\le4\kappa$.

For $i=1,2$, positivity bounds
$|M_{i3}+M_{3i}|\le2\sqrt{d'_i d'_3}$, so
$|M_{i3}|\le(1+2\sqrt2)\kappa$. Thus
$\|M-I\|_F^2\le[2+4+2(1+2\sqrt2)^2]\kappa^2<36\kappa^2$
for $\kappa>0$. The zero case follows directly. By the Pauli
expansion the normalized Choi difference from the identity channel
has squared Frobenius norm $(\|t\|^2+\|M-I\|_F^2)/4\le13\kappa^2$,
so its half trace norm is at most $\sqrt{13}\kappa$.
Any normalized pure input on a qubit and a reference is obtained
from a maximally entangled ket by a reference-side matrix of
operator norm at most $\sqrt2$ (reshape the coefficients and
multiply by $\sqrt2$). Thus $D(\rho',\psi)\le2\sqrt{13}\kappa$.
Triangle inequality gives (3). $\square$

\newpage

**Consequence for fixed tests.** Take three normalized tests with
common positive gap $\gamma\le1$ on any state. Pass to a pure
state as in Lemma 1. Lemma 2 and the Lipschitz estimate imply
$\gamma\le3s/2$. Let $\delta=\gamma^4/65536$ and perturb the two
given marginals by at most $\delta$ each, preserving compatibility.
For any completion use (3) with $u\le1.5\sqrt\delta$ and
$\kappa\le15\sqrt\delta/\gamma$. Thus
$$
 D(\rho,\psi)\le122\sqrt\delta/\gamma<\gamma/2.
$$
All three original tests still have gaps at least $\gamma/2$,
uniformly over all completions. In particular the end test no longer
has to depend on the completion. This also allows a positive
example to be moved to full-rank mixed states by adding sufficiently
little white noise, without assuming the resulting completions are
unique. Dependence on some conditioning parameter is essential: the
two GHZ signs have identical $AB,BC$ and are orthogonal; $s_2=0$
there.

## 6. A finite additive hierarchy with no setting assumption

Fix integer $m\ge16$. Make a universal menu $\mathcal M_m$: for
each $r=1,2,3,4$ include every $r$-outcome qubit POVM whose
matrix entries have real and imaginary parts in $m^{-1}\mathbb Z$
(i.e. integer multiples of $1/m$). There are at most
$4(2m+1)^{12}$ settings, since the first $r-1$ Hermitian effects
determine the last. Allow the number of outcomes to depend on the
setting. Let $\mathcal S_m$ consist of the pure states $zz^*/\|z\|^2$
where $z\ne0$ has eight complex entries with each real and imaginary
part in $\{-1,-1+1/m,\ldots,1\}$. This is a rational density matrix
even if the normalized ket requires a square root.

For any $\rho$, write $\nu_m(\rho)$ for the sup-norm distance to
the local polytope using $\mathcal M_m$ on both sides. Define
$$
 L_m=\max_{\psi\in\mathcal S_m}\min_{ij}\nu_m(\psi_{ij}).
$$
All probabilities used here are rational. Each distance is an LP
over deterministic strategies, so $L_m$ can be computed by finite
rational operations.

**Theorem 3.** For all $m\ge16$,
$$
 L_m\le\Gamma\le L_m+44/m .                                  \tag{4}
$$
The count above is a worst-case guarantee, not a practical
recommendation. No monotonicity of $L_m$ is needed.

\newpage

**Proof.** Fix a state, arbitrary finite menus and normalized
coefficients. Optimize one setting at a time without decreasing
the quantum score. A linear maximum is attained at an extreme
POVM, which has at most four nonzero effects. Indeed five nonzero
qubit effects are real-linearly dependent, and rescaling them by
$1\pm\epsilon a_j$ along a dependence preserves completeness and
positivity for small enough $\epsilon>0$, contradicting extremality.
Delete zero outcomes, restricting the coefficient array. This does
not increase its norm or the classical maximum. It is important
not to grant new deterministic options by padding with extra
outcomes.

For a remaining $r$-outcome setting, first mix in the uniform
POVM with weight $16/m$. This shifts each effect by at most
$16/m$ in operator norm and ensures a least eigenvalue at least
$4/m$. Round the four real parameters of each of the first
$r-1$ Hermitian effects to the nearest grid point. Each rounding
error has operator norm at most $(1+\sqrt2)/(2m)$ by row sums.
Set the last effect by subtraction: its rounding error is less
than $4/m$. All effects remain positive and sum to identity;
each differs from the original by at most $20/m$. Hence every
joint probability changes by at most $40/m$, by telescoping the
two factors. The normalized score changes by at most $40/m$.
If rounded settings coincide, aggregate their coefficients.
Any deterministic assignment on the universal menu pulls back to
one on the restricted list, so its classical maximum cannot increase
and the new coefficient norm is at most one. Thus
$\nu(\rho)\le\nu_m(\rho)+40/m$ for every two-qubit state.

Take a pure maximizer in (2). Round the sixteen real coordinates
of its unit ket to the nearest grid points. This incurs Euclidean
error at most $2/m$; renormalization increases that bound to $4/m$.
The pure-state trace distance is at most the Euclidean distance,
and taking any marginal cannot increase it. Using the Lipschitz
bound on each edge gives the upper inequality in (4); the lower is
by restriction. $\square$

Consequently the three-qubit question has a positive answer iff
$L_m>0$ for some $m$. For a requested margin threshold $\gamma>0$,
$m>44/\gamma$ suffices to detect positivity if $\Gamma\ge\gamma$.
A positive rational witness gives a certificate by (2) and the
dual LP. A zero at any one finite resolution does not prove a
negative answer.

\newpage

## 7. A two-qubit locality criterion including $I_{3322}$

**Proposition.** If the uncentered two-qubit correlation matrix
satisfies $\|T\|_F^2\le1$, all tables with at most three binary
settings per side are Bell-local.

The facet enumeration of Pitowsky and Svozil [7], classified in
[8, Eq. (19) and surrounding discussion], consists of 36 positivity
facets, 72 CHSH and 576 $I_{3322}$ facets, including relabelings.
We prove the proposition for all orientations. Binary qubit effects
are convex combinations of projections (diagonalize and randomize
the eigenvalue decisions), so it suffices to test projections.
A deterministic setting can be omitted and later reinstated locally.
With at most two binary settings on one side, and any finite number
of binary settings on the other, positivity and CHSH suffice
[8, discussion before Eq. (19)]. This follows also by gluing: each opposite setting allows
an interval of joint probabilities for the two counterfactual plus
outcomes on the first side. Any two intervals intersect by the
two-by-two criterion, hence all intersect. Use this common joint
law and independently draw each opposite response conditional
on that pair. The interval is a projection of a compact convex set;
each individual set is nonempty by conditioning on the one opposite
outcome. Deterministic settings in the two-by-two case are immediate.

For rank-one tests the two Bob directions in CHSH have orthogonal
sum and difference of lengths $2c,2s$, $c^2+s^2=1$. Optimizing
Alice's directions gives at most
$2(c\|Tz\|+s\|Tx\|)\le2\|T\|_F$ with $z,x$ orthonormal.
This leaves the six rank-one settings of $I_{3322}$.

Use event probabilities for plus outcomes, with local bound zero:
$$
 I_{3322}=\sum_{ij} Q_{ij} P_{ij}-P^A_1-2P^B_1-P^B_2,\qquad
 Q=\begin{pmatrix}1&1&1\\1&1&-1\\1&-1&0\end{pmatrix}.
$$
Write the first two Bloch directions as $c z_A\pm s x_A$
and $d z_B\pm t x_B$, respectively, with $c,s,d,t\ge0$,
$c^2+s^2=d^2+t^2=1$, and each local $z,x$ pair orthonormal.
Choose any compatible perpendicular axis in a zero-coefficient
case. Use arbitrary unit vectors $u,v$ for the two third directions.
Write $r=z_A^{\mathsf T}Tz_B$, $a_z=a\cdot z_A$, $b_z=b\cdot z_B$.
Substitution of the joint Born probabilities yields
$$
 2(I_{3322}+1)
 = c a_z-d b_z+2cd r+s x_A^{\mathsf T}Tv+t u^{\mathsf T}Tx_B.                                               \tag{5}
$$
In particular the third settings have not been confined to the
first two settings' planes.

\newpage

**Proof of the remaining inequality.** Let the part of $T$ between
the two transverse planes have signed singular values $m,l$, with
$m\ge |l|$. Choose right-handed frames about $z_A,z_B$ to diagonalize
that two-by-two block to $(m,l)$ using proper rotations (put a
possible reflection sign into $l$). This need not preserve $x_A,x_B$
as coordinate axes, and we will not assume it does. Put
$$
 X=m+l,\quad Y=m-l,\quad D=1-r^2.
$$
In the new frames the principal minors on $01,10$ and on $00,11$
have off-diagonal entries $X/4$ and $Y/4$ respectively. Hence
$$
 |a_z-b_z|\le U=\sqrt{(1-r)^2-X^2},\qquad
 |a_z+b_z|\le V=\sqrt{(1+r)^2-Y^2}.                           \tag{6}
$$
Both are real. Next,
$$
 \|T^{\mathsf T}x_A\|^2+\|T x_B\|^2
 \le 2m^2+(\|T\|_F^2-r^2-m^2-l^2)\le D+XY.                 \tag{7}
$$
Indeed the two transverse contributions are each bounded by $m^2$,
and the two longitudinal ones use disjoint blocks.
With $h=(c+d)/2$ and $k=|c-d|/2$, (5)–(7) imply
$$
 2(I_{3322}+1)\le2cd r+hU+kV+\sqrt{(2-c^2-d^2)(D+XY)}.
$$

Suppose $|r|<1$. Apply Cauchy--Schwarz to the last three terms,
pairing the vectors
$$
 \left(h(1-r),k(1+r),\sqrt{(2-c^2-d^2)D/2}\right),\quad
 \left(\frac{U}{1-r},\frac{V}{1+r},\sqrt{2(D+XY)/D}\right).
$$
Their squared norms are respectively
$$
 (1-cdr)^2-(1-c^2)(1-d^2)r^2,\qquad
 4-\left(\frac{X}{1-r}-\frac{Y}{1+r}\right)^2 .
$$
Thus their dot product is at most $2(1-cdr)$ and $I_{3322}\le0$.
At $r=\pm1$ mix the state with the maximally mixed state, which
reduces $\|T\|_F$, and pass to the limit with all settings fixed.
All input and output relabelings and the party swap are covered by
the same argument. This proves the proposition. $\square$

\newpage

## 8. Consequences for three qubits

**Theorem 4.** Every three-qubit state has at least one marginal
local in the entire three-setting binary scenario, even when all
three experiments are unrelated. Therefore a positive witness to
[1] requires on at least one edge a nonbinary outcome menu or
at least **four settings on one side and three on the other**
for binary outcomes.

**Proof.** For a pure three-qubit state, equality of the purities
of $AB$ and $C$ reads
$$
 \frac{1+\|a\|^2+\|b\|^2+\|T_{AB}\|_F^2}{4}
 =\frac{1+\|c\|^2}{2},
$$
where $a,b,c$ now denote the three local Bloch vectors. Summing
cyclically gives $\sum_{ij}\|T_{ij}\|_F^2=3$ over the three edges.
For mixed states it is at most three by convexity. Apply §7 on
a minimizing edge. The binary settings conclusion also uses the
two-by-arbitrary gluing argument there. $\square$

**A rational sharpness check for the number of violating edges.**
Two edges can violate simultaneously as in [8, Eq. (31)]. For
a rational certificate in this family take
$$
 |\psi\rangle=(8|000\rangle+3|011\rangle+3|110\rangle)/\sqrt{82},
 \quad
 (c,s)=(35,12)/37,\qquad (d,t)=(4,3)/5.
$$
On $AB$ and $CB$ use the setting convention in (5), with standard
axes and both third directions along X. The Bloch Z components are
$64/82,46/82$, and $T_{zz}=64/82$, $T_{xx}=48/82$ on each edge.
Equation (5) gives $I_{3322}=9/1517>0$ on each. The end pair is
$$
 \rho_{AC}=\tfrac{9}{41}|\Psi^+\rangle\langle\Psi^+|
             +\tfrac{32}{41}|00\rangle\langle00|,
 \qquad |\Psi^+\rangle=(|01\rangle+|10\rangle)/\sqrt2 .
$$
It is the two-qubit marginal of the nine-qubit permutation-invariant
mixture with weight $81/82$ on the uniform single-excitation state
$|W_9\rangle$ and $1/82$ on $|0^9\rangle$. Hence the end test is
local even with eight settings of arbitrary outcome counts on one
side and any finite menu on the other: measure the eight settings
on distinct replicas, use their simultaneous outcomes as hidden
variable, and give the other party the conditional response law.
Symmetry permits either orientation. This is the extension mechanism
also used in [1]; it does not prove unrestricted end locality.

The finite checks compare (5) against direct Born probabilities,
including complex directions, enumerate the facet orbits, and test
rank reduction, qubit channel bounds and finite menu rounding.
The conclusion about all states in Theorem 4 follows from the
analytic inequalities and the published facet classification, not
from a state search.

\newpage

## 9. Context and limits

There are two distinct quantifier issues. First, a mixed state can
give high scores on three unrelated tests without its own adjacent
marginals forcing the third one. The support perturbation finds
a **different** state, now with unique completion. Second, an
unrestricted transitive pair in [1] can in principle use a different
end test for each completion. Theorem 1 takes just one completion
and its end test, constructs another pair, and works with that
single test thereafter. Neither step identifies state-level
transitivity with the transitivity of nonsignalling probability
tables. The experiments here never constrain Bob to simultaneous
compatible measurements on the two edges.

The three-setting obstruction allows the violating tests to differ,
including swapping which side carries which marginal coefficients.
The Frobenius condition is sufficient for locality in that scenario;
we do not assume its converse, or that it gives an all-POVM hidden
variable model. In particular the finite hierarchy and the fixed
three-setting theorem must not be combined by treating a grid of
many POVMs as just three settings.

## Sources

1. Q. Qian, [Physics Commons PC-90321 and calibration program](https://github.com/OpenRSI-Foundation/physics-commons/issues/3036).
2. K.-S. Chen, G. N. M. Tabia, C.-Y. Hsieh, Y.-C. Yin and Y.-C. Liang, [Nonlocality of quantum states can be transitive](https://arxiv.org/abs/2412.10505), Definition 3 and §V.2.
3. J. Chen et al., [Uniqueness of quantum states compatible with given measurement results](https://arxiv.org/abs/1212.3503), Theorem 3.
4. M.-E. Liu et al., [Large parts are generically entangled across all cuts](https://arxiv.org/abs/2505.20420), Lemma 3.
5. M. Horodecki, P. Horodecki and R. Horodecki, [Separability of mixed states: necessary and sufficient conditions](https://arxiv.org/abs/quant-ph/9605038), Theorem 3.
6. A. Abeyesinghe, I. Devetak, P. Hayden and A. Winter, [The mother of all protocols: Restructuring quantum information's family tree](https://arxiv.org/abs/quant-ph/0606225), §IV, purification alignment.
7. I. Pitowsky and K. Svozil, [New optimal tests of quantum nonlocality](https://arxiv.org/abs/quant-ph/0011060), the 15-dimensional correlation polytope.
8. D. Collins and N. Gisin, [A relevant two qubit Bell inequality inequivalent to the CHSH inequality](https://arxiv.org/abs/quant-ph/0306129), Eqs. (19) and (31).
