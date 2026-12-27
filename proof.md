# 1. Does a main bend have a universal shape?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal contributions / Newly posed problem / 27 December 2026

In a storage ring, a small reverse bend can counteract dispersion in the main magnet. How much does economical use of reverse bending determine the main field?

Use the ideal, symmetric half-cell model of §2. Reach the uniform theoretical minimum emittance benchmark or better, with full horizontal phase advance below $\pi$. Minimize the total reverse angle for peak curvature at most $R$ times the signed mean. Denote the infimum by $a_R$, measuring angles in units of the net half-bend angle.

Plot the positive curvature as a fraction of the cap against **fraction of positive angle already accumulated**. This gives a function $f_R$ on $(0,1)$ even if the magnet changes sign many times.

**Question.** Is there one continuous $f_*$ on $[0,1]$ and one $0<t_*<1$ with
$$
 f_*=1\quad(0\le t\le t_*),\qquad
 f_*>0\ \text{and strictly decreasing on }[t_*,1],
$$
such that for **every** sequence of feasible designs with $R\to\infty$ and reverse angle $a_R+o(R^{-1})$,
$$
 \|f_R-f_*\|_{L^2(0,1)}\longrightarrow0\ ?
$$

We reduce this to a uniqueness and shape question for a compact collection of minimizers. Numerically we find a transition near $0.704896$. The question asks for universality, not an exact decimal transition point. Only the positive field is compared in this topology: requiring pointwise convergence in physical distance would detect irrelevant changes on vanishingly small intervals.

\newpage

# 2. The precise model

Take $R\ge1$. In units of half-length let $0\le s\le1$. Use measurable signed curvature $k$ with $|k|\le R$ and $\int_0^1 k=1$. Put $k_\pm=\max(\pm k,0)$ and
$$
 \alpha=\int_0^1 k_-,\quad p=1+\alpha,\quad
 T(s)=\int_0^s k(r)\,dr,\quad W(s)=\int_s^1 r k(r)\,dr.
$$
Choose central beta $b_0$ in half-length units and $c=\cot\phi$ with $b_0>c>0$. The model emittance relative to the theoretical minimum for a uniform bend is
$$
 F=\frac1{\lambda}\frac{\int_0^1 |k|^3
   [b_0 T^2+(W+b_0 c)^2/b_0]\,ds}{\int_0^1 k^2\,ds},
 \qquad \lambda=\frac2{3\sqrt{15}} .
$$
Feasible means $F\le1$ in this class, and $a_R=\inf\alpha$ over feasible choices, using $+\infty$ for an empty set. With
$$
 s(t)=\inf\left\{s:\int_0^s k_+\ge pt\right\},
 \qquad f_R(t)=k_+(s(t))/R
$$
use a Borel representative. The inverse pushes $p\,dt$ to $k_+ds$, so changes on null sets do not affect the plot in §1.

This is a radiation-integral model, not tracking of a complete ring. There is no prescribed phase margin, fringe model, bound on derivatives, minimum segment length or constraint on the number of changes of sign. The admissible scalar optics parameters are exactly those above.

\newpage

# 3. Origin and results for review

We use Riemann and Streun [1], especially Eqs. (1), (16)–(17), (21)–(27) and Appendix A. Drift optics in the magnet give the dispersion slope $T$ and the lever integral $\int_0^s r k(r)\,dr$. Subtract this integral from the central dispersion $W(0)+b_0\cot\phi$ to obtain $W(s)+b_0 c$. This gives §2 after the common cube of the half angle cancels. The drift phase restriction and $2\phi<\pi$ give $b_0>c>0$.

For example at $k=1,c=0$ (a boundary value) the unnormalized ratio is $b_0/3+2/(15b_0)$. Optimizing gives $F^2=6$. With unrestricted central dispersion, $1/6$ instead of $1/2$ minimizes the squared lever integral and gives the uniform TME reference $F=1$ at $b_0=1/\sqrt{15}$.

Our claims for review are:

* With no reverse field, $F>2$ for all shapes, supporting the numerical observation in [1, §IV C]. Sections 21–24 give a separate integer certificate.
* For arbitrary signed fields,
$$
 a_R=\frac{d_*}{R}+\frac{C_*}{R^2}+o(R^{-2}).
$$
We give variational formulas for both coefficients. In particular $0.130<d_*<0.24920$. The leading coefficient is attained in a limiting problem.
* All leading optimal sequences select its minimizers subsequentially, and every such minimizer occurs. The second coefficient accounts for radiation even from the small reverse turn. It is not necessary to assume uniqueness to obtain this expansion.

\newpage

# 4. Scaling and angle coordinates

Set $x=Rs$, $h(x)=k(x/R)/R$, $\beta=Rb_0$. In these coordinates $|h|\le1$, $\int_0^R h=1$ and $\beta>Rc>0$. Use
$$
 T=\int_0^x h,\quad W=\int_x^R y h(y)\,dy,\quad
 D_h=\int h^2,\quad A_h=\int |h|^3 T^2,\quad
 B_h=\int |h|^3(W+\beta c)^2.
$$
The scaled $W$ is $R$ times its original value. Substitution gives the test
$$
 J_h=\beta A_h+B_h/\beta-\lambda D_h\le0.                 \tag{1}
$$

Let $x(t)=Rs(t)$, $f=f_R$. Define the positive lever and total reverse moment by
$$
 V(t)=\int_t^1 x(r)/p\,dr,\qquad m=\int_0^R xh_-(x)\,dx .
$$
At positive angle $t$ the two signed quantities in (1) are
$$
 pt-N(t),\qquad p^2 V(t)-m+L(t)+\beta c,                \tag{2}
$$
where $N,L$ integrate respectively $h_-$ and $xh_-$ up to $x(t)$. Positive contributions to the three integrals use weights $p f\,dt$ for $D_h$ and $p f^2\,dt$ for the two squares.

The function $x(t)/p$ is the cumulative integral of $1/f$ plus a nonnegative nondecreasing function up to null sets. Indeed between any two angle levels the length of the set with $h>0$ is $p\int dt/f$, by change of measure. The other lengths, including an initial gap, contribute only nonnegative increments.

\newpage

# 5. The limiting optimization

Write $K(t,r)=1-\max(t,r)$ and $K g(t)=\int_0^1 K(t,r)g(r)\,dr$. Allow measurable $0<f\le1$ a.e. and a finite nonnegative measure $\nu$ on $[0,1]$ such that
$$
 d\nu(r)\ge(1-r)\,dr/f(r),\quad
 V(t)=\int\frac{K(t,r)}{1-r}\,d\nu(r),\qquad t<1 .
$$
Use integrand one at $r=1$, put $M=\nu([0,1])$, and ignore the single endpoint $t=1$. Section 4 gives this representation: weight the increments of $x/p$ by $1-r$, including an initial jump. Integrating the cumulative function in $t$ gives the kernel by Fubini. The extra measure also permits concentrations in limits.

Use the notation
$$
 D=\int f,\quad Q=\int f^2,\quad A=\int t^2 f^2,\quad
 B(d)=\int f^2(V-d)^2
$$
with integrals from zero to one. Define $d_*$ as the least $d\in[0,1/4]$ for which there exist such $f,\nu$ and $b>0$ satisfying
$$
 J(f,\nu,b,d)= bA+B(d)/b-\lambda D\le0.                  \tag{3}
$$
Equivalently $135 A B(d)\le D^2$ after optimizing $b$; positivity follows below.

There is strict feasibility at $d=0.24920$: use the 80 equal intervals in **check.py**, first 56 values one, remaining values the integer list TAIL divided by $10^6$, and $V=K(1/f)$. The exact test gives
$$
 \lfloor10^6\cdot135 A B(d)/D^2\rfloor=999877 .
$$
Continuity permits a smaller $d$.

\newpage

# 6. No loss of scale

The following estimates apply to every feasible core in (3). First,
$$
 V\ge (1-t)M,\quad V\ge(1-t^2)/2,\quad MD\ge4/9 .
$$
Use $K(t,r)\ge(1-t)(1-r)$, $1/f\ge1$, and Cauchy–Schwarz on $\int\sqrt{1-r}\,dr$. Also
$$
 \sqrt{B(d)}\ge\int f(V-d)\ge1/3-dD\ge1/12,                \tag{4}
$$
since symmetrizing $\iint K(t,r) f(t)/f(r)$ gives at least $\iint K=1/3$.

Write $Y=\int(1-t)^2 f^2$. For all $a>0$, Cauchy–Schwarz with weight $a t^2+(1-t)^2/a$ gives $D^2\le(\pi/2)(a A+Y/a)$: the reciprocal integrates to $\pi/2$ by $t/(1-t)$. Therefore $D^2\le\pi\sqrt{AY}$. With $M\sqrt Y\le\sqrt{B(d)}+d\sqrt D$ we obtain
$$
 \frac4{9\pi}\le\frac{MD}{\pi}
 \le\frac1{\sqrt{135}}\left(1+\frac{d\sqrt D}{1/3-dD}\right).
$$
This implies
$$
 d\ge (1-9\pi/(4\sqrt{135}))/3>0.130.
$$
It also bounds $D$ away from zero, since the right side would otherwise approach $1/\sqrt{135}$. Thus $M$ is bounded above. So is $b$, and it is bounded away from zero, by (3)–(4) and $A$ bounded below: at least $D/2$ of the integral of $f$ lies on $[D/2,1]$.

\newpage

# 7. Existence and a strict variation

Take a minimizing sequence in §5. Extract subsequences with $f$ weakly convergent in $L^2$, $\nu$ weakly convergent as measures on the closed interval and $b$ converging to a positive limit. The constraint on $\nu$ survives by weak lower semicontinuity of $\int\psi(t)(1-t)/f(t)$ for every continuous $\psi\ge0$. This follows by convexity and norm lower semicontinuity (use Fatou with reciprocal infinity at zero where weighted). In particular $f>0$ a.e. and $f\le1$. The kernels defining $V(t)$ are continuous in $r$ for fixed $t<1$, and $V$ is uniformly bounded. Thus the fields converge strongly in every finite $L^q$. The integrated squares in (3) are lower semicontinuous by weak convergence of the products; $0\le f\le1$ ensures the needed bounds. This proves attainment.

At $d_*$ every feasible core has $J=0$, or $d$ could be decreased. Necessarily $b=\sqrt{B(d_*)/A}$. Moreover, putting $z=V-d$ for any feasible $d$,
$$
 \int f^2 z\ \ge\ Q/4-A/2>0.                            \tag{5}
$$
For if $A\ge Q/2$, (3) implies $\sqrt B\le\sqrt{2/135}$ by $D\le\sqrt Q$. Then (4) gives $D\ge4(1/3-\sqrt{2/135})>0.846$. This would imply $A\ge D^2/2>1/3$, impossible.

In particular the derivative of (3) with respect to $d$ is strictly negative at every minimizer. This rules out a tangential contact with the threshold, without presupposing any shape of the field.

\newpage

# 8. No missing drift in an optimal core

The extra measure of §5 vanishes at a minimizer. Otherwise its contribution $w$ to $V$ is nonnegative and nonincreasing, positive on $[0,1)$. Since $z$ is nonincreasing, (5) gives $\int f^2 z w>0$ by the integral Chebyshev inequality with probability weight $f^2/Q$ (expand a double integral of paired differences). Removing a small fraction of this extra measure decreases $J$, impossible at $d_*$. Thus
$$
 z=K(1/f)-d_*,\qquad P=K(f^2 z).
$$
For $t<1$, $P(t)>0$ by the same paired-difference argument with weight function $K(t,\cdot)$. In fact $P$ decreases strictly for $t>0$, since the prefix integrals of $f^2z$ are positive.

Set $L=b t^2+z^2/b$. The first variation of $J$ in $f$ at fixed $b,d_*$ has density
$$
 2Lf-\lambda-2P/(b f^2).                                \tag{6}
$$
To justify it, use bounded variations supported where $f$ is bounded below. Differentiate the reciprocal there, apply Fubini to the kernel and then exhaust $\{0<f<1\}$ by sets away from both endpoints. Minimality gives zero on the latter set and nonpositive density on $\{f=1\}$ using downward variations.

Here $L$ is bounded above, so (6) already bounds $f$ away from zero. The inverse is now integrable even without the factor $1-t$. The functions $z,P$ extend continuously to $1$ with values $-d_*,0$ respectively. At zero $z(0)\ge1/4$, so $L$ has positive minimum.

\newpage

# 9. The stationary system

The expression in (6) is strictly increasing in its positive scalar field argument when $L,P$ are held fixed. Thus $f$ equals the lesser of one and the unique positive root, also at the endpoints by continuous extension. In particular every optimizer has a positive continuous representative. The equations become
$$
 \begin{array}{ll}
 z''=-1/f,& z'(0)=0,\quad z(1)=-d_*,\\
 P''=-f^2 z,& P'(0)=0,\quad P(1)=0,
 \end{array}                                             \tag{7}
$$
together with (6), $b^2 A=B$ and $J=0$. At the right endpoint,
$$
 f(1)=\frac{\lambda}{2(b+d_*^2/b)}<1
$$
by the lower bound on $d_*$. There is slack in the cap near the end. Conversely $\max f=1$: if it were strictly less, multiply $f$ by a constant $l>1$ close to one, divide $b,d_*,V$ by $l$ and observe that $J$ is multiplied by $l$. This contradicts minimality of $d_*$.

Let $\mathcal M$ denote the global minimizing pairs $(f,b)$ at $d_*$. They form a compact set in $L^2\times\mathbb R$. Indeed the extraction in §7 yields another minimizer. Equality in the limit forces convergence of the two squared norms in (3), hence strong convergence of $tf$; discard an arbitrarily short initial interval using the cap to get strong convergence of $f$. The corresponding measures converge along the subsequence to $(1-t)dt/f(t)$, with no atom at either end.

The equations force contact with the cap somewhere. We have not derived the number or placement of the contact intervals or uniqueness of the minimizing pair.

\newpage

# 10. Signed designs: avoiding dilution

Consider feasible designs along $R\to\infty$ with $R\alpha\le1/4$, so $m\le1/4$. Use $f,\nu,V$ of §4. Write $D_+=pD$ for the positive contribution to $D_h$, and $A,Y$ as in §§5–6. By (2) and the triangle inequality,
$$
 \begin{aligned}
 p^{3/2}\sqrt A&\le\sqrt{A_h}+\alpha\sqrt{D_+},\\
 p^{5/2}M\sqrt Y&\le\sqrt{B_h}+m\sqrt{D_+},\\
 \sqrt{B_h}&\ge \sqrt p\,(p^2/3-mD)\ge1/12 .
 \end{aligned}                                             \tag{8}
$$
For the second line use $p^2V\le|W+\beta c|+m$ on the positive field. For the third integrate $f$ times (2) and apply the kernel symmetrization.

Two estimates with the full physical length are needed:
$$
 D_+\ge p^2/R,\quad D_h\le D_++\alpha\le(5/4)D_+,
 \qquad \sqrt{A_h}\ge c_0/R
$$
for some $c_0>0$ and large $R$. The first follows by Cauchy–Schwarz. For the last, on $t\in[1/2,1]$ one has $pt-N(t)\ge1/4$ eventually. The corresponding positive set has total angle $p/2$ on length at most $R$, so the integral of $h_+^3$ there is at least $(p/2)^3/R^2$ by Hölder.

These last estimates matter when the signed design uses a very long weak part. The reverse contribution to the denominator need not be negligible relative to a vanishing $D_+$ just because its angle tends to zero.

\newpage

# 11. Extraction of a limiting core

We claim $D$ stays bounded below. If $D\to0$ on a subsequence then $\sqrt{A_h B_h}\le D_h/\sqrt{135}$ by (1). Thus (8) and §10 give
$$
 \sqrt{A_h}=O(D),\qquad \sqrt{B_h}=O(RD).
$$
Multiplying the first two lines of (8) now gives
$$
 p^4 M D^2/\pi\le \sqrt{A_h B_h}+O(D^{3/2})
 \le (5/4)pD/\sqrt{135}+O(D^{3/2}).
$$
Here $\alpha R\le1/4$ and $1/R=O(D)$. Divide by $D$ and use $MD\ge4/9$: this contradicts $4/(9\pi)>(5/4)/\sqrt{135}$.

Since $D$ is bounded below so are $A,Y$ (discard short intervals at the appropriate end). By (8) both signed squared integrals are bounded below, and (1) now bounds them above and keeps $\beta$ bounded and bounded away from zero. Hence $M$ is bounded.

Extract as in §7 with $\beta/p\to b$ and $m\to d$. The terms $N,\beta c$ in (2) vanish uniformly. The prefix moment $L$ tends to zero in $L^2(dt)$: it is bounded by $m$ and
$$
 \int_0^1 L(t)\,dt\le\alpha\int_0^1 x(t)\,dt=\alpha p M .
$$
Drop the negative field's nonnegative numerator terms and use its denominator contribution at most $\alpha$. Passing to the limit in (1) by lower semicontinuity gives (3). Thus $d\ge d_*$ and $\liminf R\alpha\ge d_*$.

\newpage

# 12. Recovery and equivalence

Fix any $(f,b)\in\mathcal M$. Choose $d>d_*$ sufficiently close for (3) to be strict with these same $f,b$ by (5). Take
$$
 \alpha=d/R,\quad \beta=pb,\quad c=R^{-3}.
$$
Lay out the positive part first, starting at zero, by
$$
 x(t)=p\int_0^t dr/f(r),\qquad h(x(t))=f(t).
$$
This takes bounded length. Put a constant reverse field $-1/2$ on the last $2\alpha$ units and zero in the gap. Then $m\to d$, the reverse contribution to (1) vanishes because both signed quantities are bounded there, and $\beta>Rc$ eventually. The positive part converges in cost to the strict test, so these are feasible. Taking $d\downarrow d_*$ slowly proves $R a_R\to d_*$ by §11 and realizes each optimal plot at leading order. The restriction $R\alpha\le1/4$ in that section suffices since $d_*<1/4$.

Conversely if $R\alpha\to d_*$, every extraction in §11 has $m\to d_*$ and yields a minimizing pair. Equality is necessary throughout the lower semicontinuity step. As in §9 this gives strong $L^2$ convergence of $f_R$ along the subsequence and the measures converge without extra mass. In particular if the limit is unique, the whole sequence converges.

Thus the question in §1 is equivalent to $\mathcal M$ consisting of one pair whose representative has the specified shape. At fixed $f$, $b$ is already determined. Failure of either assertion would be a negative answer. A single stationary solution of (7) need not be globally minimizing.

\newpage

# 13. The cost of the reverse part itself

We give a refinement that does not need an answer to §1. On $\mathcal M$ write
$$
 G=\frac2b\int f^2 z>0,\qquad
 E(b)=-\frac{\lambda^2}{4d_*}\arctan(d_*/b).
$$
Then our second coefficient is
$$
 C_*=\min_{\mathcal M}\left[
 2d_*^2+\frac{d_*}{G}(3\lambda D+E(b))
 \right].                                                   \tag{9}
$$
The minimum exists by §§7–9: along any convergent extraction $V$ converges in $L^2$ and $G$ stays positive.

Here is the physical origin of $E(b)$. On the reverse part, measure location by $r$, the fraction of reverse angle already accumulated. At leading optimality almost all reverse angle lies near the far end in relative distance. There $T$ is approximately one while the remaining reverse moment is approximately $d_*(1-r)$. At field magnitude $a$ the contribution to (1) **per reverse angle** in this limit is
$$
 [b+d_*^2(1-r)^2/b]\,a^2-\lambda a .
$$
Minimize on $[0,1]$. Its minimizer
$$
 a(r)=\frac{\lambda}{2[b+d_*^2(1-r)^2/b]}
$$
lies strictly inside, since $b=\sqrt{B/A}\ge\sqrt3/12>\lambda/2$ by (4). The integral of the minimum is $E(b)$. The remaining sections justify treating the reverse part this way even for rapidly alternating designs.

\newpage

# 14. Ordering errors at leading optimality

Along a subsequence with $R\alpha\to d_*$, take the convergence in §12. For a random reverse location $y$ with probability $h_-(y)\,dy/\alpha$,
$$
 \mathbb E(1-y/R)=1-m/(R\alpha)\longrightarrow0 .
$$
In particular $y\to\infty$ in probability. For positive angle, the functions $x(t)$ have uniformly integrable tails. Indeed, by the increment representation of §5,
$$
 \int_a^1 x(t)\,dt/p
 =\int\frac{K(a,r)}{1-r}\,d\nu_R(r)\longrightarrow V_*(a)
$$
for each $a<1$, where $V_*(a)\to0$ as $a\uparrow1$ by absence of an atom at one. On $[0,a]$ the functions are uniformly bounded by monotonicity and their bounded integrals. Consequently the positive mass and positive moment **after** $y$ tend to zero in reverse probability and in mean, using bounded total positive moments.

Fubini now gives the sharper estimates
$$
 \int_0^1 N(t)\,dt=o(\alpha),\qquad
 \int_0^1 L(t)\,dt=o(\alpha).
$$
The first is $\alpha$ times the expected fraction of positive mass after $y$. For the second, multiply that fraction by $y$ before taking expectation and bound by the positive moment after $y$ divided by $p$. Since (2) uses bounded quantities, omitting $N,L$ in the positive contribution to (1) costs $o(\alpha)$.

This explains why the projection onto positive angle still suffices for the first correction. Concentration of reverse angle at large $x$ alone would not have controlled the second error without the positive tail estimate.

\newpage

# 15. Lower bound at the second scale

On the reverse part, $T\to1$ in reverse mean by §14 and $\alpha\to0$. The future reverse moment differs from $R\alpha(1-r)$ by at most $R\alpha-m=o(1)$. Together with §14 for the future positive moment and $\beta c=o(1)$, this proves the reverse cost is at least $\alpha E(b)+o(\alpha)$ by §13. The reverse cumulative coordinate is uniform under reverse probability by lack of atoms. Boundedness makes the mean estimates sufficient for squares.

Use $b_R=\beta/p$ and $e=(m-\beta c)/p^2$. By (2) and §14 the positive part of (1) is
$$
 p^4\left[J(f_R,\nu_R,b_R,e)+\lambda D_R(1-p^{-3})\right]
 +o(\alpha),\qquad D_R=\int f_R.
$$
Here the factor $p^4$ includes one power from angle measure, two from the squared turn and one from beta. In the lever term the square contributes four powers and inverse beta removes one.

At $d_*$ the same $J$ is nonnegative, since strict negativity would allow decreasing $d_*$. As a quadratic function of $e$ it lies above its tangent at $d_*$, whose slope is $-G_R\to-G<0$. Thus feasibility implies
$$
 e-d_*\ge\alpha\frac{3\lambda D+E(b)}{G}+o(\alpha).
$$
Using $R\alpha\ge m=p^2 e+\beta c$ and $R\alpha\to d_*$ yields
$$
 \liminf R(R\alpha-d_*)\ge
 2d_*^2+d_*(3\lambda D+E(b))/G
$$
along this extraction. Take feasible angles within $o(R^{-2})$ of the infima and extract along a lower limit to obtain the lower half of (9).

\newpage

# 16. Recovery at the second scale

Fix a minimizer of (9) and any $C>C_*$. In the construction of §12 set
$$
 \alpha=d_*/R+C/R^2,\qquad \beta=p b,\qquad c=R^{-3}.
$$
Retain the same positive part. Now lay out the negative field at
$$
 y(r)=R-\alpha\int_r^1 \frac{du}{a(u)},\qquad
 h(y(r))=-a(r)
$$
with $a$ from §13. This occupies length $O(\alpha)$, ending at $R$; separate it from the positive part by zero field. It has angle $\alpha$ in magnitude and $m=R\alpha+O(\alpha^2)$. Thus the effective shift on the positive part is
$$
 e=d_*+(C-2d_*^2)/R+O(R^{-2}).
$$

The reverse contribution now equals $\alpha E(b)+o(\alpha)$ by direct substitution, since the remaining reverse moment converges uniformly to $d_*(1-r)$ and $T\to1$. In §15 the positive formula is exact because both prefix terms vanish. Expanding (3) about the minimizing shift gives
$$
 R J_h\ \longrightarrow\
 -G(C-2d_*^2)+d_*(3\lambda D+E(b))=-G(C-C_*)<0 .
$$
Hence the construction is feasible eventually. Letting $C$ decrease to $C_*$ proves the expansion in §3.

The placement constraint $\beta>Rc$ holds for all sufficiently large $R$. This recovery uses phase advances approaching $\pi$ from below. It gives no such expansion with a fixed positive margin below $\pi$.

\newpage

# 17. A consequence for second-order designs

Suppose $\alpha=a_R+o(R^{-2})$. Along any leading extraction of §12 the pair must minimize (9), since equality holds in the lower bound of §15. Put $a_R^{\rm rev}(r)$ equal to the reverse magnitude $h_-$ at reverse quantile $r$.

The pointwise square completion in §13 gives an additional lower term
$$
 \alpha b\int_0^1 |a_R^{\rm rev}(r)-a(r)|^2\,dr
$$
in the reverse cost of §15, up to the same $o(\alpha)$ errors. These errors are independent of the rate of convergence of the magnitude since it is at most one. The subsequent inequalities preserve this nonnegative term with a factor tending to $1/G$ in the lower bound on $e-d_*$. It must therefore be $o(\alpha)$. Thus the reverse magnitudes converge strongly in reverse angle to §13's profile along the extraction.

Likewise the loss $R\alpha-m$ and the offset $\beta c$ are nonnegative terms discarded at the end of §15. Both must be $o(1/R)$. In particular the mean of the absolute distance $R-y$ under reverse probability tends to zero. This is stronger than concentration on the scale of the whole magnet in §14.

This result fixes the limiting reverse profile **given** a selected $b$ at second order. It does not assert that all leading designs must select this reverse profile. The question in §1 concerns selection of the main field already at the leading scale.

\newpage

# 18. A test for the proposed transition

Define the switching quantity
$$
 S(t)=2(b^2t^2+z^2)-\lambda b-2P.
$$
By (6) the field is saturated exactly where $S\le0$. On an initial saturated interval, putting $z_0=z(0)$,
$$
 \begin{aligned}
 z&=z_0-t^2/2,\qquad
 P=P(0)-z_0t^2/2+t^4/24,\\
 S(t)&=S(0)+(2b^2-z_0)t^2+5t^4/12 .
 \end{aligned}
$$
If $S(0)<0$ the first exit is therefore the unique positive zero of this polynomial. This computation only applies up to the exit.

On a free interval differentiation of (6) gives
$$
 (2bL+4P/f^3) f'=2P'/f^2-2(b^2t^2+z^2)' f .
$$
In particular the field is strictly decreasing in the free region where $z\le0$, because $P'<0$ and $z'<0$ for $t>0$. In fact $S$ increases strictly wherever $z\le0$, so no new saturation can begin there. Since $z(0)>0$ and $z(1)<0$, this gives a terminal decreasing interval.

It remains to control the part where $z>0$ and to establish global selection or find a counterexample to it. One possible proof route is to exclude alternative stationary trajectories with $d$ in the rigorous interval of §§5–6. The scalar equation at each point is unambiguous, but $z,P$ depend on the whole field. Local uniqueness of an initial value problem does not give uniqueness under the two end conditions and integral constraints.

\newpage

# 19. Two numerical routes

**fit.py** searches over independent values of $f$ in equal angle bins, not imposing monotonicity or a plateau. For fixed $d$ it minimizes $3\sqrt{15AB}/D$ in log variables with a numerical lower cutoff $e^{-5}$ on $f$. It uses the cell-averaged kernel on pairs of bins (the diagonal mean is the midpoint kernel minus one sixth of the bin width), with midpoint values of $t$ in $A$. Root finding varies $d$ to put the optimized estimate at one.

**stationary.py** instead solves (7), taking $b$ as an unknown parameter. It integrates two more variables with increments $bt^2f^2-z^2 f^2/b$ and $Lf^2-\lambda f$, requiring both to vanish at both ends. It recovers $d$ from $-z(1)$ and uses bisection on the scalar root in (6), clipped at one. No switching point is prescribed.

$$
\begin{array}{c|ccc}
 \text{method} & d & b & \text{expression in (9)}\\\hline
 120\ \text{bins}&0.24915554&0.37267735&0.29452911\\
 1080\ \text{bins}&0.24914477&0.37270599&0.29449919\\
 3240\ \text{bins}&0.24914463&0.37270620&0.29449877\\
 \text{collocation}&0.24914462&0.37270621&0.29449872
\end{array}
$$

Collocation at two residual tolerances gives a switch near $0.704896$ and an endpoint near $0.159603$. The bin search can miss other minima and the boundary problem can have other branches. The table is diagnostic, not a proof that these are the true coefficients or the optimal field.

\newpage

# 20. Exact finite designs

In **check.py** each constant bin of the core has length $1/80$ in $t$. On it $z''=-1/f$, so use the exact quadratic from its left endpoint to integrate $B$. The starting value uses $\int(1-t)/f-d$, and the last value must be $-d$. The three integrals give the test in §5. The uniform core at $d=0$ gives $135AB/D^2=6$.

For the signed examples use peak factors
$$
 R\in\{50,100,250,1000,5000\},\quad
 R\alpha=0.24920+2/(5R),\quad \beta=0.3727,\quad c=1/R^3 .
$$
Use the same positive levels in §12's construction and a single terminal reverse magnitude $1/5$. These are witnesses, not second-order designs. Direct integration of (1) gives the following floors of $10^6 F^2$ in order:
$$
 985003,\quad991718,\quad996440,\quad998996,\quad999700 .
$$
All are strictly below a million. The integration variable is physical position in scaled units $x$; on each interval the turn is affine and the remaining lever is quadratic. All input decimals are exact.

**audit.py** accumulates the moments backward, using the five equally spaced weights $(7,32,12,32,7)/90$ times interval length, exact through degree four. This independently recovers the same rational ratios for the limit witness and five signed magnets. It checks six insufficient choices and ten invalid inputs, including equality in the forbidden phase constraint.

These tests require no numerical optimizer. They check specific rampless segments in the measurable model, not a technology limit on realizable field transitions.

\newpage

# 21. A barrier without reverse fields

Here we address the numerical observation in [1, §IV C] separately. Let $h\ge0$, so $p=1$. The ratio only increases upon adding the positive offset $\beta c$ in the lever term. Write $g=\beta f$ in positive angle and $U=V/\beta$. By (1)–(2) the ratio multiplied by $\lambda$ at zero offset is
$$
 \frac{\int (t^2+U^2)g^2}{\int g}.
$$
Prove it exceeds $\ell=3443/10000>2\lambda$. Normalize by putting $v=1/U(0)$, $y=g/v$, $z=v U$. Thus $1-t\le z\le1$ and
$$
 z(t)=\int\frac{K(t,r)}{1-r}\,d\omega(r),\qquad
 \omega([0,1])=1,\qquad d\omega\ge(1-r)\,dr/y(r).
$$
We need positivity of
$$
 \int [(v^2t^2+z^2)y^2-\ell v y].                      \tag{10}
$$

Let $E=\int [v^2t^2+(1-t)^2]y^2$. As in §6,
$(v\int y)^2\le\pi v E/2$. Hölder with $\int(1-t)/y\le1$ gives
$$
 E\ge\max\{(3/7)^3,v^2/54\}.
$$
Indeed take the cube of the integral of $[v^2t^2+(1-t)^2]^{1/3}(1-t)^{2/3}$, using $[t(1-t)]^{2/3}\ge4^{1/3}t(1-t)$. With $\pi<22/7$, $E>\ell^2\pi v/2$ for $v\le0.4$ or $v\ge11$. It remains to check the compact range.

\newpage

# 22. Separating the kernel constraint

Use a nonnegative step function $s$ and a scalar $a$ depending on $v$. Set $H=Ks+a(1-t)$. When $H\ge0$,
$$
 \int s z+a = \int \frac{H(r)}{1-r}\,d\omega(r)
 \ \ge\ \int H/y .
$$
The endpoint ratio uses its continuous limit. Thus it suffices to prove
$$
 \int\inf_{\substack{u>0\\1-t\le w\le1}}
 \big[(v^2t^2+w^2)u^2-\ell v u+H(t)/u-s(t)w\big]\,dt>a . \tag{11}
$$
All integrations here are in angle, not distance. In particular idle lengths in the magnet pose no problem: discarding their extra measure is justified by the sign of $H$.

Use $n$ equal bins. On bin $i=0,\ldots,n-1$ replace $t$ in the square by $i/n$, enlarge the range of $w$ to $[1-r,1]$ with $r=(i+1)/n$, and use
$$
 h_i=\min\{H(i/n),H(r)\}
$$
in place of $H$. This is a lower bound since $H''=-s\le0$. Its nonnegativity is checked at every node.

For clarity, the step and scalar data in **barrier.py** are integers in thousandths. The array S gives values at $j/20$, $0\le j\le20$. Linearly interpolate at bin midpoints and round downward in those units to get $s_i$. At each test knot for $v$ use the array P tabulated at V divided by 100 for the abscissas, with the same interpolation and downward rounding rule for $a$. Between test knots interpolate $a$ linearly without rounding.

\newpage

# 23. Why finitely many tests suffice

Use $v$ knots from $0.4$ to 11 with adjacent ratios at most $1.1$. The linear interpolant of $v^2$ is at most $(2.1)^2/(4\cdot1.1)$ times the actual value, by maximizing the chord-to-square ratio. Thus interpolating $0.997 v^2$ gives a lower bound. Use $k$ equal subintervals for $w$ on $[1-r,1]$; the chord error for $w^2$ is at most $r^2/(4k^2)$. The minimum of the two endpoint values defining $h_i$ is concave as a function of the interpolated scalar, so interpolation gives a lower bound for it as well.

At each knot and each $w$ endpoint use
$$
 A=0.997 v^2(i/n)^2+w^2-r^2/(4k^2),\qquad B=\ell v.
$$
Check $A>0$. For every $p_0>0$ the bin expression after these modifications is bounded below, uniformly in $u>0$, by
$$
 2h_i/p_0-\frac{(B+h_i/p_0^2)^2}{4A}-s_i w.              \tag{12}
$$
Use the tangent lower bound for $1/u$ at $p_0$ and minimize the resulting quadratic on the whole real line.

At each $v$ knot take the least (12) over all its $w$ endpoints separately in each bin and average over bins. Require the result to exceed $a$. The interpolation inequalities for each fixed $u$ and arbitrary convex interpolation in $w$ then prove (11); interpolation weights in $v$ are common to all bins. The tangent point may vary independently at every test. No numerical minimization assertion is needed.

\newpage

# 24. Barrier audit

In **barrier.py**, take $n=400$, $k=12$. Starting at 40 in hundredths, multiply by $11/10$ and round down, stopping at 1100 with clipping. There are 38 knots. In bin $i$ the code evaluates (12) using integer denominators
$$
 \begin{array}{c|c}
 A&4\cdot10^7 n^2 k^2\\
 B&10^6\\
 h_i&2000n^2\\
 w&nk
 \end{array}
$$
For $Ks$ the kernel integral at a node uses constant weight on earlier bins and the exact midpoint weight on later bins. Integer bisection proposes $p_0$ in units of $10^{-4}$. The three terms of (12) are separately rounded down in units of $10^{-8}$, also for negative numbers. The least lower margin after subtracting $a$ is 580121 such units, at $v=2.67$. The count is $38\cdot400\cdot13=197600$.

**cross.py** uses $n=300$, $k=10$, 140-bit real balls and knots generated downward from 1100 by multiplying by $10/11$ with upward rounding and clipping at 40. It integrates $(Ks)'=-\int_0^t s$ backward from zero value at 1, using exact linear slope interpolation within bins. A floating Newton step sequence proposes positive tangent points; real-ball evaluation of (12) is decisive. This gives 125400 checks with margin above 0.00489.

Both tests cover (10), proving $F>2$ under the stated assumptions. They share the two interpolation tables, not a mesh or tangent solver. They do not certify the best positive-field threshold, or the optimum in the signed problem.

\newpage

# 25. Sources and boundaries of the question

1. B. Riemann and A. Streun, [Low emittance lattice design from first principles: reverse bending and longitudinal gradient bends](https://arxiv.org/abs/1810.11286v1), [Phys. Rev. Accel. Beams **22**, 021601 (2019)](https://doi.org/10.1103/PhysRevAccelBeams.22.021601). We use the notation and normalization of the preprint, especially §§II–IV and Appendix A. The numerical free-form comparison in §§IV C and IV E and Figs. 6–9 motivates this work. Section V has a different arrangement with a separate reverse bend.
2. T. Zhang and X. Huang, [Numerical optimization of a low emittance lattice cell](https://arxiv.org/abs/1812.07125v1), [Nucl. Instrum. Methods A (2019)](https://doi.org/10.1016/j.nima.2019.01.065). See the sliced optimizations including anti-bending ratios, Table 3.
3. S. Papadopoulou, F. Antoniou and Y. Papaphilippou, [Emittance reduction with variable bending magnet strengths](https://arxiv.org/abs/1806.07318v2), [Phys. Rev. Accel. Beams **22**, 091601 (2019)](https://doi.org/10.1103/PhysRevAccelBeams.22.091601). See the restricted profiles and technical limits.
4. A. Streun and A. Wrulich, [Compact low emittance light sources based on longitudinal gradient bending magnets](https://doi.org/10.1016/j.nima.2014.10.002).

We have not found the selection problem of §1 stated or settled in these sources. The freedom to squeeze a field in distance, a feature already discussed in [1], is one reason to specify the peak and the coordinate used to compare shapes. The large peak limit is inside the ideal radiation-integral model. Neither feasibility in a full storage ring nor validity of drift optics at arbitrary physical fields is inferred.

All accompanying results are submitted for review. See README.md for checks and limitations.
