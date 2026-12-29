// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#let source = cite.with(form: "normal")

#show heading.where(level:1): set par(justify:false)
#show heading.where(level:1): set text(hyphenate:false)
= Strong-stability-preserving, implicit midpoint and implicit–explicit methods <stiff-imex>

Should a short wave survive a long time step? A free oscillation should keep its amplitude. A ripple smoothed out by diffusion should disappear. At a sharp front we may ask instead that the largest height never grow. These three demands lead to different methods, even on two cells.

Let two cells exchange water at unit rate, in dimensionless time. Their heights satisfy $u'_1 = u_2-u_1$ and $u'_2 = u_1-u_2$. The sum stays fixed and the difference $v=u_1-u_2$ obeys $v'=-2v$. After ten time units the exact difference is almost zero. A single implicit midpoint step reverses its sign and leaves more than four fifths of its size. The very property that keeps a free oscillation alive can leave an unwanted ripple in the solution.

#figure(placement:none, {
  let wine = rgb("#8E2A3F")
  let teal = rgb("#007F86")
  let axis = 0.6pt + rgb("#5C6670")
  let mark(j) = {
    let pen = 1.3pt + (navy, wine, teal).at(j)
    if j == 0 { circle(radius:2.4pt, fill:white, stroke:pen) }
    else if j == 1 { square(size:4.5pt, fill:white, stroke:pen) }
    else { rotate(45deg, square(size:4.3pt, fill:white, stroke:pen)) }
  }
  let decay(j, x) = box(width:39mm, height:11mm, {
    place(center+horizon, line(length:32mm, stroke:axis))
    for k in (-1, 0, 1) {
      place(center+horizon, dx:k*16mm, line(angle:90deg, length:3pt, stroke:axis))
      place(center+horizon, dx:k*16mm, dy:3.6mm, text(8pt, str(k).replace("-", "−")))
    }
    place(center+horizon, dx:x*16mm, mark(j))
  })
  let turn(j, x, y) = box(width:39mm, height:27mm, {
    let r = 11mm
    place(center+horizon, circle(radius:r, stroke:axis))
    place(center+horizon, line(length:2*r, stroke:0.5pt+rgb("#C7CDD4")))
    place(center+horizon, line(length:2*r, angle:90deg, stroke:0.5pt+rgb("#C7CDD4")))
    place(center+horizon, line(start:(0pt,0pt), end:(x*r,-y*r), stroke:axis))
    place(center+horizon, dx:x*r, dy:-y*r, mark(j))
  })
  set text(size:9.5pt)
  set par(justify:false)
  grid(columns:(auto,auto,auto,auto), align:(left+horizon,center+horizon,center+horizon,center+horizon),
    column-gutter:2mm, row-gutter:1mm,
    [], [*Exact*], [*Midpoint*], [*IMEX Euler*],
    [Decay\ $z=-20$], decay(0, calc.exp(-20)), decay(1, -9/11), decay(2, 1/21),
    [], $e^(-20)$, $-9\/11$, $1\/21$,
    [Oscillation\ $z=2i$], turn(0, calc.cos(2rad), calc.sin(2rad)), turn(1, 0, 1), turn(2, 1/5, 2/5),
    [], $e^(2i)$, $i$, $(1+2i)\/5$)
}, caption:[One step on $v'=λ v$ from $v=1$, with $z=h λ$. The top row shows the signed difference of the two heights. The lower row shows the end of a rotating wave in the complex plane, with unit amplitude on the circle and positive angles measured anticlockwise from the right. Midpoint keeps the amplitude but lags in phase. Implicit–explicit Euler damps both modes.]) <fig-stiff-modes>

Once a boundary or a varying coefficient couples Fourier modes, we can supply a matrix or the action of an operator. The choice of time step remains. For a front, begin with the forward Euler bound in @ssp-methods. For a Hamiltonian wave, @implicit-midpoint gives a symmetric step that preserves quadratic invariants. When stiff diffusion or linear dispersion acts together with slower advection, @imex-rk and @imex-multistep let us solve only for the linear part.

== How do we take a step when modes are coupled? <matrix-operator-linear>

Write the equation as $u'=F(u,t)=L u+N(u,t)$ with constant $L$. In `SemilinearProblem(rate!, L)` the function `rate!(out, u, t)` writes $N(u,t)$ alone. Both terms have units of the field divided by time. Alongside the product $L u$ the implicit formulas need the solution $y$ of
$ (I-α L)y=b . $ <linear-shift>
The shift $α$ has units of time. A zero shift simply copies $b$. The cost for a nonzero shift depends on how `LinearPart` represents $L$ (@tab-shifted).

For the two cells, add and subtract the rows of @linear-shift. The sum is $y_1+y_2=b_1+b_2$ and the difference is $y_1-y_2=(b_1-b_2)\/(1+2α)$. These two scalar operations replace a matrix factorisation. Taking $α=h$ gives the Euler result in @fig-stiff-modes.

#figure(kind:table, placement:none, {
  set text(size:9.5pt)
  set par(justify:false)
  table(columns:(auto,1fr), align:left, inset:(x:5pt,y:3.5pt),
    table.header([*Representation*], [*Solution of the shifted equation*]),
    [`NoLinear()`], [Copy $b$ for every shift.],
    [`DiagonalLinear(λ)`], [Divide each entry by $1-α λ$ at its mode. Copy fields with no rate.],
    [`PairLinear(a,b,c,d)`], [Invert the shifted two by two block at each mode of the first two fields. They must have the same shape and number type. Copy the remaining fields.],
    [#name("MatrixLinear")], [Use a nonempty square matrix on one field in column-major order. Factor the dense shifted matrix once by LU and reuse the factors while the shift stays the same.],
    [#name("OperatorLinear")], [Supply a product and a shifted solve on the whole state. The two functions can work without forming a matrix.])
}, caption:[Five ways to solve @linear-shift. A constant step and a common diagonal coefficient let all the stages of an implicit–explicit Runge–Kutta step share one factorisation.]) <tab-shifted>

For `OperatorLinear(apply!, solve!)`, let `apply!(out, u)` write $L u$ and `solve!(out, b, α)` write $y$ into `out`, leaving the inputs intact. The optional `growth = (low, high)` gives lower and upper bounds on the real parts of the eigenvalues. Keep $L$ fixed. The built-in solvers raise `DomainError` at a zero divisor, a singular block or a failed LU factorisation. A user-supplied solver must report its own failures.

Implicit midpoint and the implicit–explicit methods use only these two linear operations. The same interface serves `SDC()` and `LaguerreStep()`. The methods of Lawson (@lawson-tables) need the action of the exponential, and exponential time differencing also needs the $φ$ functions. The library evaluates these functions on scalars and pairs of modes. It raises `ArgumentError` for a general matrix or operator with those methods. Specify `method` and a fixed `step` in `evolve!` for the methods of this chapter. None provides an embedded estimate of the time error.

== How far can a sharp front move in one step? <ssp-methods>

In the two cells, forward Euler replaces each height by $1-h$ times itself plus $h$ times its neighbour. For $0 ⩽ h ⩽ 1$ this average cannot raise the maximum or lower the minimum. At $h=1$ it exchanges the heights. On a mesh with a front, the spatial discretisation decides whether such a bound holds and how large a step it allows.

Each strong-stability-preserving method in #name("SSPMethod") applies forward Euler to the _whole_ rate $F$, including $L u$. The argument of Shu and Osher applies to a norm, total variation or any other convex measure of size, as shown by #cite(<Gottlieb2001>, supplement:[Lemma~2.1, p.~92]).

#proposition[Let $J$ be convex and suppose that for every admissible $v$ and every stage time $τ$,
$ J(v+δ F(v,τ)) ⩽ J(v) quad "for" quad 0 ⩽ δ ⩽ h_("FE"). $
Suppose the admissible set is convex and these Euler steps stay in it. Starting at $V_0=u$, form each stage, including the answer $V_s=u^+$, by
$ V_i = sum_(j<i) (α_(i j) V_j + h β_(i j) F(V_j,t+c_j h)), quad sum_(j<i) α_(i j)=1 . $
Let both sets of coefficients be nonnegative, with $β_(i j)=0$ whenever $α_(i j)=0$. Then $J(u^+) ⩽ J(u)$ for
$ 0 ⩽ h ⩽ C h_("FE"), quad C = min_(β_(i j)>0) α_(i j)/β_(i j) . $ <ssp-limit>
] <ssp-convex>

#proof[Discard entries with zero weight. Each remaining term is $α_(i j)$ times a forward Euler step from $V_j$ of length $δ_(i j)=h β_(i j)\/α_(i j)$. This length is zero for a copied state and at most $h_("FE")$ by @ssp-limit otherwise. Suppose every earlier stage is admissible and satisfies $J(V_j) ⩽ J(u)$, which holds at the start. The Euler steps are admissible, and so is their convex combination. By convexity and the Euler bound,
$ J(V_i) ⩽ sum_(j<i) α_(i j) J(V_j+δ_(i j) F(V_j,t+c_j h))
  ⩽ sum_(j<i) α_(i j) J(V_j) ⩽ J(u) . $
Induction reaches the answer. Taking $J(v)=norm(v)$ gives the stated stability property for any norm that forward Euler contracts.]

*Four formulas.* Write $E_c (v)=v+(h\/C) F(v,t+c h)$. The subscript tells when to sample the rate. In particular, the order of the calls need not be the order of their times. The two formulas of #cite(<Shu1988a>, supplement:[Eqs.~(2.15) and (2.18)]) both take $C=1$. The second-order #name("SSPRK22") takes
$ v=E_0 (u), quad u^+ = (u+E_1 (v))/2 . $
The third-order #name("SSPRK33") takes
$ v=E_0 (u), quad w=3/4 u+1/4 E_1 (v), quad u^+=1/3 u+2/3 E_(1\/2) (w) . $
At the two-cell limit $h=1$, the first formula averages the original heights and the result of two swaps. It returns the original heights. The bound survives even when the decay is completely missed.

With one more call, the third-order #name("SSPRK43") of #cite(<Spiteri2002>, supplement:[preprint, Table A.1]) doubles the admissible step. Set $C=2$ and take
$ v=E_(1\/2) (E_0 (u)), quad w=2/3 u+1/3 E_1 (v), quad u^+=E_(1\/2) (w) . $
The third call starts at the end time, the fourth at the midpoint. The mixture that forms $w$ brings the clock back from fraction $3\/2$ to $1\/2$.

For the fourth-order #name("SSPRK104") of #cite(<Ketcheson2008>, supplement:[Eq.~(3.12) and Pseudocode~3, p.~2127]), set $C=6$. Save the result of the first five substeps. The next five substeps reuse the same working state and rate.
$ w_0 &= u, & w_(j+1) &= E_(j\/6) (w_j), & j &= 0, …, 4, \
  q_0 &= 3/5 u + 2/5 w_5, & q_(j+1) &= E_((j+2)\/6) (q_j), & j &= 0, …, 4, \
  u^+ &= 1/25 u + 9/25 w_5 + 3/5 q_5 . & & & & $ <ssp-ten>
The second group starts at fraction $(2\/5)(5\/6)=1\/3$. The weights in each mixture are nonnegative and sum to one, so @ssp-convex applies directly. The last two formulas also appear in #cite(<Ketcheson2009>, supplement:[§6.4, Pseudo-codes 2 and 3]).

*Checking the orders.* Write the stages as $V_i=u+h sum_(j<i) a_(i j) F_j$ with $F_j=F(V_j,t+c_j h)$ and the answer as $u+h sum_j b_j F_j$. Put $A=(a_(i j))$, $c=A bold(1)$ and take powers of vectors entry by entry. The four sets of weights, in order, are
$ (1,1)\/2, quad (1,1,4)\/6, quad (1,1,1,3)\/6, quad (1,…,1)\/10 . $
For example, index the ten calls from zero. In rows zero to four each earlier rate has weight $1\/6$. In rows five to nine each of the first five rates has weight $(2\/5)\/6=1\/15$ and each subsequent earlier rate has weight $1\/6$. Substitution gives the following successive conditions from the expansion in @order-of-a-method.

#figure(kind:table, placement:none, {
  set text(size:9.5pt)
  table(columns:3, align:(center,left,left), inset:(x:6pt,y:4pt),
    table.header([*Order*], [*Additional sums*], [*Formulas that meet them*]),
    $1$, $b^"T" bold(1)=1$, [All four],
    $2$, $b^"T" c=1\/2$, [All four],
    $3$, $b^"T" c^2=1\/3, quad b^"T" A c=1\/6$, [The last three],
    $4$, [$b^"T" c^3=1\/4, quad b^"T" (c ⊙ (A c))=1\/8$\ $b^"T" A c^2=1\/12, quad b^"T" A^2 c=1\/24$], [The ten-stage formula])
}, caption:[Order conditions for the four explicit formulas. The product $⊙$ multiplies corresponding entries. Each row also requires all rows above it.]) <tab-ssp-orders>

The first omitted conditions distinguish the orders. The two-stage formula has $b^"T" c^2=1\/2$. For the three- and four-stage formulas $b^"T" A^2 c$ is zero and $1\/48$, respectively. For ten stages $b^"T" c^4=73\/360$ differs from $1\/5$, the integral of $x^4$ on the unit interval.

== What does implicit midpoint preserve? <implicit-midpoint>

A freely turning mode should keep its length for thousands of periods. The price of preserving it with #name("ImplicitMidpoint") is one equation for the unknown state $m$ at the middle of each step #source(<Hairer2002>, supplement:[Eq.~(I.1.7)]). With $τ=t+h\/2$ solve
$ m = u + h/2 (L m+N(m,τ)), quad u^+ = 2m-u . $ <midpoint-rule>
The two endpoints have average $m$ and difference $h F(m,τ)$. These identities explain the symmetry and the conservation law.

#proposition[For a smooth rate and an exact solve on the branch through $m=u$ at $h=0$, implicit midpoint is symmetric and has order two. It is A-stable. For any real symmetric matrix $S$ such that $v^"T" S F(v,t)=0$ for all states and times, it preserves $Q(v)=v^"T" S v$.] <midpoint-properties>

#proof[Reverse the step from $(u^+,t+h)$ with length $-h$. The time $τ$ stays the same, and $u^+-(h\/2)F(m,τ)=m$. The same stage therefore gives $2m-u^+=u$. Near $h=0$ the derivative of the stage equation with respect to $m$ is close to the identity, so the local solution is unique.

Write $f=F(u,t)$ and take derivatives there. The stage satisfies $m-u=h f\/2+O(h^2)$. Taylor expansion then gives
$ u^+ = u+h F(m,τ) = u+h f+h^2/2 (F_u f + F_t) + O(h^3) . $
The second derivative of the exact solution is $F_u f+F_t$, so the local error is $O(h^3)$. On $v'=λ v$, put $z=h λ$. Solving @midpoint-rule gives
$ R(z) = (1+z/2)/(1-z/2) = 1+z+z^2/2+z^3/4+O(z^4) . $ <midpoint-factor>
The cubic coefficient differs from $1\/6$, which rules out order three. The only pole is at $z=2$, and
$ abs(1-z\/2)^2-abs(1+z\/2)^2 = -2 Re z . $
Thus $abs(R(z)) ⩽ 1$ for $Re z ⩽ 0$, with equality on the imaginary axis. Finally, symmetry of $S$ gives
$ Q(u^+) - Q(u) = (u^++u)^"T" S (u^+-u) = 2h m^"T" S F(m,τ) = 0 . $
The same proof covers complex fields written in real and imaginary parts.]

For a canonical Hamiltonian system the method is also symplectic #source(<Hairer2002>, supplement:[Theorems IV.2.1 and VI.3.5]). Indeed, let $J$ be the canonical skew matrix and $B=F_u (m,τ)$. The Hamiltonian form gives $B^"T" J+J B=0$. Hence $P=I+h B\/2$ and $M=I-h B\/2$ satisfy $P^"T" J P=M^"T" J M$. Differentiating the step gives $M^(-1) P=P M^(-1)$ for its derivative, which therefore preserves $J$. A general nonquadratic Hamiltonian need not be constant along the numerical solution.

The angle of $R(i y)$ is $2 arctan(y\/2)$ for real $y$. At $y=2$ the phase lags by $2-π\/2$ radians in just one step. On the negative real axis $R(z)$ tends to $-1$. These are the two effects in @fig-stiff-modes.

*Solving the stage equation.* Put $α=h\/2$, $P_α=(I-α L)^(-1)$ and define
$ G(m)=α P_α (L u+N(m,τ)), quad r=G(m)-(m-u) . $
Subtracting $u$ in @midpoint-rule shows that the desired increment satisfies $m-u=G(m)$. Begin at $m=u$. With `solver = :fixedpoint` replace $m$ by $u+G(m)$ until the residual is small. A sufficient condition for contraction is $abs(α) norm(P_α) K < 1$ when $N$ has Lipschitz constant $K$ and the iteration stays in that domain. The linear stiffness has already entered the solve.

With `solver = :newton` add a correction $d$ found from
$ (I-α P_α N_u (m,τ))d=r . $
Supply `jacobian = jacobian!` for the derivative of $N$ alone. The call `jacobian!(A, m, τ)` fills a dense real matrix. Order fields as in `components` and entries by columns. For each complex entry place the real part first and the imaginary part next. The alternative `jacobian!(out, v, m, τ)` writes $N_u (m,τ)v$. This action permits one cycle of the generalised minimal residual method (GMRES) of #cite(<Saad1986>, supplement:[§3]), with at most 24 directions per Newton update. Without a callback the library uses finite differences, switching from a dense matrix to products above 128 real coordinates. Newton needs scalar access to the fields.

The default `solver = :auto` starts with Newton if given a Jacobian. Otherwise it tries fixed point until a residual fails to fall below half its previous value or half the iteration budget is spent. It then switches to Newton. The fixed-point option accepts no Jacobian.

The stopping test is $norm(r)_∞ ⩽ ε max(norm(u)_∞,norm(m)_∞)$, where `tol = nothing` selects $ε=$ `16eps(T)` for the real precision `T` of the state. Give a finite positive tolerance and a positive integer iteration limit. The result $u+2G(m)$ differs from $2m-u$ by $2r$. Rounding and the solve thus limit conservation. A failure to converge raises `DomainError` before the state advances. Try a shorter step, check the derivative or raise `maxiter` from its default of 30.

== Which part of the wave should be implicit? <imex-rk>

Suppose diffusion limits an explicit step long before a front has moved across one cell. Put the diffusion in $L$ and the transport in $N$. Each implicit stage then costs one linear solve, even for nonlinear transport. The same split is possible for fast linear dispersion. In either case both terms act on the same wave, so the explicit term can still restrict the step.

The Runge–Kutta members of #name("IMEXMethod") use the pairs of Ascher, Ruuth and Spiteri (ARS) #cite(<Ascher1997>, supplement:[§2, pp.~155–160], form:"normal"). The digits count the implicit solves, the explicit evaluations and the order, in that sequence. Start with $Y_0=u$, $c_0=0$ and write $N_j=N(Y_j,t+c_j h)$. Each table reads from left to right as the nodes $c$, the implicit array $A$ and the explicit array $E$. Below the rule are the weights $b$ and $w$. With $s$ implicit stages the formulas are
$ (I-h a_(i i) L)Y_i &= u+h sum_(j=0)^(i-1) (a_(i j) L Y_j + e_(i j) N_j), quad i=1,…,s, \
  u^+ &= u+h sum_(j=0)^s (b_j L Y_j+w_j N_j) . $ <ars-step>
The zero initial row and column of $A$ make the stage numbering explicit. In each stage both arrays have the same row sum $c_i$. Skip the final explicit rate if its weight vanishes.

#block(breakable:false)[
*First order.* The pair #name("IMEXEuler") solves $(I-h L)u^+=u+h N_0$. Its table includes the starting state to show where the explicit rate is taken.
$ mat(delim:#none, column-gap:#0.78em, row-gap:#0.37em, augment:#(vline:(1,3), hline:2),
  0, 0,0, 0,0;
  1, 0,1, 1,0;
  "", 0,1, 1,0)
  quad "ARS(1,1,1)" $ <ars-111>
]

*Second order.* For both #name("IMEXARS222") and #name("IMEXARS232") let $γ=1-sqrt(2)\/2$. The first uses $δ=1-1\/(2γ)$ and the second $δ=-2 sqrt(2)\/3$. Their stages differ only in the last explicit row, but the weights differ too.
$ mat(delim:#none, column-gap:#0.78em, row-gap:#0.37em, augment:#(vline:(1,4), hline:3),
  0, 0,0,0, 0,0,0;
  γ, 0,γ,0, γ,0,0;
  1, 0,1-γ,γ, δ,1-δ,0;
  "", 0,1-γ,γ, δ,1-δ,0)
  quad "ARS(2,2,2)" $ <ars-222>
$ mat(delim:#none, column-gap:#0.78em, row-gap:#0.37em, augment:#(vline:(1,4), hline:3),
  0, 0,0,0, 0,0,0;
  γ, 0,γ,0, γ,0,0;
  1, 0,1-γ,γ, δ,1-δ,0;
  "", 0,1-γ,γ, 0,1-γ,γ)
  quad "ARS(2,3,2)" $ <ars-232>
For the first pair $u^+=Y_2$. For the second, correct only the explicit contribution to $Y_2$. The extra evaluation gives the cubic coefficient $γ^2(1-δ)=1\/6$ of the exponential on a purely explicit linear equation.

#block(breakable:false)[
*Third order with two solves.* For #name("IMEXARS233") let $γ=(3+sqrt(3))\/6$. Both parts use the average of the last two rates. The last node is earlier than the first positive node.
$ mat(delim:#none, column-gap:#0.78em, row-gap:#0.37em, augment:#(vline:(1,4), hline:3),
  0, 0,0,0, 0,0,0;
  γ, 0,γ,0, γ,0,0;
  1-γ, 0,1-2γ,γ, γ-1,2-2γ,0;
  "", 0,1\/2,1\/2, 0,1\/2,1\/2)
  quad "ARS(2,3,3)" $ <ars-233>
]

#block(breakable:false)[
*Third order with three solves.* For #name("IMEXARS343") let $γ$ be the middle root of $p(γ)=6γ^3-18γ^2+9γ-1=0$, between $0.43$ and $0.44$. Put
$ d=(1+γ)/2, quad b_1=(-6γ^2+16γ-1)/4, quad b_2=(6γ^2-20γ+5)/4 . $
The last two nonzero entries of the last explicit row are equal. Call their value $x$, and call the entry above the first of them $y$.
$ mat(delim:#none, column-gap:#0.78em, row-gap:#0.37em, augment:#(vline:(1,5), hline:4),
  0, 0,0,0,0, 0,0,0,0;
  γ, 0,γ,0,0, γ,0,0,0;
  d, 0,(1-γ)\/2,γ,0, d-y,y,0,0;
  1, 0,b_1,b_2,γ, 1-2x,x,x,0;
  "", 0,b_1,b_2,γ, 0,b_1,b_2,γ)
  quad "ARS(3,4,3)" $ <ars-343>
]

#block(breakable:false)[
*Third order with four solves.* The pair #name("IMEXARS443") has rational coefficients throughout. Both sets of weights equal their respective last rows, so the last solve gives the answer directly.
$ mat(delim:#none, column-gap:#0.78em, row-gap:#0.37em, augment:#(vline:(1,6), hline:5),
  0, 0,0,0,0,0, 0,0,0,0,0;
  1\/2, 0,1\/2,0,0,0, 1\/2,0,0,0,0;
  2\/3, 0,1\/6,1\/2,0,0, 11\/18,1\/18,0,0,0;
  1\/2, 0,-1\/2,1\/2,1\/2,0, 5\/6,-5\/6,1\/2,0,0;
  1, 0,3\/2,-3\/2,1\/2,1\/2, 1\/4,7\/4,3\/4,-7\/4,0;
  "", 0,3\/2,-3\/2,1\/2,1\/2, 1\/4,7\/4,3\/4,-7\/4,0)
  quad "ARS(4,4,3)" $ <ars-443>
]

=== How do the two arrays work together? <ars-order>

Even if each formula has order three alone, it must also integrate a force that acts on a state changed by the other formula. For a general treatment of coupling conditions see #cite(<Kennedy2003>) and #link("https://ntrs.nasa.gov/citations/20010075154")[§2.1.2 of their NASA report]. For the common nodes here, a short expansion gives every condition we need.

Write the two rates as $f$ and $g$, adjoining time to the state with rate one in the explicit part and zero in the implicit part. Put $F=f+g$ and evaluate all rates and derivatives below at the start. Since $A bold(1)=E bold(1)=c$, the stage increments satisfy
$ Y_i-u = h c_i F + h^2 ((A c)_i f' F + (E c)_i g' F) + O(h^3) . $
For either rate $q$, substitute this increment into $q(Y_i)$. Its linear term gives $h c_i q' F$. Its quadratic terms are
$ h^2 ((A c)_i q' f' F + (E c)_i q' g' F + 1/2 c_i^2 q''(F,F)) . $
The exact average of $q$ along the solution is
$ q + h/2 q' F + h^2/6 (q' f' F + q' g' F + q''(F,F)) + O(h^3) . $
Thus for each weight vector $v=b,w$ the successive requirements through orders one, two and three are
$ v^"T" bold(1)=1, quad v^"T" c=1/2, quad
  v^"T" c^2=1/3, quad v^"T" A c=v^"T" E c=1/6 . $ <ars-tests>
Implicit–explicit Euler meets only the first requirement. For the next two, $2γ-γ^2=1\/2$ and the first explicit weights give $(1-δ)γ=1\/2$ in @ars-222. Their implicit value $b^"T" c^2=γ+(1-γ)γ^2$ differs from $1\/3$. For @ars-233, $γ(1-γ)=1\/6$ gives both mixed sums and $(γ^2+(1-γ)^2)\/2=1\/3$. Direct multiplication in @ars-443 gives the five numbers $1,1\/2,1\/3,1\/6,1\/6$ for each row of weights.

*Recovering the coefficients of ARS(3,4,3).* The numerical tables of #cite(<Ascher1997>, supplement:[§2.7, p.~159]) and #cite(<Hunter2024>, supplement:[Eq.~(9), p.~664]) give rounded numbers. In @ars-343 the weights agree, and $b_1+b_2+γ=1$. With $r=p(γ)$, substitution gives
$ b^"T" c-1/2 = -r/8, quad b^"T" c^2-1/3 = -((9γ-1)r)/48, quad b^"T" A c-1/6 = -((9γ-4)r)/24 . $
The cubic therefore makes all three differences vanish. The remaining condition is $b^"T" E c=1\/6$. For a purely explicit scalar rate the next coefficient of the stability polynomial is $b^"T" E^2 c$. Matching it to the quartic term of $e^z$ gives a second equation. Together they read
$ γ (b_2 y+(γ+d)x)=1/6, quad γ^2 x y=1/24 . $
Eliminating $y$ gives $γ(γ+d)x^2-x\/6+b_2\/(24γ)=0$. Since $b_2<0$, exactly one root is positive. Hence
$ x = (1+sqrt(1-6(γ+d)b_2))/(12γ(γ+d)), quad y = 1/(24γ^2 x) . $ <ars-free>
The library refines the root of the cubic by Newton iteration from $4\/9$ and evaluates @ars-free in the real precision of the state. As a check, $γ≈0.43586652$, $x≈0.55292915$ and $y≈0.39665437$. The extra match holds for a linear explicit rate. The implicit part still limits the pair to order three.

=== Which modes disappear in a long step? <ars-decay>

A method is A-stable when its multiplier has modulus at most one in the closed left half-plane. It is L-stable if in addition the multiplier tends to zero at infinity. Here these properties refer to $N=0$. A transport term treated explicitly changes the stability question, as the dispersive example of #cite(<Hunter2024>, supplement:[§§2.3–2.4]) illustrates.

#proposition[All six implicit formulas are A-stable. The five with stiffly accurate implicit formulas are L-stable. Their implicit weights equal the last implicit row. The remaining pair, ARS(2,3,3), has limiting multiplier $1-sqrt(3)$.] <ars-stability>

#proof[Drop the initial row and column of $A$ and the initial zero of $b$. On $v'=λ v$ with $z=h λ$ the stages, divided by the initial value, form the vector $(I-z A)^(-1) bold(1)$. Thus
$ R(z)=1+z b^"T" (I-z A)^(-1) bold(1)=P(z)\/D(z), quad D(z)=(1-γ z)^s . $
Here $γ$ is the common diagonal entry, one for Euler and $1\/2$ for ARS(4,4,3). Every pole is positive. When $b^"T"$ is the last row of $A$, the multiplier is the last normalised stage. Since $A$ is invertible this stage is $O(1\/z)$ at infinity. This proves the limit, leaving the bound in the half-plane to check.

In these five cases the degree of $P$ is at most $s-1$. Its coefficients through that degree are those of $D(z)e^z$ by the order just proved. For ARS(2,3,3) the degree is at most two and the quadratic coefficient is $γ^2-2γ+1\/2=(1-sqrt(3))γ^2$. Dividing by the leading coefficient of $D$ gives the claimed limit. The following table computes the difference of the squared moduli on the imaginary axis.

#figure(kind:table, placement:none, {
  set text(size:9.5pt)
  set par(justify:false)
  table(columns:3, align:left, inset:(x:6pt,y:3pt),
    table.header([*ARS pair*], [$P(z)$], [$abs(D(i y))^2-abs(P(i y))^2$]),
    [(1,1,1)], $1$, $y^2$,
    [(2,2,2), (2,3,2)], $1+(1-2γ)z$, $γ^4 y^4$,
    [(2,3,3)], $1+(1-2γ)z+a γ^2 z^2$, $(1-a^2)γ^4 y^4$,
    [(3,4,3)], $1+(1-3γ)z+B z^2$, $(3γ^4-B^2)y^4+γ^6 y^6$,
    [(4,4,3)], $1-z+z^3\/6$, $y^4\/24+5y^6\/144+y^8\/256$)
}, caption:[The implicit multipliers on the imaginary axis. The constants are $a=1-sqrt(3)$ and $B=1\/2-3γ+3γ^2$. A nonnegative last column means that no free oscillation grows.]) <tab-ars-decay>

Every difference is nonnegative. Indeed, $abs(a)<1$ and for ARS(3,4,3) we have $B=3(γ-1\/2)^2-1\/4$, so $B^2 ⩽ 1\/16 < 3(0.43)^4 < 3γ^4$. Thus $abs(R(i y)) ⩽ 1$. On a large semicircle in the left half-plane the modulus converges uniformly to a limit less than one. The maximum modulus principle on the enclosed half-disc gives the bound everywhere in the left half-plane.]

== When is one solve per step enough? <imex-multistep>

If evaluating the force or solving @linear-shift is expensive, keep the forces from earlier steps. On an equally spaced grid $t_n=t_0+n h$, the formulas of Ascher, Ruuth and Wetton #cite(<Ascher1995>, supplement:[§3], form:"normal") need only one fresh force and one linear solve per step after starting. Let $N_n=N(u_n,t_n)$.

*An average for the linear part.* Integrate $L u$ by the trapezoidal rule. At $t_n+θ h$ extrapolate the force by $N_n+θ(N_n-N_(n-1))$. Its average for $0 ⩽ θ ⩽ 1$ is $(3N_n-N_(n-1))\/2$. Together these give the Crank–Nicolson and Adams–Bashforth formula #name("IMEXCNAB") of #cite(<Ascher1995>, supplement:[§3.2, p.~802]),
$ (I-h/2 L) u_(n+1) = (I+h/2 L) u_n + h/2 (3N_n-N_(n-1)) . $ <imex-cnab>
Both integrations are exact for rates linear in time, so the local error is $O(h^3)$ for smooth solutions. With $N=0$ the factor is @midpoint-factor. A very stiff decaying component can therefore alternate in sign for many steps.

*A derivative at the new time.* To damp that component, evaluate $L u$ only at the new time. The formula #name("IMEXSBDF") of order $k$ differentiates the polynomial through the new height and the previous $k$ heights. Write $nabla v_j=v_j-v_(j-1)$ for a backward difference. In the variable $θ=(t-t_(n+1))\/h$ the interpolant is
$ u_(n+1) + sum_(j=1)^k (θ(θ+1) dots.c (θ+j-1))/(j!) nabla^j u_(n+1) . $
The derivative of the numerator at zero is $(j-1)!$. Thus the new derivative times $h$ is approximated by $sum_(j=1)^k nabla^j u_(n+1)\/j$. Extrapolate $N$ from its last $k$ values by a polynomial of degree at most $k-1$. Its $k$th difference vanishes, so solving $nabla^k N_(n+1)=0$ gives the explicit weights. Expansion of both differences yields
$ sum_(j=0)^k a_j u_(n+1-j) = h (L u_(n+1)+ sum_(j=1)^k b_j N_(n+1-j)) . $ <imex-sbdf>

#figure(kind:table, placement:none, {
  set text(size:10pt)
  table(columns:4, align:(center,left,left,center), inset:(x:6pt,y:3.5pt),
    table.header([$k$], [$a_0,…,a_k$], [$b_1,…,b_k$], [*Shift* $h\/a_0$]),
    $1$, $1,-1$, $1$, $h$,
    $2$, $3\/2,-2,1\/2$, $2,-1$, $2h\/3$,
    $3$, $11\/6,-3,3\/2,-1\/3$, $3,-3,1$, $6h\/11$,
    $4$, $25\/12,-4,3,-4\/3,1\/4$, $4,-6,4,-1$, $12h\/25$)
}, caption:[Weights in @imex-sbdf, from newest to oldest. The first row gives implicit–explicit Euler. Dividing by $a_0$ gives the shift for @linear-shift. See #cite(<Ascher1995>, supplement:[Eqs.~(13), (17), (24) and (33)]).]) <tab-imex-sbdf>

The differentiated polynomial gives an error $O(h^k)$ in the derivative. The extrapolated force has the same accuracy. Multiplication by $h$ gives a defect $O(h^(k+1))$ in @imex-sbdf. For smooth solutions, fixed $L$ and a Lipschitz force, zero-stability of these four backward differentiation formulas gives order $k$ with sufficiently accurate starting values.

*How much dispersion is safe?* Put $N=0$, $z=h λ$ and $u_n=ξ^n$. Stability requires every root of
$ (a_0-z) ξ^k + sum_(j=1)^k a_j ξ^(k-j) = 0 $ <sbdf-roots>
to have modulus at most one, with simple roots on the unit circle. For $k=1,2$ a root with $abs(ξ) ⩾ 1$ gives $ζ=1\/ξ$ in the unit disc. The backward differences give $z=1-ζ$ or $z=3\/2-2ζ+ζ^2\/2$, respectively. On the circle $ζ=e^(i θ)$ the real parts are $1-cos θ$ and $(1-cos θ)^2$. By the minimum principle both are positive inside the disc. On its boundary they vanish only at $ζ=1$. The corresponding root at $z=0$ is simple. Thus the first two formulas are A-stable.

For orders three and four the stability region contains a sector $abs(arg(-z))<α$ about the negative real axis, with half-angle about $86.03°$ and $73.35°$, respectively #cite(<Hairer1996>, supplement:[Eq.~(2.7), p.~251], form:"normal"). This is $A(α)$-stability. Neither formula covers the full left half-plane. A purely dispersive mode of nonzero frequency lies outside both sectors.

To see why the whole half-plane is too much to ask, take $ζ=e^(i π\/3)$. The sum $z=sum_(j=1)^k (1-ζ)^j\/j$ has real part $-1\/12$ for $k=3$ and $-5\/24$ for $k=4$. Move $ζ$ slightly towards the origin. By continuity $Re z$ stays negative while the root $ξ=1\/ζ$ now has modulus greater than one.

All four orders damp very stiff modes. Divide @sbdf-roots by $a_0-z$ and let $abs(z)$ grow. The monic polynomial tends to $ξ^k$, so every root tends to zero.

*Starting and resuming.* Both `IMEXCNAB()` and `IMEXSBDF(2)` take one step of `IMEXARS222()`. Orders three and four take $k-1$ steps of `IMEXARS443()`. The latter has local error $O(h^4)$, so even for order four a fixed number of these steps supplies sufficiently accurate starting values. Order one needs no past.

Only accepted steps advance the history. Changing the state or step length starts it afresh. A sample inside a step uses the starting formula from the left endpoint and leaves the history intact. Use these methods without noise or relaxation. To pause a run, keep its `restart` field. This `EvolutionRestart` holds the step length, past rates and any past states needed by the formula. Resume from the same state with `evolve!(u, p, run.restart)`, keeping the equation and method unchanged.

Return to the two cells. If the difference should have vanished before the next observation, backward differentiation damps it as the stiffness grows. If the mode should keep turning, compare the phase at two step lengths. The amplitude alone cannot tell how far the wave has travelled.
