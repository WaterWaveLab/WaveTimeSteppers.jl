// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#let source = cite.with(form: "normal")
#show heading.where(level: 1): set par(justify: false)
#show heading.where(level: 1): set text(hyphenate: false)

= Deferred correction, Taylor series, parallel-in-time and Laguerre methods <high-order>

What should one spend an extra calculation on? When fourth or fifth order costs too many short steps, one can correct a whole curve within a step or compute more of its derivatives. For very accurate shooting, the second choice lets one work with a hundred digits or more. When the interval is long, several processors can work on different parts of it. When rapid decay reduces the observed order of a Runge–Kutta formula, one can reuse a single factorisation for several Laguerre modes.

Consider a free wave $u'=i ω u$ of unit amplitude. Let each step turn it through $ω h=1\/5$ radians. The three filters in @three-turns all give third order and all suppress infinitely fast decay. Yet the first increases the amplitude by nearly a quarter in a hundred steps. We shall see why only the middle choice works for every frequency.

#figure(placement: none, {
  let wine = rgb("#8E2A3F")
  let amplitude(a, c) = box(width: 57mm, height: 6mm, {
    place(left+horizon, rect(width: 43mm*a, height: 2.8mm, fill: c))
    place(left+horizon, dx: 43mm, line(angle: 90deg, length: 5mm, stroke: 0.9pt + black))
  })
  set text(size: 10pt)
  grid(columns: (auto, auto, auto, auto), align: (left+horizon, right+horizon, left+horizon, right+horizon),
    column-gutter: 5mm, row-gutter: 3pt,
    [*Zero of $L_3$*], [*One step*], [*Amplitude after 100 steps*], [*Value*],
    [$0.415775$], [$1.00216173$], amplitude(1.24102718, wine), [$1.241027$],
    [$2.294280$], [$0.99995928$], amplitude(0.99593618, navy), [$0.995936$],
    [$6.289945$], [$1.00000627$], amplitude(1.00062703, wine), [$1.000627$])
}, caption: [A free oscillation tests the three Laguerre filters. Each bar starts at zero and the tick marks the exact amplitude one. Raising the one-step modulus to the hundredth power reveals growth for both outer zeros. The numbers are rounded after taking the power.]) <three-turns>

Throughout this chapter the rate is $F(u,t)=L u+N(u,t)$, with constant $L$. The state has the units of the field, $h$ has units of time and the fraction $s$ of a step is dimensionless. The examples use dimensionless time.

== How much does one correction buy? <sdc-methods>

An Euler step knows the force at one end. A second pass can use the forces along the whole path. Spectral deferred correction, due to Dutt, Greengard and Rokhlin #cite(<Dutt1998>, form: "normal", supplement: [§§2 and 4]) #source(<Dutt2000>), repeats this idea. Minion treats the fast linear part implicitly #cite(<Minion2003>, form: "normal", supplement: [§3.1, equations (10) and (12)]).

*The curve to correct.* Integrating the equation from $t$ to $t+s h$ gives the Picard equation for the curve $U(s)=u(t+s h)$,
$ U(s) = u(t) + h integral_0^s F(U(r),t+r h) dif r. $
Choose $M$ quadrature nodes $c_j$. Interpolate the rates there by the polynomials $ell_j (s)=product_(l≠j) (s-c_l)\/(c_j-c_l)$. The spectral integration matrix and the collocation equations are
$ S_(i j) = integral_0^(c_i) ell_j (s) dif s, quad V_i = u(t)+ h sum_(j=1)^M S_(i j) F(V_j,t+c_j h). $
Each integral needs only $ceil(M\/2)$ Gauss–Legendre points since its integrand has degree $M-1$. Include both endpoints in the marching grid $0=s_0 < dots < s_d=1$. An added endpoint contributes no interpolation column. At the right end the row consists of the quadrature weights.

#figure(kind: table, placement: none, {
  set text(size: 10pt)
  table(columns: (auto, auto, auto, auto), align: (left, left, right, right),
    table.header([*Nodes*], [*Ends included*], [*Least $M$*], [*Order $q$*]),
    [Gauss–Lobatto], [Both], [2], [$2M-2$],
    [Right Gauss–Radau], [Right], [1], [$2M-1$],
    [Gauss–Legendre], [Neither], [1], [$2M$])
}, caption: [The endpoint rule integrates polynomials through degree $q-1$. With four nodes, correction can reach orders six, seven and eight respectively.]) <correction-orders>

*The sweep.* Put $a_m=h(s_(m+1)-s_m)$ and $F_m^k=F(U_m^k,t+h s_m)$ for pass $k$. Split $F=E+B$ into a left and a right rate, evaluated at the indicated times. The Euler prediction starts at $U_0^0=u(t)$ and uses $U_(m+1)^0=U_m^0+a_m (E_m^0+B_(m+1)^0)$. Keep the same initial value on every pass. Replace the old Euler increment by the integral of the old rates and add the change in the Euler increment,
$ U_(m+1)^(k+1) = U_m^(k+1) &+ h sum_j (integral_(s_m)^(s_(m+1)) ell_j (r) dif r) F^k (c_j) \
  &+ a_m (E_m^(k+1)-E_m^k + B_(m+1)^(k+1)-B_(m+1)^k). $ <correction-sweep>
Here $F^k (c_j)$ denotes the stored rate at the quadrature node. The integral is a difference of adjacent rows. At a fixed point the second line vanishes, and summing the first recovers collocation.

The choice $(E,B)=(F,0)$ is explicit. The choice $(N,L u)$ gives the implicit–explicit sweep, which solves with $I-a_m L$. For $(0,F)$ each new value solves $v=(I-a_m L)^(-1)(b+a_m N(v,t+h s_(m+1)))$ with known $b$. The iteration contracts if $abs(a_m) norm((I-a_m L)^(-1))$ times the Lipschitz constant of $N$ is below one. Shorten the step if this solve fails.

*Why the endpoint is more accurate than the curve.* The argument separates the distance to collocation from the error of collocation itself. For the second part we use the flow argument of Hairer, Nørsett and Wanner #cite(<Hairer1993a>, form: "normal", supplement: [Theorems 7.7, 7.9 and 7.10, pp. 212–214]).

#proposition[Fix the nodes and assume that the rate and its split are smooth with bounded derivatives near the solution on a fixed finite interval. With exact solves on the branch through the initial value, the global error after $K$ sweeps per step is $O(h^p)$ for $p=min(K+1,q)$ as $h$ tends to zero. The constants may depend on $L$.] <sdc-order>

#proof[Take $h>0$ and use the maximum norm over the marching grid. Write $A$ for the integrated interpolation matrix on this grid and $D(W)$ for the cumulative Euler increments divided by $h$. Write $H(W)$ for $A$ times the vector of rates. The maps have Lipschitz constants $d_0$ and $b_0$, since the grid is fixed and the rates are Lipschitz. With $u$ repeated at every node, the collocation values satisfy $V=u+h H(V)$. For small $h$ the map takes a closed ball about $u$ into itself and has Lipschitz constant $h b_0<1$, so the fixed point exists and is unique there.

At the first pass the predictor and $V$ both equal $u+h s_m F(u,t)+O(h^2)$ at each node. Indeed both move by $O(h)$ and both integrate a constant rate exactly. Summing @correction-sweep and subtracting the fixed point gives
$ U^(k+1)-V=h(D(U^(k+1))-D(V))+h(H(U^k)-H(V)-D(U^k)+D(V)). $
The triangle inequality with $h d_0 ⩽ 1\/2$ bounds the new distance by $2h(b_0+d_0)$ times the old. Starting at $O(h^2)$ gives $O(h^(K+2))$ after $K$ sweeps.

For the endpoint, let $v(τ)$ be the collocation polynomial in physical time and $Y(T,τ,w)$ the exact value at $T=t+h$ from $w$ at $τ$. The flow property gives $∂_τ Y=-D_w Y F(w,τ)$ by differentiating $Y(T,τ+δ,Y(τ+δ,τ,w))$ at $δ=0$. Thus
$ v(T)-Y(T,t,u) = integral_t^T D_w Y(T,τ,v(τ)) (v'(τ)-F(v(τ),τ)) dif τ. $
The integrand vanishes at every quadrature node. Its derivatives through order $q$ stay bounded as $h$ shrinks. To see this, start with bounded $v$ and recall that $v'$ interpolates $F(v(τ),τ)$. If $v$ has bounded derivatives through order $r<M$, so does this rate. For $r>0$, subtract the Taylor polynomial of the rate through degree $r-1$. Interpolation reproduces this polynomial and its $r$th derivative is zero. The remaining nodal values are $O(h^r)$, and the $r$th derivatives of the fixed interpolation basis scaled to this interval are $O(h^(-r))$. For $r=0$ use the bounded rates directly. This bounds $v^((r+1))$ by induction. Higher derivatives vanish since $v$ has degree at most $M$. Smooth dependence of the flow on its arguments now gives the asserted bound.

Subtract the integrand's Taylor polynomial through degree $q-1$. Quadrature integrates that part exactly and both the integral and the weighted sum of the remainder are $O(h^(q+1))$. Since the quadrature sum is zero, the endpoint error is $O(h^(q+1))$. Adding the iteration error gives $O(h^(p+1))$. For two initial values at distance $δ$, let $e_k$ be the distance between the two passes. Subtraction gives $(1-h d_0)e_0 ⩽ δ$ and $(1-h d_0)e_(k+1) ⩽ δ+h(b_0+d_0)e_k$. Thus $e_K ⩽ (1+C h)δ$ for fixed $K$ and small $h$. Over a duration $T$ each error grows by at most $(1+C h)^(T\/h) ⩽ e^(C T)$. Summing $T\/h$ local bounds costs one power of $h$.]

The endpoint orders in @correction-orders come from the quadrature rules #cite(<Davis1984>, form: "normal", supplement: [§2.7, pp. 103–104]). The default #name("SDC") uses four Lobatto nodes, four implicit–explicit sweeps and hence order five. Without $L$ it reduces to explicit correction. With at least one sweep, the difference between the last two endpoint values estimates the last correction. For a prescribed rate $F=g(t)$ the first correction already gives the quadrature sum. All later differences vanish even if the quadrature misses a peak. Resolve the shortest forcing period and check by halving the step.

== How can a force return a hundred digits? <taylor-methods>

For an orbit that nearly returns to its starting point, the small displacement after one period is the quantity of interest. Subtracting two nearly equal positions costs digits. Work with guard digits and propagate a polynomial for each coordinate. The same force law that acts on numbers can often act on these polynomials.

*Arithmetic on jets.* The entries of #name("TaylorJet") are $x_0,…,x_p$ in $x(τ)=sum_(j=0)^p x_j τ^j$, where $τ$ is elapsed time. The coefficient $x_j$ is the derivative of order $j$ divided by $j!$. Truncate after degree $p$, padding a shorter operand by zeros. Hairer, Nørsett and Wanner give the basic rules #cite(<Hairer1993a>, form: "normal", supplement: [pp. 47–49]). Barrio develops them for orbit calculations #source(<Skokos2016a>, supplement: [pp. 82–86]).

#proposition[For series analytic at the expansion point, the following recurrences give the exact retained coefficients in exact arithmetic. Division requires a nonzero constant denominator. For a logarithm or a nonintegral power choose a regular branch at a nonzero constant term.]

#proof[*Products and quotients.* Each product of monomials contributes to the sum of their degrees. Hence the coefficient of degree $m$ in $x y$ is $sum_(j=0)^m x_j y_(m-j)$. For $w=x\/y$ use $w y=x$. The term with $y_0$ is the only one involving $w_m$, so
$ w_m = (x_m - sum_(j=1)^m y_j w_(m-j))/y_0 . $
Taking $x=1$ gives the reciprocal. Addition and subtraction act coefficient by coefficient. For real $τ$, conjugation also acts coefficient by coefficient, so the squared modulus is the product of the conjugate and the original series.

*Powers.* For $w=x^α$ start with $w_0=x_0^α$. In $x w'=α x' w$, the coefficient of degree $m-1$ on the left is $m x_0 w_m + sum_(j=1)^m (m-j)x_j w_(m-j)$. On the right it is $α sum_(j=1)^m j x_j w_(m-j)$. Solving gives
$ w_m = 1/(m x_0) sum_(j=1)^m (α j-m+j)x_j w_(m-j), quad m ⩾ 1. $
The square root takes $α=1\/2$. Nonnegative integer powers use products, which also work at a zero.

*Exponentials and logarithms.* For $w=exp(x)$ start with $exp(x_0)$. Reading degree $m-1$ in $w'=x' w$ gives $m w_m=sum_(j=1)^m j x_j w_(m-j)$. For $w=log(x)$ start with $log(x_0)$. The equation $x w'=x'$ gives $sum_(j=1)^m j w_j x_(m-j)=m x_m$. Isolating the last term yields
$ w_m = (x_m - 1/m sum_(j=1)^(m-1) j w_j x_(m-j))/x_0 . $

*Rotations.* Start $(S_0,C_0)$ at $(sin x_0,cos x_0)$ or $(sinh x_0,cosh x_0)$. The derivative of the first component is $x' C$. The companion equation is $C'=σ x' S$, with $σ=-1$ for circular functions and $σ=1$ for hyperbolic ones. The product rule above at degree $m-1$ gives
$ m S_m = sum_(j=1)^m j x_j C_(m-j), quad m C_m = σ sum_(j=1)^m j x_j S_(m-j). $
Division of the two series gives the tangent or its hyperbolic counterpart wherever $C_0≠0$.]

*From derivatives to a step.* Start with $u_0=u(t)$ and the time jet $t+τ$. The coefficient $N_j$ of $N(u(τ),t+τ)$ depends only on $u_0,…,u_j$, since every rule above uses coefficients through the requested degree. Equating degree $j$ in the differential equation gives
$ u_(j+1) = (L u_j + N_j)/(j+1), quad j=0,…,p-1. $ <jet-step>
For example, $u'=-u^2$ from $u_0=1$ gives $u_j=(-1)^j$. Indeed the product at degree $j$ has $j+1$ equal terms $(-1)^j$, so @jet-step gives $(-1)^(j+1)$. The sum is the Taylor polynomial of $1\/(1+τ)$. The function #name("taylor_eval") starts at $u_p$ and replaces the accumulator $a$ by $u_j+τ a$ for decreasing $j$. This is Horner evaluation. The last accepted polynomial also supplies intermediate values without further calls to the force. Taylor's remainder gives a local error at most $abs(h)^(p+1) max norm(u^((p+1)))\/(p+1)!$ along the step.

*Which length should the polynomial cover?* Jorba and Zou vary both degree and length #source(<Jorba2005>, supplement: [pp. 103–104, formulas (3–3) to (3–8)]). They take $p=ceil(1-log(ε)\/2)$ for the active absolute or relative tolerance $ε$. Their proposed step divides the smaller of the last two radius estimates $(b\/norm(u_j)_∞)^(1\/j)$ by $e^2$, with $b=1$ for absolute control and $b=norm(u_0)_∞$ for relative control.

The method #name("TaylorMethod") keeps the chosen degree fixed, by default twenty. Its initial prediction uses the two-term idea of Abad, Barrio, Blesa and Rodríguez in TIDES #source(<Abad2012>, supplement: [formula (3)]) with componentwise scales. For each of $j=p-1,p$ with $j>0$ form
$ d_j = max_l abs((u_j)_l)/("atol"_l+"rtol" abs((u_0)_l)), quad h_j = 0.9 d_j^(-1\/j). $
Use the shortest candidate with finite positive $d_j$, limited by the remaining interval and `max_step`. For degree one use only $j=1$. If no candidate qualifies, use the limit. Thereafter the ordinary step controller tests the last retained term $h^p u_p$, scaling each entry by the absolute tolerance plus the relative tolerance times the larger endpoint modulus. Symmetry can make that term vanish. Limit the step and repeat at a higher degree before trusting a small residual.

*An orbit with an exact check.* The method accepts `Float64`, `Double64` and `BigFloat` fields. Set the precision before constructing the data. A useful test for shooting is the pendulum $q''=-sin q$ from $(q,q')=(0,2)$. Its separatrix is
$ q(t)=4 arctan(e^t)-π, quad q'(t)=2\/cosh t. $
Differentiation gives $q''=-2 sinh t\/cosh^2 t$, and the double-angle identities give $sin q=2 sinh t\/cosh^2 t$. The limiting orbit takes infinite time to reach the upright position. It tests integration accuracy without a period search. With 512-bit arithmetic, degree 60 and `rtol = BigFloat("1e-108")`, seven accepted steps reach $t=1\/8$. The larger absolute error in the two coordinates is $3.81 times 10^(-113)$. This measures one short trajectory. For long unstable orbits the growth of perturbations also matters. Gerlach, Eggl and Skokos describe Taylor integration of variational equations #cite(<Gerlach2012>, form: "normal", supplement: [§3.3]).

== Which intervals can advance together? <parallel-time>

Divide $[T_0,T_J]$ into $J$ equal intervals, called slices. Each slice after the first needs a starting value from its predecessor. Two different facts can break this dependence. A cheap prediction gives provisional starting values for a nonlinear equation. For a prescribed force, linear superposition removes the need for prediction altogether.

*Correct a forecast.* Lions, Maday and Turinici introduced Parareal by propagating jumps between neighbouring solutions #source(<Lions2001>, supplement: [formulas (6) and (7)]). We use the propagator form described by Gander #source(<Carraro2015>, supplement: [pp. 79–82, formula (18)]) and De Vuyst #source(<DeVuyst2016>, supplement: [p. 7]). Let $G_j$ and $F_j$ carry a state from $T_(j-1)$ to $T_j$ by a cheap and an accurate method. Define the consecutive fine values by $Y_0=u_0$ and $Y_j=F_j (Y_(j-1))$.

Start with $U_0^k=u_0$ and $U_j^0=G_j (U_(j-1)^0)$. Write the fine map as $G_j+(F_j-G_j)$. On the next pass use the newest state for the inexpensive part and the preceding state for the difference,
$ U_j^(k+1) = G_j (U_(j-1)^(k+1)) + F_j (U_(j-1)^k) - G_j (U_(j-1)^k). $ <parareal-update>
All fine solves on the right now have known initial data. The new coarse values still pass from left to right.

#figure(placement: none, {
  let cell(done) = block(width: 17mm, height: 5.4mm, fill: if done {navy} else {rgb("#F1EBDD")},
    align(center+horizon, text(size: 9pt, fill: if done {white} else {black}, if done [Fine] else [Update])))
  set text(size: 10pt)
  grid(columns: (auto, ..(17mm,)*5), align: center+horizon, gutter: 1.1mm,
    [*Pass*], ..range(5).map(j => $T_#j$),
    ..range(5).map(k => ([#k], ..range(5).map(j => cell(j <= k)))).flatten())
}, caption: [Parareal on four slices. The dark entries agree with consecutive fine solves for any deterministic propagators. Only the light entries need another update. Agreement can extend farther when the coarse prediction is accurate.]) <parareal-prefix>

#proposition[With deterministic propagators in exact arithmetic, the first $k$ slices of #name("Parareal") agree with the consecutive fine solution after $k$ corrections, for $0 ⩽ k ⩽ J$. Thus $J$ corrections suffice.]

#proof[Initially only the value at $T_0$ is guaranteed. Suppose pass $k$ agrees through $T_k$. Begin pass $k+1$ with the same initial value. At each successive boundary $j ⩽ k+1$ the new input is already $Y_(j-1)$ by the march from the left. The old input is also $Y_(j-1)$ since $j-1 ⩽ k$. The coarse terms in @parareal-update cancel, leaving $F_j (Y_(j-1))=Y_j$. This proves the next row of @parareal-prefix and hence the claim.]

The call #name("parareal!") copies the first newly settled fine value directly, avoiding a subtraction and addition. It records the largest absolute change over the boundaries at each pass. This change need not decrease monotonically. A tolerance on it can stop the iteration early. Even a zero change leaves the discretisation error of the fine solves, each of which starts afresh on its own slice.

*Add the contributions of the force.* Suppose $N(u,t)=g(t)$. The method #name("ParaExp") of Gander and Güttel #source(<Gander2013>, supplement: [formulas (2.1) to (2.3)]) starts every local problem at zero. Write $E(a)=exp(a L)$. Multiplying $v_j'=L v_j+g$ by $E(-t)$ and integrating gives its endpoint
$ b_j = v_j (T_j) = integral_(T_(j-1))^(T_j) E(T_j-τ)g(τ) dif τ. $
The full solution on this slice adds $E(T_j-T_(j-1))u(T_(j-1))$ to $b_j$. Substitution back to the start and the law $E(a)E(b)=E(a+b)$ give
$ u(T_J) = E(T_J-T_0)u_0 + sum_(j=1)^J E(T_J-T_j)b_j. $ <paraexp-sum>
Both the zero-start solves and the subsequent transports can run independently within each group. The call #name("paraexp!") adds the transported contributions in chronological order. Intermediate states use the one-slice recurrence.

*Exactly which errors arrive?* With exact transports and initial data, write $b_j+δ_j$ for each computed endpoint. Subtract @paraexp-sum term by term. At every boundary $T_m$ the error and its triangle bound are
$ e_m = sum_(j=1)^m E(T_m-T_j) δ_j, quad norm(e_m) ⩽ sum_(j=1)^m norm(E(T_m-T_j)) norm(δ_j). $
A decaying mode attenuates early errors, while a rotation preserves their magnitudes. For an approximate transport $tilde(E)_j$ to $T_m$, add $(tilde(E)_0-E(T_m-T_0))u_0$ and $sum_(j=1)^m (tilde(E)_j-E(T_m-T_j))(b_j+δ_j)$ to the exact error formula.

A state-dependent force breaks the derivation. Even $N(u,t)=u$ leaves all zero-start solves at zero and loses the growth of a nonzero initial value. At the start, midpoint and end of every slice, the method compares the rates for zero, the initial state and a nonuniform trial state. A discrepancy rules out superposition. Agreement at finitely many points cannot establish independence. Put a constant linear dependence in $L$ or choose Parareal.

== How can one shifted matrix give several orders? <laguerre-methods>

A rapidly damped mode can follow a slowly moving equilibrium. A useful method must remove the initial transient and still follow that motion. The Laguerre method of Deeb, Dutykh and Parezanović #source(<Deeb2026Laguerre>) uses a single Helmholtz operator for the whole step. For the earlier linear recurrence see Mancuso and Ubertini #source(<Mancuso2002>, supplement: [formulas (31) and (36)]).

*Two polynomial bases.* Use $L_k$ for the ordinary Laguerre polynomial, distinguished by its index from the linear operator $L$. For a positive dimensionless filter $γ$, define
$ B_k (s)=(-γ)^k L_k (s\/γ), quad T_k (s)=(-γ)^k L_k^((-1)) (s\/γ). $
The first three time modes are $1,s,s^2\/2-γ s$. The finite formula
$ L_k^((α)) (x) = sum_(j=0)^k binom(k+α,k-j) (-x)^j/j! $
gives $L_k^((-1))=L_k-L_(k-1)$ for $k ⩾ 1$ by Pascal's identity. Differentiation lowers $j$ by one and gives $-L_(k-1)$ for the derivative of $L_k^((-1))$. Consequently
$ T_0=1, quad T_k (0)=0, quad T_k=B_k+γ B_(k-1), quad T'_k=B_(k-1) quad (k ⩾ 1). $ <lag-bases>
In particular the force and the derivative of the trajectory belong in the $B$ basis.

*One factorisation.* Set $U(s)=sum_(k=0)^n T_k (s) X_k$ with $X_0=u(t)$. In $U'=h L U+h N(U,t+s h)$ match the coefficients of $B_0,…,B_(n-1)$. If $b_m$ denotes the corresponding coefficient of the force, @lag-bases gives $X_k=h L(X_(k-1)+γ X_k)+h b_(k-1)$. Thus
$ (I-γ h L) X_k=h L X_(k-1)+h b_(k-1), quad u^+=sum_(k=0)^n T_k (1) X_k. $ <lag-solve>
With zero force, #name("LaguerreStep") takes $n$ solves. All use the same matrix. With two modes the answer is $X_0+X_1+(1\/2-γ)X_2$. Dropping $-γ$ would leave the extra $γ h^2 L^2 X_0$ from the first solve, spoiling second order.

*Where the force is needed.* The ordinary Laguerre polynomials are orthonormal with weight $e^(-x)$ on the positive half-line #cite(<Davis1984>, form: "normal", supplement: [p. 39]). Substitute $s=γ x$, multiply the expansion of the force by $L_m (x)$ and integrate with that weight. Orthogonality cancels every other coefficient, so the projection is
$ b_m = (-γ)^(-m) integral_0^∞ e^(-x) L_m (x) N(U(γ x),t+γ h x) dif x. $ <lag-projection>
Only the projected expansion uses the half-line. The step still ends at $s=1$. The quadrature replaces the integral by the weighted sum at the $2n$ zeros of $L_(2n)$. Polynomial division by $L_(2n)$ leaves a remainder of degree below $2n$ and, through degree $4n-1$, a quotient of degree below $2n$. Interpolatory weights integrate the remainder, while the product with the quotient vanishes at the nodes and has zero integral by orthogonality. A constant-coefficient cubic force has degree at most $3n$ on $U$. Multiplication by $L_m$ raises it to at most $4n-1$, so both quadratic and cubic projections are exact.

Some samples have $γ x>1$. For example, at order one with $γ=1$ the two nodes are $2±sqrt(2)$. Data ending at $t+h$ cannot supply the second sample. For a nonpolynomial force the finite sum defines a quadrature approximation, and the integral itself requires integrability. Check that the extrapolated states and times lie in the domain of the force.

*How many passes?* Begin with the homogeneous modes. On each pass project the force of the preceding curve, then solve @lag-solve in increasing order. The default is six passes. The optional `tol` stops when the largest absolute change among the modes is at most that value. For $n ⩾ 2$ the estimate $T_n (1) X_n$ is the last summand. A small summand need not mean that the nonlinear iteration has converged.

#proposition[For fixed $n,γ,L$ and a smooth force near the initial point, at least $n$ full nonlinear passes give local error $O(h^(n+1))$ as $h$ tends to zero. The estimate need not be uniform in stiffness.]

#proof[Compare with the degree-$n$ Taylor curve $V(s)=sum_(j=0)^n u_j h^j s^j$ from @jet-step. At the fixed quadrature nodes, its derivative differs from $h F(V,t+h s)$ by $O(h^(n+1))$, since all coefficients through $h^n$ agree. Projection is a fixed finite linear combination, so the same bound holds for each projected residual. The derivative and linear term are polynomials of degrees at most $n-1$ and $n$. Their projections are exact, so the modes of $V$ satisfy @lag-solve with that residual.

The triangular system for the unknown modes is the identity at $h=0$, hence has bounded inverse for small $h$. The homogeneous predictor omits a bounded force multiplied by $h$, so its distance from the modes of $V$ is $O(h)$. Evaluation and projection have fixed norms, and the force is locally Lipschitz. Thus if the previous distance is $e$, the next is at most $C abs(h)e+C' abs(h)^(n+1)$ with constants independent of small $h$. Induction gives $O(h^(n+1))$ after $n$ passes. Evaluation at one is bounded, and the Taylor remainder there has the same order.]

*Does rapid decay survive?* On $u'=λ u$ set $z=h λ$ and $w=-γ z\/(1-γ z)$. Each solve multiplies the preceding mode by $z\/(1-γ z)$. The amplification factor is
$ R_n (z)=sum_(k=0)^n L_k^((-1)) (1\/γ) w^k, quad R_n (∞)=L_n (1\/γ). $ <lag-amplification>
Indeed $w$ tends to one and the polynomial differences telescope. This is the stiff limit in Causley, Cho, Christlieb and Seal #cite(<Causley2016>, form: "normal", supplement: [p. 1642, formula (26)]). A zero of $L_n$ gives decay at infinity. Stability at finite frequencies is a separate requirement.

For $abs(w)<1$, sum the finite formula for $L_k^((-1)) (x)$ over $k$. For $j ⩾ 1$ the coefficient of $(-x)^j\/j!$ is $sum_(k=j)^∞ binom(k-1,j-1)w^k=w^j\/(1-w)^j$, by the binomial series. Summing over $j$ gives $exp(-x w\/(1-w))$. At $x=1\/γ$ this is $e^z$, so truncation changes only terms of degree above $n$ in $z$ near zero. Multiplication by $Q_n (z)=(1-γ z)^n$ clears the denominators. The numerator is a polynomial of degree at most $n$, so matching through degree $n$ determines it completely,
$ P_n (z)=sum_(j=0)^n a_j z^j, quad a_j=sum_(l=0)^j binom(n,l) (-γ)^l/(j-l)!, quad R_n=P_n\/Q_n. $ <lag-numerator>
The last coefficient is $a_n=(-γ)^n L_n (1\/γ)$. At a filter root it vanishes. The only possible pole is $1\/γ>0$. A bound $abs(R_n (i y)) ⩽ 1$ for real $y$ therefore suffices for A-stability. Indeed on a sufficiently large left semicircle the modulus is below one by decay at infinity. The maximum modulus principle bounds the analytic function on the enclosed half-disc. Enlarging the radius covers the closed left half-plane. Together with decay this gives L-stability.

=== Which of the three zeros is safe? <laguerre-correction>

The stiff-decay choice in Causley, Cho, Christlieb and Seal #cite(<Causley2016>, form: "normal", supplement: [Theorem~6(3), Fig.~1(b) and Table~1, pp. 1642–1644]) takes $β^2=1\/γ$ equal to the smallest zero of $L_n$. The stated L-stability for three terms fails close to the origin on the imaginary axis. The distinction between a zero and its reciprocal matters here.

#theorem[Let $x_1<x_2<x_3$ be the zeros of $L_3$. For $γ=1\/x_1$ and $γ=1\/x_3$ the method has stiff decay but $abs(R_3 (i\/5))>1$. For $γ=1\/x_2$ the method is A-stable and L-stable.] <three-mode-filter>

#proof[*Locate the filters.* The equation $L_3 (1\/γ)=0$ is equivalent to
$ C(γ)=6γ^3-18γ^2+9γ-1=0. $
At the endpoints of $(2.405,2.406)$, $(0.435,0.436)$ and $(0.158,0.159)$, in that order, the pairs of values of $10^9 C$ are
$ (-3969250,22588496), quad (2827250,-436864), quad (-3686128,60074). $
The changes of sign give three roots in disjoint intervals. A cubic has no others. The intervals are in decreasing order, hence correspond to $x_1,x_2,x_3$ respectively.

*Find the sign that matters.* Write $a=1-3γ$ and $b=1\/2-3γ+3γ^2$. Since $a_3=0$, @lag-numerator gives $P_3 (i y)=1-b y^2+i a y$. Therefore
$ abs(Q_3 (i y))^2 - abs(P_3 (i y))^2
  &= (1+γ^2 y^2)^3-(1-b y^2)^2-a^2 y^2 \
  &= y^4 (3γ^4-b^2+γ^6 y^2). $ <lag-cubic-test>
The quadratic term cancels because $a^2-2b=3γ^2$. The denominator never vanishes for real $y$.

*Test the outer intervals.* On $l<γ<r$ the number $b$ lies between $1\/2-3r+3l^2$ and $1\/2-3l+3r^2$. The lower bounds on the first and third intervals are $10.634075$ and $0.097892$. With $y=1\/5$, the factor in parentheses in @lag-cubic-test is bounded above in the two cases by
$ 3(2.406)^4 - (10.634075)^2 + (2.406)^6\/25 &< -4, \
  3(0.159)^4 - (0.097892)^2 + (0.159)^6\/25 &< -0.007. $
Both inequalities are rational. Thus both moduli exceed one. In particular $x_1≈0.41577$ gives $abs(R_3 (i\/5))≈1.00216$.

*Test the middle interval.* Here $-0.240325 < b < -0.234712$, whence $3γ^4-b^2>3(0.435)^4-(0.240325)^2>0.049$. The right side of @lag-cubic-test is nonnegative for every real $y$ and positive away from zero. The half-disc argument gives A-stability and @lag-amplification gives stiff decay. The middle zero is $x_2≈2.29428$.]

=== How are the other filters selected? <laguerre-filters>

The same test works for all six default orders. In @filter-bounds the index counts zeros of $L_n$ from the smallest upwards. The corresponding values of $γ$ run in the opposite direction. An explicitly supplied `gamma` overrides this choice and is required above order six.

#figure(kind: table, placement: none, {
  set text(size: 9.5pt)
  table(columns: (auto, auto, auto, auto), align: (right, right, left, right), inset: (x: 5pt, y: 4pt),
    table.header([$n$], [*Index*], [*Left endpoints in millionths*], [*Lower bounds*]),
    [1], [1], [Exact value one], [10000000],
    [2], [2], [1707106, *292893*], [73592],
    [3], [2], [2405149, *435866*, 158983], [517923, 68567],
    [4], [2], [3100316, *572816*, 220428, 106438], [846848, 115910],
    [5], [3], [3794197, 707512, *278053*, 141127, 79108], [10588, 477, 27],
    [6], [3], [4487391, 841090, *334142*, 173155, 101652, 62566], [7987, 529, 19])
}, caption: [Exact intervals for the reciprocal zeros $γ$. Each integer $m$ in the third column gives the interval from $m\/10^6$ to $(m+1)\/10^6$. Bold type selects the default. The final column bounds $10^7 d_r$ from below in increasing order of $r$, starting at $floor(n\/2)+1$.]) <filter-bounds>

#proposition[The selected indices $(1,2,2,2,3,3)$ give A-stability and L-stability for orders one through six on the scalar linear equation.]

#proof[At order one $R_1 (z)=1\/(1-z)$, so the squared modulus difference is $y^2$. For each remaining row substitute the two endpoints of the $j$th interval into $a_n$ of @lag-numerator. The signs from left to right are $(-1)^(n-j)$ and $(-1)^(n-j+1)$. These integer sign tests can be made by evaluating $sum_(l=0)^n binom(n,l)(-m)^l 10^(6(n-l)) n!\/(n-l)!$ at $m$ and $m+1$. The disjoint intervals thus contain all $n$ roots.

Expand $abs(Q_n (i y))^2-abs(P_n (i y))^2$ in powers of $y^2$. Terms of degree through $n$ in $y$ vanish since $R_n (z)=e^z+O(z^(n+1))$ and $e^(i y)e^(-i y)=1$. For $2r>n$ the coefficient of $y^(2r)$ is
$ d_r=binom(n,r) γ^(2r) - sum_(j=max(0,2r-n+1))^min(2r,n-1) (-1)^(j+r) a_j a_(2r-j). $
An empty sum is zero. The sign comes from $i^j (-i)^(2r-j)=(-1)^(j+r)$.

Here is the arithmetic for the final column. On the selected interval $[l,b]$ bound each monomial in $a_j$ by its two endpoint values and add the lower and upper bounds separately. For each signed product in the sum subtract the largest of the four signed endpoint products of the resulting intervals. Start from $binom(n,r) l^(2r)$, multiply the result by $10^7$ and round down. For instance, at order two only $d_2=γ^4$ remains and $floor(10^7 (292893\/10^6)^4)=73592$. Every bound in the table is positive. The imaginary-axis inequality, the pole location and the vanishing stiff limit now give the claim.]

*Following a moving equilibrium.* Take $u'=-10^6(u-cos t)-sin t$ from $u(0)=1$. Subtracting $cos t$ gives a homogeneous decay with zero initial value, so $u=cos t$. Use $L=-10^6$ and prescribe $10^6 cos t-sin t$ as the force. In @lag-stiff-example the initial transient is absent and only the motion of the equilibrium tests the method. Even on the finest grid $abs(h L)>1900$. For a step that overlooks the motion within the interval, rapid damping can leave an appreciable error.

#figure(kind: table, placement: none, {
  set text(size: 10pt)
  table(columns: (auto, auto, auto, auto, auto, auto), align: right, inset: (x: 6pt, y: 4pt),
    table.header([*Modes*], [$e_32$], [$e_64$], [$e_128$], [$p_32$], [$p_64$]),
    [1], [$2.95 times 10^(-5)$], [$7.39 times 10^(-6)$], [$1.85 times 10^(-6)$], [2.00], [2.00],
    [2], [$4.75 times 10^(-9)$], [$5.95 times 10^(-10)$], [$7.43 times 10^(-11)$], [3.00], [3.00],
    [3], [$9.33 times 10^(-11)$], [$5.83 times 10^(-12)$], [$3.64 times 10^(-13)$], [4.00], [4.00],
    [4], [$2.06 times 10^(-13)$], [$6.28 times 10^(-15)$], [$1.94 times 10^(-16)$], [5.03], [5.02],
    [5], [$1.17 times 10^(-16)$], [$1.83 times 10^(-18)$], [$2.86 times 10^(-20)$], [6.00], [6.00],
    [6], [$1.55 times 10^(-19)$], [$1.19 times 10^(-21)$], [$9.26 times 10^(-24)$], [7.02], [7.01])
}, caption: [Following $cos t$ under strong damping. The absolute endpoint error $e_M$ is measured at $t=1\/4$ after $M$ equal steps, with the default filters, six sweeps and 512-bit arithmetic. The observed orders $p_M=log_2 (e_M\/e_(2M))$ use unrounded errors.]) <lag-stiff-example>

With four modes, halving the step reduces the error roughly thirty-twofold. All six choices gain about one order on these data over this range of steps. This observation does not give a higher order for a general force. Compare the forced solution at two step lengths even after choosing a filter that damps every free mode.
