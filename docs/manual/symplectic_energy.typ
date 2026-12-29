// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#let source = cite.with(form: "normal")

= Symplectic, multi-symplectic and energy-stable methods <symplectic-energy>

What should survive a long calculation of a wave? A small error in one step says little about the effect of a small loss repeated over thousands of periods. For a Hamiltonian wave one may want to preserve the signed area that two small perturbations span in phase space. For a field derived from a variational principle one can ask how that area passes through the sides of a space–time cell. For a stiff gradient flow the question is whether a step can create energy.

Take a single mode of unit frequency, $q' = p$, $p' = -q$, starting at $(1,0)$. Its energy is $E=(q^2+p^2)\/2$. The exact point travels clockwise on the unit circle. Take two deliberately long steps of length one. The fractions in @geometric-mode come from the formulas below, with no rounding.

#figure(kind:table, placement:none, {
  set text(size:9.5pt)
  set par(justify:false)
  table(columns:(1fr,auto,auto,auto), align:(left,center,center,right), inset:(x:5pt,y:4pt),
    table.header([*Method*], [*First point*], [*Second point*], [*Ratio* $E_2\/E_0$]),
    [Velocity Störmer–Verlet], [$(1\/2,-3\/4)$], [$(-1\/2,-3\/4)$], [$13\/16$],
    [Implicit midpoint], [$(3\/5,-4\/5)$], [$(-7\/25,-24\/25)$], [$1$],
    [Backward difference (BDF2) after midpoint], [$(3\/5,-4\/5)$], [$(-11\/65,-62\/65)$], [$61\/65$],
  )
},caption:[Two unit steps on the same dimensionless oscillator. All three methods have order two. The first two preserve phase area. The last two agree after one step and then disagree about the amplitude.]) <geometric-mode>

Even the point on the circle has the wrong phase. Its first turn is $2 arctan(1\/2)$ radians, short of one radian. The longer run in @mode-paths shows the accumulated error. Check phase by shortening the step, and choose the conservation test separately. For a first calculation read @canonical-sweeps and the discussion of bounded energy below it. The derivations of higher orders can wait. For coupled rates see @gauss-legendre-rk, for the cell see @multisymplectic-box and for the three energy diagnostics see @energy-stable.

#let orbit(kind, colour) = {
  let unit = 18mm
  let x(q) = 22mm + unit * q
  let y(p) = 23mm - unit * p
  let point(q,p) = (x(q),y(p))
  let segment(a,b,pen) = place(top+left,line(start:a,end:b,stroke:pen))
  let slate = rgb("5c6670")
  let axis = 0.4pt+rgb("c7cdd4")
  box(width:46mm,height:44mm,{
    segment(point(-1.1,0),point(1.1,0),axis)
    segment(point(0,-1.1),point(0,1.1),axis)
    place(top+left,dx:x(1.14),dy:y(0.08),[$q$])
    place(top+left,dx:x(-0.06),dy:0pt,[$p$])
    place(top+left,dx:x(-1),dy:y(1),circle(radius:unit,stroke:(paint:slate,thickness:0.8pt,dash:"dashed")))
    let (q,p) = (1,0)
    let (v,w) = (q,p)
    for n in range(24) {
      let (a,b) = (4*q - v,4*p - w)
      let (u,r) = if kind == "verlet" {
        (q/2+p,p/2 - 3*q/4)
      } else if kind == "midpoint" or n == 0 {
        ((3*q+4*p)/5,(3*p - 4*q)/5)
      } else {
        ((3*a+2*b)/13,(3*b - 2*a)/13)
      }
      segment(point(q,p),point(u,r),0.5pt+colour)
      place(top+left,dx:x(q) - 0.5mm,dy:y(p) - 0.5mm,circle(radius:0.5mm,fill:white,stroke:0.55pt+colour))
      (v,w) = (q,p)
      (q,p) = (u,r)
    }
    place(top+left,dx:x(q) - 1mm,dy:y(p) - 1mm,circle(radius:1mm,fill:colour))
    let (a,b) = (x(calc.cos(24)),y(-calc.sin(24)))
    for d in (-1mm,1mm) {
      segment((a - 1mm,b - d),(a+1mm,b+d),1pt+slate)
    }
  })
}

#figure(placement:none,{
  set text(size:9pt)
  grid(columns:3,align:center,column-gutter:4mm,row-gutter:2mm,
    [*Velocity Störmer–Verlet*], [*Implicit midpoint*], [*BDF2 after midpoint*],
    orbit("verlet",navy), orbit("midpoint",rgb("8e2a3f")), orbit("bdf",rgb("007f86")))
},caption:[The oscillator in @geometric-mode after 24 unit steps. The dashed unit circle is the exact orbit, the cross its endpoint and the solid dot the numerical endpoint. Straight lines join successive samples. The first orbit repeats after six steps, the second stays on the circle and the third spirals inwards.]) <mode-paths>

== Canonical symplectic splittings <symplectic-splittings>

Let $q,p ∈ RR^d$ be canonical positions and momenta. On two perturbations $U,V$ the form $Ω = dif q ∧ dif p = sum_i dif q_i ∧ dif p_i$ measures $U_q^⊤ V_p - U_p^⊤ V_q$. In one degree of freedom this is the signed area of the little parallelogram they span. A symplectic step preserves this number for every pair of perturbations transported by the derivative of the step. The fixed-step family #name("SymplecticMethod") includes the following splittings and the Gauss rules.

For $H(q,p) = T(p)+V(q)$, Hamilton's equations split into two exact motions. In a drift the momentum is fixed. In a kick the position is fixed. Denote them by
$ D_a (q,p) = (q + a ∇T(p), p), quad K_a (q,p) = (q,p - a ∇V(q)). $ <drift-kick>
Supply the two rates in this order to #name("PartitionedProblem") as `dq!(out,q,p,t)` and `dp!(out,q,p,t)`. Each fills its output without changing the inputs. The state is a pair such as `(q = [1.0], p = [0.0])`. For time-dependent rates a drift reads the momentum clock and advances the position clock. A kick reads the position clock and advances the momentum clock. Both clocks begin at the step time. In the velocity variant the two kicks read $t$ and $t+h$, and the drift between them reads $t+h\/2$.

#figure(kind:table,placement:none,{
  set text(size:9.5pt)
  set par(justify:false)
  table(columns:(auto,auto,1fr,auto), align:(left,left,center,right), inset:(x:5pt,y:4pt),
    table.header([*Method*], [*Option*], [*First to last*], [*Order*]),
    [#name("SymplecticEuler")], [`order = :qp`], [$D_h , K_h$], [One],
    [Symplectic Euler], [`order = :pq`], [$K_h , D_h$], [One],
    [#name("StormerVerlet")], [`variant = :velocity`], [$K_(h\/2), D_h , K_(h\/2)$], [Two],
    [Störmer–Verlet], [`variant = :position`], [$D_(h\/2), K_h , D_(h\/2)$], [Two],
  )
},caption:[Read each row from left to right, using the value just updated. The first option of each pair is the default. The oscillator in @geometric-mode first receives a half kick, so its momentum is already $-1\/2$ when it drifts.]) <canonical-sweeps>

The two Euler rules are the separable cases of the partitioned formulas in #cite(<Hairer2002>, supplement:[p. 4]). The two staggerings of Störmer–Verlet appear in #cite(<Hairer2003>, supplement:[p. 401]). The proof uses the symmetry of the second derivatives, as in #cite(<Leimkuhler2004>, supplement:[p. 75]).

#proposition[For twice continuously differentiable $T,V$, every row of @canonical-sweeps satisfies $dif q^1 ∧ dif p^1 = dif q^0 ∧ dif p^0$ for any prescribed step length.]

#proof[The drift adds $a sum_(i,j) T_(p_i p_j) dif p_j ∧ dif p_i$ to the form. Its diagonal vanishes and its other terms cancel in pairs. The kick adds $-a sum_(i,j) V_(q_i q_j) dif q_i ∧ dif q_j$, which vanishes for the same reason. Each individual motion therefore preserves the form on the perturbations it receives. Applying this equality successively proves all four assertions.]

Each sweep has the right first derivative at $h=0$. On the oscillator the Euler sweeps miss a diagonal term $-h^2\/2$. The last two rows read the same in reverse and changing the sign of $h$ inverts them. For a consistent symmetric step $S_h (y) = y + h f(y) + h^2 g(y) + O(h^3)$, expanding $f(S_h (y))=f(y)+h f'(y)f(y)+O(h^2)$ gives $S_(-h) S_h (y)=y+h^2(2g-f'f)+O(h^3)$. The left side is $y$, hence $g=f'f\/2$ as in the exact Taylor expansion. The oscillator already has a cubic term in $sin h$ that the full drift in the velocity variant misses, and exchanging the coordinates gives the same test for the position variant.

*When does energy stay close?* The velocity variant for the oscillator has matrix
$ P_h = mat(1-h^2\/2,h; -h(1-h^2\/4),1-h^2\/2). $
Put $d_h = 1-h^2\/4$. The identity $(1-h^2\/2)^2+h^2 d_h=1$ gives $P_h^⊤ "diag"(d_h,1) P_h = "diag"(d_h,1)$. For $0<h<2$ the orbit from $(1,0)$ lies on $d_h q^2+p^2=d_h$. Hence $d_h ⩽ E_n\/E_0 ⩽ 1$ for every $n$. Above two the eigenvalues are real reciprocals, one outside the unit circle. Area preservation alone cannot keep the motion bounded.

Backward error analysis explains the more general observation. For an autonomous analytic Hamiltonian and a symplectic method of order $r$, the formal modified equation is Hamiltonian. Under the analyticity bounds and compact orbit hypothesis of #cite(<Hairer2002>, supplement:[Theorems IX.3.1 and IX.8.1]), truncation at an order proportional to $1\/h$ gives a nearby Hamiltonian $tilde(H) = H + O(h^r)$ with exponentially small error per step. Summing that error and comparing the two Hamiltonians at both ends bounds the change in $H$ by $O(h^r)$ even for $n h ⩽ exp(c\/h)$ with a sufficiently small $c>0$. This argument uses the same sufficiently small step throughout. Changing $h$ changes the nearby Hamiltonian. Refining the spatial grid can also change the admissible step.

*Which flows can be composed?* The alternative #name("SplitProblem") takes at least two exact subflows `flow!(u,t,h)` acting in place for signed durations. Only the first advances the clock. The others act at the supplied time, as in the extended system of #cite(<McLachlan2002>, supplement:[pp. 348–349]). Euler visits the list forwards or backwards. The default Störmer–Verlet sweep visits each flow for half a step, except the last for a full step, then retraces the half steps. The position variant reverses the list first. These are symplectic maps when each subflow is symplectic in the same form. An approximate subflow can spoil the order or the symmetry.

For a mixed Hamiltonian, the two separate updates in @drift-kick generally cease to be exact. For instance $H=q p$ gives $q'=q$, $p'=-p$. Updating each explicitly once multiplies area by $(1+h)(1-h)$. Unless suitable exact subflows are known, give both full rates to the collocation method of @gauss-legendre-rk.


=== How do backward steps raise the order?

Let $S_h$ denote the symmetric second-order sweep. A sequence of steps of lengths $w_j h$ is symmetric if the weights read the same in both directions. Consistency requires $sum_j w_j = 1$. To compare the sweeps, let each act on a smooth observable $a$ by $a ↦ a(S_h (y))$. Even a nonlinear step now acts linearly on observables. Form its logarithm by the power series for $log(I+X)$ with $X$ the change of this operator from the identity. Only odd powers remain because $S_(-h)=S_h^(-1)$. Write it as
$ log S_h = h A + h^3 B + h^5 C + O(h^7), $
where $A a=∇a ⋅ f$ differentiates along the full vector field. The operators $B,C$ measure the cubic and fifth-degree departures from the exact logarithm $h A$. The cubic errors in a product add with coefficient $sum_j w_j^3$. For the triple $(w,1-2w,w)$ cancellation gives $2w^3+(1-2w)^3=0$. Taking the real cube root gives
$ w=1/(2-root(3,2)), quad 1-2w=-root(3,2) w. $
Symmetry removes the fourth power in the logarithm. This is the triple jump #name("Yoshida4") of #cite(<Yoshida1990>, supplement:[p. 265]).

To see what order six costs, put $l_j = sum_(k<j) w_k$ and $m_j = l_j + w_j\/2$. Through degree five only one insertion of $B$ or $C$ can occur in the product. Expanding an exponential with one insertion gives
$ (dif)/(dif ε) e^(X+ε Y) |_(ε=0) = integral_0^1 e^(t X) Y e^((1-t) X) dif t . $
Indeed, the coefficient of $X^a Y X^b$ on either side is $1\/(a+b+1)!$, by integrating the powers of $t$ and $1-t$ by parts. Remove the exact exponential $e^(h A)$ on the right of the product. The term in $C$ now contributes $h^5 C sum_j w_j^5$ through degree five. The term in $B$ contributes
$ h^3 sum_j w_j^3 integral_0^1 e^(h(l_j+t w_j) A) B e^(-h(l_j+t w_j) A) dif t . $
The coefficients of the constant, linear and quadratic terms in this conjugation multiply $B$, $[A,B]$ and $[A,[A,B]]\/2$, where $[X,Y]=X Y-Y X$. Their moments are $1$, $m_j$ and $m_j^2+w_j^2\/12$. Reflection replaces $m_j$ by $1-m_j$, so the weighted first moment is half the weighted zeroth. After cancelling the fifth powers the remaining equations are precisely
$ sum_j w_j^3 = 0, quad sum_j w_j^5 = 0, quad sum_j w_j^3 m_j^2 = 0. $ <yoshida-moments>
These make the logarithm exact through degree five, and symmetry removes degree six. They agree with #cite(<Hairer2002>, supplement:[Example V.3.5]). For seven weights take $(c,b,a,1-2(a+b+c),a,b,c)$. The three equations now determine three unknowns. The three choices in #name("Yoshida6") select the solutions in @yoshida-roots.

#figure(kind:table,placement:none,{
  set text(size:9pt)
  table(columns:5, align:(left,right,right,right,right), inset:(x:5pt,y:3pt),
    table.header([*Solution*], [$a$], [$b$], [$c$], [*Centre*]),
    [`:A`], [−1.177679984179], [0.235573213359], [0.784513610478], [1.315186320684],
    [`:B`], [−2.132285222001], [0.004260681871], [1.439848167977], [2.376352744308],
    [`:C`], [0.001528862284], [−2.144035316305], [1.447782562399], [2.389447783244],
  )
},caption:[The seven sweeps begin and end with $c$. The entries show rounded roots of @yoshida-moments. Newton iteration starts from the first table on p. 267 of #cite(<Yoshida1990>, form:"prose"). The default `solution = :A` has the smallest backward step.]) <yoshida-roots>

The adjacent half motions of the same flow at a join can be combined. The three and seven sweeps thus cost seven and fifteen calls for two flows. Negative durations are essential here because positive cubes cannot cancel. A diffusion problem may have no usable backward flow. For another symmetric one-step rule use #name("SymmetricComposition") as `SymmetricComposition(base, weights; order = r)`. The constructor checks a finite palindrome of unit sum and a positive even order. The order conditions and the symmetry of the chosen base are the caller's responsibility. Symplecticity passes from a symplectic base to the product.

=== How do independent drift and kick lengths help?

Varying the two lists separately gives more freedom to minimise leading errors. The library takes the general partitioned Runge–Kutta pair $S_6,S_10$ of #cite(<Blanes2002>, supplement:[pp. 316 and 318, second table]). Their paper also gives special Runge–Kutta–Nyström formulas for second-order equations. The general pair also applies to $q''=-∇V(q)$ with $T(p)=p^⊤ p\/2$. In this paragraph $A$ and $B$ differentiate along the two separate flows. With $m=6$ or $10$ kicks the product is
$ e^(a_1 h A) e^(b_1 h B) e^(a_2 h A) dots e^(b_m h B) e^(a_(m+1) h A). $
Both lists are palindromes of unit sum. For $k=m\/2$ set $a_(k+1)=1-2 sum_(j=1)^k a_j$ and $b_k = 1\/2-sum_(j=1)^(k-1) b_j$ before reflection. The first flow of a supplied list plays the role of the drift. Each kick splits the remaining flows recursively by the same rule, increasing the work by about a factor $m$ per extra flow.

#figure(kind:table,placement:none,{
  set text(size:9pt)
  table(columns:5,align:right,inset:(x:5pt,y:3pt),
    table.header([*Pair*], [#name("BlanesMoan4") $a_j$], [$b_j$], [#name("BlanesMoan6") $a_j$], [$b_j$]),
    [First], [0.0792036964311957], [0.209515106613362], [0.0502627644003922], [0.148816447901042],
    [Second], [0.353172906049774], [−0.143851773179818], [0.413514300428344], [−0.132385865767784],
    [Third], [−0.0420650803577195], [By sum], [0.0450798897943977], [0.067307604692185],
    [Fourth], [By sum], [], [−0.188054853819569], [0.432666402578175],
    [Fifth], [], [], [0.541960678450780], [By sum],
    [Sixth], [], [], [By sum], [],
  )
},caption:[Published starting values for the two products. Each row gives a drift and the following kick. Reflection gives thirteen calls at order four and twenty-one at order six.]) <bm-products>

Here is how to reconstruct the order equations for @bm-products. Every choice of terms from the exponential factors gives a string of differentiations, called a word. For example, taking two drift factors before a kick gives the word `AAB`. A word $W$ of length $j$ in $A,B$ has coefficient $1\/j!$ in the degree $j$ term of $exp(h(A+B))$. Begin with coefficient one for the empty word and zero for the others. Appending $exp(h w X)$ replaces the coefficient of $W$ by
$ C_"new" (W) = sum_(W=U X^k, k ⩾ 0) C_"old" (U) w^k / k! . $
This sums over every possible final string of the letter $X$, including the empty string. Equate the resulting coefficients to $1\/j!$ for the words `AAB`, `ABB` at order four and also `AAAAB`, `AAABB`, `AABAB`, `AABBB`, `ABABB`, `ABBBB` at order six.

To see why these words suffice, the first unmatched degree in the product equals that in its logarithm. The logarithm contains only odd degrees and consists of nested brackets. For the latter fact, differentiate the product $P=e^Z$ with respect to $h$. The quantity $P' P^(-1)$ is a sum of conjugates of the generators. The insertion formula above writes it as $Z' + [Z,Z']\/2 + [Z,[Z,Z']]\/6 + dots$. Comparing degrees inductively expresses each coefficient of $Z$ in brackets.

Put $D=[A,B]$, $X=[A,D]$, $Y=[D,B]$. Degree three is spanned by $X,Y$. Degree four is spanned by $P_1=[A,X]$, $P_2=[A,Y]=[X,B]$, $P_3=[Y,B]$. Bracketing once more, or bracketing degree two with degree three, gives the spanning list
$ [A,P_1], quad [A,P_2], quad [X,D], quad [A,P_3], quad [D,Y], quad [P_3,B]. $
Indeed $[P_1,B]=[A,P_2]-[X,D]$ and $[P_2,B]=[A,P_3]+[D,Y]$ by expansion. With $A$ before $B$ the first words of the brackets in degrees three and five are exactly the listed words, in order, with coefficient one. Matching those coefficients successively therefore kills each error. At precisions above `Float64` the fourth-order calculation keeps the three supplied drifts fixed and refines the two kicks. The sixth-order calculation fixes only $a_1$ and refines the other eight entries. The order statements concern the roots of the equations. Rounded coefficients leave a small residual.


== Symplectic Gauss–Legendre collocation <gauss-legendre-rk>

How can a method preserve area when position and momentum must move together? The one-stage Gauss rule evaluates both rates at the midpoint of the chord. On the oscillator, writing $w=q+i p$, it gives
$ w^+ - w = -i h (w^+ + w) / 2, quad w^+ = (1-i h\/2)/(1+i h\/2) w . $
The multiplier has modulus one and gives the middle row of @geometric-mode. Higher Gauss rules improve the phase by fitting a polynomial through the step.

For #name("GaussLegendreRK") take $s ⩾ 1$ stages, two by default. Write the full rate as $f(y)$, adjoining $t'=1$ if necessary. Use scaled time $τ ∈ [0,1]$ and the $s$ roots $c_i$ of the shifted Legendre polynomial. The cardinal polynomials $ℓ_j$ have degree $s-1$ and $ℓ_j (c_i)=δ_(i j)$. Write
$ L_j (τ)=integral_0^τ ℓ_j (x) dif x, quad a_(i j)=L_j (c_i), quad b_j=L_j (1). $ <gauss-primitives>
The polynomial $U$ starts at $y$ and has derivative $h f(U(c_i))$ at each node. Interpolating that derivative and integrating gives the entire step
$ U(τ) = y + h sum_j L_j (τ) f(Y_j), quad Y_i=U(c_i), quad y^+ = U(1). $ <gauss-curve>
This is the collocation construction in #cite(<Hairer2002>, supplement:[pp. 31–34]), where the general order result is credited to Butcher. The library refines the Legendre roots by Newton iteration and reflects them about $1\/2$. A Gauss rule with $ceil(s\/2)$ points on each shortened interval has sufficient degree of exactness for the cardinal polynomials.

#proposition[For every $s ⩾ 1$, the solution of @gauss-curve continuous from $h=0$ has order $2s$ for sufficiently smooth rates on a fixed finite-dimensional problem. Its coefficients satisfy the Cooper–Sanz-Serna identity
$ b_i a_(i j) + b_j a_(j i) = b_i b_j . $ <cooper-gauss>
The exact step is symplectic on canonical Hamiltonian systems and preserves all quadratic first integrals.]

#proof[*Exactness of the quadrature.* Let $π(τ)=product_i (τ-c_i)$. This monic polynomial is proportional to the $s$th derivative of $τ^s (τ-1)^s$. Integrating by parts $s$ times against any polynomial of degree below $s$ gives zero, since the first $s-1$ derivatives and the function vanish at both ends. Orthogonality forces $s$ simple interior roots. Otherwise the product of the linear factors at just the interior sign changes would have degree below $s$ and its product with $π$ would have one sign and nonzero integral. Divide any polynomial of degree at most $2s-1$ by $π$. The multiple of $π$ integrates to zero and vanishes at the nodes. The remainder has degree below $s$, so its cardinal interpolant is exact. Thus the rule with weights $b_j$ integrates the whole polynomial.

*Order at the end of the step.* The equations for the $Y_i$ have identity Jacobian in the stage variables at $h=0$ when written with all terms on the left. The implicit function theorem gives a smooth local branch. Assume, for example, $f$ has $2s+2$ continuous derivatives on a neighbourhood of the exact trajectory. All the following finite Taylor expansions in $h$ then have uniform remainders on $0 ⩽ τ ⩽ 1$ and on compact subsets of that neighbourhood.

Let $I$ interpolate at the nodes, $g(τ)=f(U(τ))$ and $R=I g-g$. The coefficient of $h^k$ in $U$ is a polynomial of degree at most $k$ in $τ$. To prove this, start with $U|_(h=0)=y$. If the assertion holds through degree $k-1$ in $h$, the products in the Taylor expansion of $f(U)$ at order $k-1$ have total degree at most $k-1$ in $τ$. Interpolation either reproduces that polynomial or reduces its degree to at most $s-1$. Integration in $U'=h I g$ proves the assertion for $k$. Consequently the coefficient of $h^k$ in $R$ has degree at most $k$, vanishes at every node, and is identically zero for $k<s$.

Let $φ_t$ be the exact flow and $P(τ)=D φ_(h(1-τ)) (U(τ))$ its derivative in the initial state. Differentiate $φ_(h(1-τ)) (U(τ))$ along the curve. The flow property, differentiated in the starting time along an orbit, gives $D φ_t (v) f(v) = f(φ_t (v))$. Thus
$ U(1)-φ_h (y) = h integral_0^1 P(τ) R(τ) dif τ . $
For example a second-order time term in $P$ contains $h^2(1-τ)^2$, which is quadratic in $τ$ and of order two in $h$. Each factor $h(1-τ)$ raises the order in $h$ and the degree bound in $τ$ by one. The same degree count as for $g$ bounds the degree in $τ$ of its coefficient of $h^k$ by $k$. Each coefficient of $P R$ through $h^(2s-1)$ therefore has degree at most $2s-1$ and vanishes at the nodes. Exact quadrature makes all their integrals zero. Only the $O(h^(2s))$ remainder remains under the integral, giving local error $O(h^(2s+1))$.

The derivative of the step in $y$ is the identity plus $O(h)$ by @gauss-curve. With bounded derivatives, successive errors satisfy $e_(n+1) ⩽ (1+C h)e_n + C h^(2s+1)$. Summing the geometric progression from $e_0=0$ gives $O(h^(2s))$ on a fixed time interval. The order cannot be larger in general. On $y'=t^(2s)$ the step is quadrature, and $τ^(2s)-π(τ)^2$ has degree below $2s$. The exact integral exceeds the step on each interval by $h^(2s+1) integral_0^1 π(τ)^2 dif τ>0$.

*Area and quadratic integrals.* Integrate the derivative of $L_i L_j$ in @gauss-primitives. Both summands have degree at most $2s-1$. Integration by parts followed by exact quadrature gives
$ b_i b_j = integral_0^1 (ℓ_i L_j + L_i ℓ_j) dif τ
  = sum_k b_k (δ_(i k) a_(k j)+ δ_(j k) a_(k i)) = b_i a_(i j)+ b_j a_(j i). $
Let $u,v$ be initial variations, $u_i,v_i$ the stage variations, and $F_i=f'(Y_i)u_i$, $G_i=f'(Y_i)v_i$. The stage relations give $u_i=u+h sum_j a_(i j) F_j$ and the corresponding equation for $v_i$. Expand the form on $u^+=u+h sum_i b_i F_i$ and $v^+=v+h sum_i b_i G_i$. In the terms linear in $h$ replace $u,v$ by their expressions from stage $i$. Interchanging indices in one double sum gives
$ Ω(u^+,v^+) - Ω(u,v)
  &= h sum_i b_i (Ω(F_i,v_i)+Ω(u_i,G_i)) \
  &quad + h^2 sum_(i,j) (b_i b_j-b_i a_(i j)-b_j a_(j i)) Ω(F_i,G_j). $
The double sum vanishes by @cooper-gauss. For $J=mat(0,I;-I,0)$, $Ω(u,v)=u^⊤ J v$ and $f=J ∇H$. Symmetry of $H''$ gives $f'^⊤ J + J f'=0$, so the first sum vanishes too. Finally, for a quadratic first integral $Q$, the derivative of $Q(U(τ))$ has degree at most $2s-1$ and vanishes at each node by $∇Q ⋅ f = 0$. Exact quadrature again gives zero change.]

Cooper's criterion for quadratic invariants and the symplecticity results of Lasagni, Sanz-Serna and Suris are discussed in #cite(<Hairer2002>, supplement:[pp. 101 and 191–192]). An arbitrary nonlinear Hamiltonian need not be integrated exactly by a Gauss step.

=== What accuracy does the implicit solve need?

Use a `SemilinearProblem` with full rate $f=L y+N$ or a partitioned problem with both rates. The unknowns are the increments $Z_i=Y_i-y$, initially zero. The residual and its Newton correction are
$ R_i = h sum_j a_(i j) f(y+Z_j,t+c_j h)-Z_i, quad
  sum_j (δ_(i j) I-h a_(i j) f'_j) Δ Z_j=R_i . $
Here $f'_j$ is the full state derivative at stage $j$. The default `solver = :auto` starts with fixed-point corrections $R_i$, solving $(I-h a_(i i)L) Δ Z_i=R_i$ when there is a linear part. A paired mode couples two fields by a two-by-two linear matrix at one wave number. For diagonal or paired modes with $s>1$ and $abs(h)$ times the largest absolute linear entry at least one, it instead solves $I-h A ⊗ L$ per mode, of dimension $s$ or $2s$, with $A=(a_(i j))$.

If the residual retains at least three quarters of its previous size or more than half of `maxiter = 40` is needed, the automatic solver switches to coupled Newton iteration. A singular shift can also trigger a fresh Newton start. Select `:fixedpoint` to exclude the dense matrix or `:newton` to start with it. A supplied `jacobian` starts Newton and is incompatible with `:fixedpoint`. Supply a matrix, `jacobian(y,t)` or `jacobian(J,y,t)` for the full rate including $L$. Otherwise centred differences use real coordinates in component and column order, interleaving real and imaginary parts. For $d$ real coordinates the dense matrix has $(s d)^2$ entries.

The stopping threshold is `tol` times the largest of one and the magnitudes of the state and increments. The default is `16eps(T)` for real precision `T`. A small residual yields the ordinary weighted endpoint. For a stiff rate a fresh evaluation at $y+Z_i$ can magnify the last rounding error. A small correction therefore permits a second formula, $y^+=y+sum_i d_i Z_i$ with $A^⊤ d=b$ #source(<Hairer1996>, supplement:[pp. 118–119]). This system is invertible since a primitive of degree at most $s$ vanishing at zero and all $s$ nodes is identically zero. Substitution of $Z_i=h sum_j a_(i j) f(Y_j)$ recovers the ordinary endpoint. Shorten the step or check the Jacobian if the solve fails. The conservation proof assumes exact stages, so check sensitivity to the tolerance as well as to $h$.


== A variational law on a space–time box <multisymplectic-box>

Consider two small changes of a wave. Even if their signed area summed over a period stays constant, the area inside one cell can change. Where does it go? The multi-symplectic law pairs its change in time with a flux through the sides #source(<Bridges2001>, supplement:[p. 186]). The spectral formulation of the same authors separates this balance from those of energy and momentum #source(<Bridges2001a>, supplement:[p. 492]). A pulse leaving a domain illustrates why local and global conservation deserve separate tests #source(<Bridges2006>, supplement:[preprint, p. 3]).

Let $M,K$ be constant real skew-symmetric matrices of size $d$ and let $S$ be twice continuously differentiable. The field $z(x,t) ∈ RR^d$ satisfies
$ M z_t + K z_x = ∇S(z). $ <multisymplectic-pde>
This is the stationarity condition for the integral of $(z^⊤ M z_t + z^⊤ K z_x)\/2 - S(z)$ against space and time. For a compactly supported variation $η$, integration by parts changes $z^⊤ M η_t$ into $-z_t^⊤ M η=η^⊤ M z_t$ under the integral. The space term contributes the other half of $η^⊤ K z_x$ in the same way. Neither matrix needs an inverse.

Use #name("MultiSymplecticProblem") with `M, K, gradS!` and spacing `dx`. The real state is a matrix with $d$ rows and $N ⩾ 2$ columns, one for each node of a uniform periodic grid. Omit the repeated endpoint. The callback `gradS!(out,z)` fills every entry of the gradient at one centre. A matrix callback acts on all centres independently. Set `vectorized = true` if the callback also accepts vectors but expects a matrix.

=== Which averages belong on the edges?

Denote averages along one edge by $A_x,A_t$ and forward differences divided by $Δ x, Δ t$ by $D_x,D_t$. For example $A_x z_j^n=(z_j^n+z_(j+1)^n)\/2$ and $D_x z_j^n=(z_(j+1)^n-z_j^n)\/Δ x$. The default #name("PreissmannBox") takes the time difference of spatial averages and the space difference of temporal averages,
$ M D_t A_x z + K D_x A_t z = ∇S(z_c), quad z_c=A_t A_x z=A_x A_t z. $ <preissmann-cell>
Each centre is the mean of four corners. Taylor expansion about that centre cancels odd powers in each average and even powers in each centred difference before division. For smooth fields the residual is $O(Δ t^2+Δ x^2)$. The linear dispersion analysis of #cite(<Frank2006>, supplement:[preprint, pp. 5–6]) gives a further reason to check the phase even for a conservative box.

#figure(placement:none, {
  set text(size:10pt)
  grid(columns:(auto,52mm,auto), rows:(auto,18mm,auto), align:center+horizon, inset:5pt,
    [$z_j^(n+1)$], [Top $A_x z^(n+1)$], [$z_(j+1)^(n+1)$],
    [Left $A_t z_j$], grid.cell(stroke:0.9pt+navy)[#text(fill:navy)[Centre $z_c$]],
    [Right $A_t z_(j+1)$],
    [$z_j^n$], [Bottom $A_x z^n$], [$z_(j+1)^n$])
},caption:[The four corners supply the unknowns. Read time upwards and space to the right. Average each variation along the indicated edge before pairing the two variations. Only the gradient and its derivative are evaluated at the centre.]) <box-edges>

#proposition[Let $U,V$ solve the linearisation of @preissmann-cell at the same step. Define $ω(U,V)=⟨M U,V⟩$ and $κ(U,V)=⟨K U,V⟩$ with the Euclidean inner product. For example $ω_(j+1\/2)^n=ω(A_x U_j^n,A_x V_j^n)$ and $κ_j^(n+1\/2)=κ(A_t U_j^n,A_t V_j^n)$. Then each cell satisfies the local law proved by Bridges and Reich in their work on multi-symplectic integrators #source(<Bridges2001>, supplement:[p. 190]),
$ (ω_(j+1\/2)^(n+1)-ω_(j+1\/2)^n)/(Δ t)
  + (κ_(j+1)^(n+1\/2)-κ_j^(n+1\/2))/(Δ x) = 0 . $ <box-law>
]

#proof[Both variations obey the same linear equation. For $U$ it reads
$ M D_t A_x U + K D_x A_t U = S''(z_c) U_c, quad U_c=A_t A_x U. $
Pair it with $V_c$, pair the equation for $V$ with $U_c$ and subtract. The two Hessian terms cancel by symmetry. For any skew matrix $B$ write $β(a,b)=⟨B a,b⟩$. Label a pair of opposite edges by $0,1$, with averages of the variations $a_i,b_i$. Suppressing the edge spacing, the corresponding difference is
$ &⟨B(a_1-a_0),(b_1+b_0)\/2⟩ - ⟨B(b_1-b_0),(a_1+a_0)\/2⟩ \
  &quad = β(a_1-a_0,(b_1+b_0)\/2) + β((a_1+a_0)\/2,b_1-b_0) \
  &quad = β(a_1,b_1)-β(a_0,b_0). $
Skew symmetry gives the plus sign and bilinearity cancels both cross terms. Take first the bottom and top edges with $B=M$ and divide by $Δ t$. Take next the left and right edges with $B=K$ and divide by $Δ x$. Both pairs average to the same centre, so the sum is exactly the subtracted equation. This proves @box-law.]

*A pulse crossing a cell.* Take $M=K=mat(0,-1;1,0)$, $S=0$ and $Δ t=Δ x=1$ on three periodic nodes. Substituting the averages in @preissmann-cell leaves $z_(j+1)^(n+1)=z_j^n$. Start the variations $U,V$ as the first and second coordinate vectors at node one and zero elsewhere. They move together to node two. In the cell from node two to node three the bottom form is zero and the top form is $1\/4$, since both vectors are halved. The left form is $1\/4$ and the right form zero. The cell gains exactly the $1\/4$ lost by the cell from node three to node one.

Summing over the periodic cells cancels the side fluxes. A global sum can hide local errors of opposite signs. The call
#align(center)[#name("multisymplectic_residual")`(p, Z0, Z1, U0, U1, V0, V1, dt)`]
returns the signed left side of @box-law in each cell, starting with columns one and two and ending with the wrap to column one. The endpoint states specify the grid. Only the variations enter the forms. For a nonlinear wave, use derivatives of the step at the same base solution. Two unrelated solutions will generally fail this test. Differencing amplifies errors by $1\/abs(Δ t)$ and $1\/Δ x$.

The implicit step uses centred differences of the local gradient in a dense periodic Newton system of size $d N$. For example, an arbitrary constant in a periodic potential can leave one unknown free. The solver sets a free component of the correction to zero but tests every cell, including rows skipped in elimination. It scales each component of the residual times $Δ t$ by the largest of one and the magnitudes of its three scaled terms. The defaults are `tol = nothing` for `16eps(T)` and `maxiter = 30`. Use moderate grids and consistent algebraic data. On an even grid $A_x$ kills a mode alternating in sign, which can leave an undetermined component in the nullspace of $K$. Prefer an odd grid and check the constraints before shortening a failed step.

=== How do three wave equations fit the same cell?

The following triples specify only nonzero entries above the diagonal. Complete each matrix by skew symmetry. A change in the sign of an auxiliary field must also change its row and column.

*Nonlinear wave and sine-Gordon.* Take $z=(u,v,w)$ and
$ M_(1 2)=-1, quad K_(1 3)=1, quad S=V(u)+(v^2-w^2)\/2. $
The three rows give $-v_t+w_x=V'(u)$, $u_t=v$ and $u_x=w$. Thus $u_(t t)-u_(x x)=-V'(u)$. Choosing $V(u)=1-cos u$ gives sine-Gordon. This choice of $w$ reverses the third variable of #cite(<Moore2003a>, supplement:[p. 400]).

*Korteweg–de Vries.* In dimensionless variables the long-wave equation of #cite(<Korteweg1895>, supplement:[p. 423]) takes the form $u_t+u u_x+u_(x x x)=0$. Use $z=(φ,u,v,w)$ with
$ M_(1 2)=-1\/2, quad K_(1 4)=-1, quad K_(2 3)=1, quad S=u w-u^3\/6-v^2\/2. $
The rows are $w_x=-u_t\/2$, $φ_t\/2+v_x=w-u^2\/2$, $u_x=v$ and $φ_x=u$. Differentiating the second row in space and substituting the other three gives the stated equation. A periodic primitive requires zero mean of $u$ and leaves an additive constant free. The library solves the four equations in the convention of #cite(<Ascher2004>, supplement:[preprint, p. 5]). Eliminating the auxiliary fields leads to the twelve-point stencil of #cite(<Zhao2000>, supplement:[pp. 3619–3621]). The twelve-point and eight-point stencils are compared in #cite(<Ascher2005>, supplement:[pp. 91–92]). For the regularised long-wave equation see the box of #cite(<Sun2004>, supplement:[p. 614]).

*Nonlinear Schrödinger.* Write $ψ=p+i q$ and $z=(p,q,v,w)$ as in #cite(<Chen2001>, supplement:[p. 194]). Take
$ M_(1 2)=1, quad K_(1 3)=K_(2 4)=-1, quad
  S=(v^2+w^2)\/2 + a (p^2+q^2)^2\/4 . $
The last two rows give $v=p_x$, $w=q_x$. The first two give $q_t-v_x=a abs(ψ)^2 p$ and $-p_t-w_x=a abs(ψ)^2 q$. Together they say $i ψ_t+ψ_(x x)+a abs(ψ)^2 ψ=0$. Positive $a$ gives focusing and negative $a$ gives defocusing. A uniform field of modulus one turns with angular velocity $a$, a quick test of the signs.


== Energy stability for gradient flows and Hamiltonian waves <energy-stable>

Suppose that the physical question concerns the energy itself. A dissipative wave should lose energy and an isolated Hamiltonian wave should keep it. A method that replaces a nonlinear term by a square makes a linear solve possible, at the price of an extra unknown. One must then ask which energy the step controls.

The methods in the #name("EnergyStableMethod") family use #name("EnergyProblem") for a spatially discrete equation
$ E(u)=1/2 ⟨u,L u⟩+E_1 (u), quad g=∇E_1, quad u'=G μ, quad μ=L u+g(u). $ <energy-model>
Work in a finite-dimensional real inner product. Assume $L=L^*$ and constant $G$. Skew adjointness $G^*=-G$ gives $⟨v,G v⟩=0$, while for dissipation assume $⟨v,G v⟩ ⩽ 0$ for every $v$. Since $E'=⟨μ,G μ⟩$, these conditions decide the continuous law. Set `dissipative = true` for the second case and advance forwards. This option describes the mobility to the solver. The sign and adjoint properties must hold in the chosen inner product.

Supply `EnergyProblem(G, L, E1, gradient!)`, where the two operators are linear parts and `gradient!(out,u)` writes $g(u)$. The form `EnergyProblem(G, full_gradient!; energy = E)` puts the whole energy in $E_1$ and sets $L=0$. The function #name("default_energy_inner") sums the real parts of Hermitian products over all fields. Thus complex waves have two real coordinates per entry. On a uniform grid one can set `inner = (a,b) -> dx * default_energy_inner(a,b)`. The gradient must then satisfy $E_1'(u)[v] = ⟨g(u),v⟩$ with that same weight #source(<Eidnes2018>, supplement:[p. 819]). Measure the original energy with `WaveTimeSteppers.energy(problem,u)`.

=== One square and two linear solves

Introduce a scalar auxiliary variable (SAV) as in #cite(<Shen2018>, supplement:[pp. 409–413]). For a finite shift $C_0$ put
$ R(u)=sqrt(E_1 (u)+C_0), quad b(u)=g(u)\/R(u), quad
  Q(u,r)=1/2 ⟨u,L u⟩+r^2-C_0 . $ <sav-square>
Choose `C0`, by default `1.0`, so that the radicand is strictly positive at every evaluation, including predictors. Start with $r=R(u)$. The chain rule gives $r'=⟨b(u),u'⟩\/2$, and $μ=L u+b(u)r$. For a numerical pair the discrepancy is exactly $Q(u,r)-E(u)=r^2-R(u)^2$. Compare #name("sav_variable") at the accepted state with the square root to see it. For the scalar energy and its midpoint discretisation see #cite(<Sun2020a>, supplement:[pp. 129–131]). The variable-step method of #cite(<Hou2023>, supplement:[preprint, pp. 4–6]) uses the same square root and a first difference for the scalar.

Let $(u,r)$ be the current pair, $(v,s)$ the previous pair and $(u^+,r^+)$ the new pair. The Crank–Nicolson rule (CN) and the second-order backward difference formula (BDF2) share the same algebra. Choose the origin $(x,z)$, the time factor $τ$, the fraction $θ$ and the predictor $p$ from @auxiliary-origins. Freeze $b=b(p)$ and solve for $δ=u^+-x$ and $ρ=r^+-z$,
$ δ=τ G μ, quad μ=L(x+θ δ)+b(z+θ ρ), quad ρ=1/2 ⟨b,δ⟩. $ <sav-system>

#figure(kind:table,placement:none,{
  set text(size:9.5pt)
  table(columns:6,align:(left,center,center,center,center,center),inset:(x:7pt,y:4pt),
    table.header([*Rule*], [$x$], [$z$], [$τ$], [$θ$], [*Predictor* $p$]),
    [#name("SAVCN")], [$u$], [$r$], [$h$], [$1\/2$], [$(3u-v)\/2$],
    [#name("SAVBDF2")], [$(4u-v)\/3$], [$(4r-s)\/3$], [$2h\/3$], [$1$], [$2u-v$],
  )
},caption:[The origin of each increment and the state at which to evaluate the nonlinearity on equal steps. For field auxiliaries the column for $z$ applies entry by entry.]) <auxiliary-origins>

The predictors approximate the midpoint and the endpoint respectively to $O(h^2)$ by Taylor expansion. At the start or after a change of step length use CN with $p=u+(h\/2)G(L u+g(u))$. This explicit half step also has an $O(h^2)$ midpoint error. A fresh shorter CN step supplies an interior sample without advancing the accepted history. The two formulas with extrapolation occur in #cite(<Shen2019>, supplement:[preprint, pp. 6–7]).

*Sherman–Morrison elimination.* Put $α=τ θ$ and $A=I-α G L$. Moving the linear increment to the left of @sav-system gives $A δ=τ G(L x+b z)+α ρ G b$. Only one scalar couples the two terms. Solve
$ A X=G(L x+b z), quad A Y=G b. $
Then $δ=τ(X+θ ρ Y)$. Pairing this equation with $b$ and using $2ρ=⟨b,δ⟩$ gives
$ ρ=(τ ⟨b,X⟩)/(2-α ⟨b,Y⟩), quad u^+=x+τ(X+θ ρ Y), quad r^+=z+ρ . $ <sav-two-solves>
Both solves use the same shifted matrix. The library forms $G L$ for compatible matrices, diagonal rates and paired modes. For a matrix-free product supply `combined_linear` with the action and a solve for $I-α G L$.

In fact if $L$ is nonnegative and $α>0$, a null vector $a$ of $A$ would satisfy $⟨a,L a⟩=α⟨L a,G L a⟩ ⩽ 0$. Nonnegativity then gives $L a=0$, hence $a=0$. Also $Y=G(b+α L Y)$ gives $⟨b,Y⟩ ⩽ -α ⟨L Y,Y⟩ ⩽ 0$. The denominator in @sav-two-solves is at least two. Outside these hypotheses check the shifted solve and the scalar denominator for singularity.

=== Which energy decreases without a step restriction?

Write $Q_n=Q(u,r)$ for a single level and use $P_n$ for the paired energy
$ P_n = (Q(u,r)+Q(2u-v,2r-s))/2 . $ <paired-saved-energy>
The extrapolated auxiliary in this expression is $2r-s$, even when $R(2u-v)$ differs from it. The following equalities assume a positive step, defined roots and exact solutions of @sav-system. They impose no upper bound on $h$.

#proposition[The CN step satisfies
$ Q_(n+1) - Q_n = h ⟨μ,G μ⟩. $ <cn-energy>
On consecutive equal steps after the CN start, BDF2 satisfies, with $d=u^+-2u+v$ and $e=r^+-2r+s$,
$ P_(n+1) - P_n = h ⟨μ,G μ⟩ - 1/4 ⟨d,L d⟩ - 1/2 e^2. $ <bdf-energy>
Thus CN conserves the modified energy for skew $G$ and dissipates it for dissipative $G$. For nonnegative $L$, BDF2 dissipates the two-level energy even for skew $G$, with equality then precisely when $L d=0$ and $e=0$.]

#proof[For CN, $δ=u^+-u$ and $ρ=r^+-r$. Pair the first equation of @sav-system with $μ$. Since $L$ is self-adjoint and $⟨b,δ⟩=2ρ$,
$ h ⟨μ,G μ⟩ &= ⟨(u^++u)\/2,L(u^+-u)⟩ + (r^++r)(r^+-r) \
 &= Q(u^+,r^+) - Q(u,r). $
For BDF2 write $D a=3a^+-4a+a^-$ for three consecutive values. The origins in @auxiliary-origins give $D u=3δ=2h G μ$ and $D r=3ρ=⟨b,D u⟩\/2$. Now $μ=L u^+ + b r^+$, so
$ 2h ⟨μ,G μ⟩=⟨u^+,L D u⟩+2r^+ D r . $
For a symmetric bilinear form $B$ write $B[a]=B(a,a)$. Expansion gives
$ 2 B(a^+,D a)
  &= B[a^+] + B[2a^+-a] - B[a] - B[2a-a^-] \
  &quad + B[a^+-2a+a^-]. $
Indeed the terms independent of $a^+$ cancel, leaving its square with coefficient six and its products with $a,a^-$ with coefficients $-8,2$. Apply this identity with $B[a]=⟨a,L a⟩$ to the field and $B[a]=a^2$ to the scalar. Dividing the resulting balance by $2$ gives @bdf-energy, since the constant shifts cancel between levels. The sign conclusions now use $⟨μ,G μ⟩ ⩽ 0$ and, for the second formula, $⟨d,L d⟩ ⩾ 0$.]

Use #name("modified_energy") for the energy of the accepted state. Before startup it returns $Q_0$. For a BDF2 method it returns @paired-saved-energy as soon as the CN step supplies a pair. Begin comparisons of that quantity *after* startup, and begin again after a change of length. Use `modified_energy(s; history = false)` for the single-level $Q_n$, including across startup.

*The lost energy in @geometric-mode.* Take $w'=-i w$, $L=I$, $G=-i$, $E_1=0$ and $C_0=1$. The scalar stays one. From $w_0=1$ the unit CN step gives $w_1=(3-4i)\/5$. The next step gives
$ (3+2i)w_2=4w_1-1, quad w_2=(-11-62i)/65, quad
  E_2/E_0=abs(w_2)^2=(11^2+62^2)/65^2=61/65. $
The two-level values are $(abs(w_1)^2+abs(2w_1-w_0)^2)\/4=9\/10$ and $(abs(w_2)^2+abs(2w_2-w_1)^2)\/4=99\/130$. Their difference is $-9\/65$, exactly $-abs(w_2-2w_1+w_0)^2\/4$. Comparing the first of them with $Q_0=1\/2$ would suggest growth simply because the diagnostic changed.


=== How far may the scalar return to the square root?

The method #name("RelaxedSAV") keeps $u^+$ fixed and moves the trial scalar $r_*$ towards $T=R(u^+)$. Following the constrained relaxation of #cite(<Jiang2022>, supplement:[preprint, pp. 8–10]), choose the smallest $ξ_n ∈ [0,1]$ allowed by the energy law in
$ r^+ = ξ_n r_* + (1-ξ_n) T. $
The default `base = :cn` uses @cn-energy. The alternative `base = :bdf2` uses @bdf-energy after startup. This implementation makes the whole decrease of the relevant modified energy available on dissipative steps.

#proposition[At fixed $u^+$ write the energy with scalar $s$ as $F(s)=F(c)+a(s-c)^2$. For CN take $(a,c)=(1,0)$ and for BDF2 take $(a,c)=(5\/2,2r\/5)$. Under the sign assumptions of the preceding proposition, let $D$ be the energy before the step minus $F(r_*)$. On dissipative steps the closest admissible scalar to $T$ is its projection onto
$ [c-λ,c+λ], quad λ=sqrt((r_*-c)^2+D\/a). $ <relax-interval>
It equals $T$ exactly when $a((T-c)^2-(r_*-c)^2) ⩽ D$.]

#proof[For BDF2 the scalar terms are $(s^2+(2s-r)^2)\/2-C_0=(5\/2)(s-2r\/5)^2+r^2\/10-C_0$. For CN only $s^2-C_0$ occurs. The preceding balances give $D ⩾ 0$. The new energy cannot exceed the old one precisely when $F(s)-F(r_*) ⩽ D$, which reduces to @relax-interval. This closed interval contains $r_*$. Its nearest point to $T$ therefore lies on the segment from $r_*$ to $T$, and no point further towards $T$ is feasible. For $T ≠ r_*$ this gives $ξ_n=abs(T-r^+)\/abs(T-r_*)$. For coincident endpoints take $ξ_n=0$. The projected energy never exceeds its value before the step. The example in @relax-example illustrates a partial return.]

#figure(placement:none, {
  set text(size:9.5pt)
  grid(columns:(22mm,)*6, align:center+horizon, row-gutter:4pt,
    [$-2$], [$-1$], [$0$], [$1$], [$2$], [$3$],
    grid.cell(colspan:6,grid(columns:(88mm,22mm),align:horizon,
      line(length:88mm,stroke:2pt+navy),
      line(length:22mm,stroke:(paint:navy,thickness:0.7pt,dash:"dashed")))),
    [Lower limit], [], [Centre], [Trial], [Accepted], [Target])
},caption:[A scalar example for CN with $D=3$. The solid interval runs from $-2$ to $2$. Starting at one, the scalar can move only to two, halfway to the target. Matching three would require a decrease of eight.]) <relax-example>

For a skew-adjoint mobility the correction must leave the trial energy unchanged. The only candidates are $r_*$ and its reflection $2c-r_*$. Choose the reflection if it lies on the segment to $T$, otherwise keep $r_*$. This minimises the distance under equality. In particular CN still conserves $Q$. For BDF2 the energy after relaxation equals the trial two-level energy, so the loss calculated with the *trial* second differences remains. Neither rule promises equality with the physical energy at every step.

=== A square at each grid point

Invariant energy quadratization (IEQ) uses a real auxiliary for every entry of a local potential, as in the schemes of #cite(<Yang2016a>, supplement:[pp. 303–306]). Let $E_1 (u)=w sum_j F_j (u_j)$ for a positive uniform weight $w$. Set `quad_weight = w` and supply `potential_density(u)` and `potential_derivative(u)` returning arrays of the densities and their real gradients in the shapes of the fields. Initialise $q_j=sqrt(F_j (u_j)+C_0)$ and require positive shifted densities, including at $p$. Define
$ Q(u,q)=1/2 ⟨u,L u⟩ + w sum_j (q_j^2-C_0), quad
  H_j = (∇F_j (p_j))/(2 sqrt(F_j (p_j)+C_0)). $
Use the product $⟨q,r⟩_w=w sum_j q_j r_j$ for auxiliaries. The derivative of the square root at the predictor maps a field increment to $(B^* δ)_j = "Re"(macron(H)_j δ_j)$. The adjoint satisfies $⟨B q,δ⟩=⟨q,B^* δ⟩_w$. Thus $(B q)_j=H_j q_j$ with the same uniform weight on the state, and $(B q)_j=w H_j q_j$ with the unweighted default. A custom state product must use the same $w$.

Use the CN and BDF2 rows of @auxiliary-origins for #name("IEQCN") and #name("IEQBDF2"). In CN take $z=q$, and in BDF2 take $z=(4q-q^-)\/3$ with $q^-$ the previous field. Write $ρ=q^+-z$. The equations are
$ ρ=B^* δ, quad μ=L(x+θ δ)+2 B(z+θ ρ), quad δ=τ G μ . $
Elimination gives a variable-coefficient system,
$ (I-τ θ G(L+2 B B^*)) δ = τ G(L x+2 B z). $
The added operator is nonnegative since $⟨δ,B B^* δ⟩=⟨B^* δ,B^* δ⟩_w$. The null-vector argument for @sav-two-solves applies to this matrix too. Diagonal operators allow independent solves at each entry. Matrix data use dense elimination in real coordinates. Paired and matrix-free operators use restarted GMRES of #cite(<Saad1986>, supplement:[pp. 860–862]) and need only the actions of $G,L$.

#proposition[The IEQ rules obey @cn-energy and @bdf-energy with the field energy above, the paired definition @paired-saved-energy taken componentwise and $e^2$ replaced by $⟨e,e⟩_w$ for $e=q^+-2q+q^-$, where $q^-$ denotes the previous field.]

#proof[For CN the auxiliary contribution to $⟨μ,δ⟩$ equals $⟨q^++q,B^*δ⟩_w=⟨q^++q,q^+-q⟩_w$. This is exactly the difference of the weighted squares. For BDF2, $D q=B^* D u$, so the contribution to $⟨μ,D u⟩$ is $2⟨q^+,D q⟩_w$. Applying the bilinear identity above at each entry and summing with weight $w$ gives the paired difference and the claimed second-difference term. The linear part in both calculations is unchanged.]

=== When must the original energy be exact?

The average vector field method of #cite(<Quispel2008>) uses no auxiliary. The default #name("AverageVectorField") takes the mean gradient along the straight segment joining the two states, as in #cite(<Celledoni2012>, supplement:[preprint, pp. 5–6]). With $δ=u^+-u$ its equation is
$ δ=h G macron(μ), quad macron(μ)=integral_0^1 ∇E(u+ξ δ) dif ξ
    = L(u+δ\/2)+integral_0^1 g(u+ξ δ) dif ξ . $ <avf-chord>

#proposition[If the integral and the implicit step are exact, the original energy is preserved for skew $G$ and is nonincreasing for dissipative $G$ and $h>0$. A Gauss–Legendre rule with $m ⩾ 1$ nodes suffices for a polynomial energy of degree at most $2m$ in real coordinates.]

#proof[The fundamental theorem of calculus along the chord gives
$ E(u^+)-E(u)=integral_0^1 ⟨∇E(u+ξ δ),δ⟩ dif ξ
  = ⟨macron(μ),δ⟩ = h ⟨macron(μ), G macron(μ)⟩. $
The sign is that of the mobility. A polynomial of degree at most $2m$ has gradient of degree at most $2m-1$ along this line. The quadrature proof of @cooper-gauss then integrates every component exactly.]

For instance, two nodes suffice for a quartic potential. For a trigonometric potential no fixed number of nodes gives that general guarantee. If $m_h$ is the numerical mean and $r=δ-h G m_h$, the energy change differs from $h ⟨m_h,G m_h⟩$ by
$ ⟨macron(μ)-m_h,δ⟩ + ⟨m_h,r⟩. $
The first term tests quadrature and the second tests the solve. Raise `quad_order` from its default of four and tighten `tol` independently. Reversing the chord leaves the mean unchanged, also for the symmetric Gauss rule. Consistency and symmetry give second order on the same smooth solution branch.

The iteration integrates the linear term analytically and applies the inverse of $I-h G L\/2$ to the remaining equation for $δ$. The largest preconditioned residual is tested relative to the magnitudes of the state and increment, and Newton steps also terminate when the increment correction itself falls below tolerance. The default tolerance is `4eps(T)`. A slow iteration switches to dense Newton with numerical derivatives. To start with Newton, supply `jacobian(u)` or `jacobian(J,u)` for the derivative of the *nonlinear gradient* $g$ in the real coordinates of @gauss-legendre-rk. On failure, shorten the step or increase `maxiter` from thirty. An unconditional energy balance puts no bound on the error in the phase and gives no guarantee that an iteration will converge at a large step.

