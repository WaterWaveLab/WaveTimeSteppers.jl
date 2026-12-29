// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#let source = cite.with(form: "normal")
#show heading.where(level:1): set text(size:19pt,hyphenate:false)

= Lie-group, Magnus and Stiefel-frame methods <lie-group>

How far has a wave turned? Before measuring the angle, check that the two components of a free oscillator still lie on their circle. An Euler step follows the tangent. Even a short step takes the point outside the circle. A rotation keeps the radius exactly, yet two rotations over the same time interval can disagree about the phase.

#figure(kind:image,placement:none,{
  let wine = rgb("8e2a3f")
  let teal = rgb("007f86")
  let slate = rgb("5c6670")
  let dot(x,y,col) = place(top+left,dx:x - 1.05mm,dy:y - 1.05mm,circle(radius:1.05mm,fill:col))
  grid(columns:(52mm,1fr),gutter:3mm,align:horizon,
    box(width:52mm,height:54mm,fill:white)[
      #place(top+left,dx:10mm,dy:20mm,circle(radius:16mm,stroke:0.75pt+navy))
      #place(top+left,dx:26mm,dy:36mm,line(end:(16mm,0mm),stroke:0.6pt+slate))
      #place(top+left,dx:42mm,dy:36mm,line(end:(0mm,-32mm),stroke:(paint:wine,thickness:0.9pt,dash:"dashed")))
      #place(top+left,dx:26mm,dy:36mm,line(end:(0mm,-16mm),stroke:(paint:teal,thickness:1pt,dash:"dotted")))
      #place(top+left,dx:26mm,dy:36mm,line(end:(-6.658mm,-14.549mm),stroke:1pt+navy))
      #dot(26mm,36mm,slate)
      #dot(42mm,36mm,slate)
      #dot(19.342mm,21.451mm,navy)
      #place(top+left,dx:40.95mm,dy:2.95mm,square(size:2.1mm,fill:wine))
      #place(top+left,dx:25.1mm,dy:19.1mm,rotate(45deg,square(size:1.8mm,fill:teal)))
    ],{
      set text(size:9.5pt)
      set par(justify:false)
      table(columns:(1fr,auto,auto,auto),align:(left,center,right,right),inset:5pt,
        table.header([*Point*],[*Position*],[*Radius*],[*Angle*]),
        [Start],[$(1,0)$],[$1$],[$0$],
        [#text(fill:wine)[■] Euler],[$(1,2)$],[$sqrt(5)$],[$arctan 2$],
        [#text(fill:teal)[◆] Cayley],[$(0,1)$],[$1$],[$π\/2$],
        [#text(fill:navy)[●] Exact],[$(cos 2,sin 2)$],[$1$],[$2$])
    })
},caption:[One step of length two at unit angular velocity, with angles in radians. Euler follows the dashed tangent. The Cayley step ends a quarter turn from the start. The exponential goes another $2-π\/2$ radians round the same circle.]) <lie-circle>

The attitude of a rigid body belongs to the rotation group $"SO"(3)$. A Hamiltonian transfer matrix belongs to the symplectic group $"Sp"(2n)$. An isospectral flow must retain even the multiplicities of the eigenvalues. In all three problems a step in the ambient vector space can lose the constraint. The alternative is to approximate the motion in local coordinates and then act on the old state by a group element. The constraint then holds in exact arithmetic for every admissible step. The accuracy of the motion still depends on the step length.

Sometimes only a subspace matters. For an Evans function one follows spaces of decaying solutions from opposite ends of a domain. For Lyapunov exponents one also needs their rates of growth. A basis can lose all but its fastest growing direction to rounding. A moving orthonormal frame separates the directions from the growth. In a Hamiltonian problem we can also keep the symplectic products of the columns zero.

== From an angular velocity to a finite motion <lie-algebra-maps>

Write $L=mat(0,-1;1,0)$. The identity $L^2=-I$ gives $exp(h L)=I cos h + L sin h$. Dividing $I+h L\/2$ by $I-h L\/2$ gives a rotation by $2 arctan(h\/2)$, which accounts for @lie-circle. In three dimensions #name("hat_so3") turns a vector $ω=(x,y,z)^T$ into the matrix
$ hat(ω) = mat(0,-z,y;z,0,-x;-y,x,0), quad hat(ω) v = ω times v . $
The inverse #name("vee_so3") reads entries $(3,2)$, $(1,3)$ and $(2,1)$ of a three by three matrix. It assumes skew symmetry. For two square matrices of equal size, #name("commutator") forms $[A,B]=A B-B A$ in their promoted type. The call #name("commutator!")`(C,A,B)` checks all three shapes and writes the result into $C$, using a temporary if the output can overlap an input.

*The two maps.* Give #name("matrix_exp") or #name("cayley_map") a square, dimensionless increment $Ω$, for example a step length times a rate. Put
$ D=I-Ω\/2, quad N=I+Ω\/2, quad "cay"(Ω)=D^(-1) N . $ <lie-cay>
The Cayley map solves $D G=N$ by elimination with partial pivoting. A nonfinite entry gives `ArgumentError` and a zero pivot gives `SingularException`. Both maps use dense floating-point matrices and accept real or complex entries.

#proposition[Let $M$ be $I$ or the canonical matrix $J=mat(0,I;-I,0)$, and let the real increment satisfy $Ω^T M+M Ω=0$. The exponential and, whenever $D$ is invertible, the Cayley map satisfy $G^T M G=M$. For $M=I$ both belong to $"SO"(n)$ and the Cayley map exists for every such $Ω$. For $M=J$ both belong to $"Sp"(2n)$ wherever defined.] <lie-forms>

#proof[For $E(s)=exp(s Ω)$, differentiation gives
$ (dif)/(dif s) (E(s)^T M E(s)) = E(s)^T (Ω^T M + M Ω) E(s)=0 . $
The value at zero is $M$. For the rational map, expansion gives
$ D^T M D = M + Ω^T M Ω\/4 = N^T M N . $
The factors $N$ and $D$ commute. Multiplication on the left by $D^(-T)$ and on the right by $D^(-1)$ proves the assertion for $G=N D^(-1)$. For a real skew matrix, $D v=0$ implies $v^T v=v^T Ω v\/2=0$, hence $v=0$. Also $N=D^T$, so the determinant of the quotient is one. The orthogonal exponential has determinant in ${ -1,1 }$ and starts at the identity, so continuity gives the same sign. For $M=J$ the identity just proved is the defining symplectic condition.]

The Hamiltonian increment $Ω="diag"(2,-2)$ has singular $D$. Shorten the step before the pole. For the exponential the limitation is numerical. Using the scaling and squaring identity in #cite(<Bjorck2015>,supplement:[p. 587, (3.8.45)]), the library halves the argument $s$ times until $ρ=norm(2^(-s) Ω)_1 ⩽ 1$. It evaluates the Taylor polynomial by Horner's rule in the working precision, then squares $s$ times. With $ε$ the spacing at one, the degree $d$ is the first for which $ρ^d\/(d+1)! ⩽ ε\/8$. The first omitted term has norm at most $ρ^(d+1)\/(d+1)!$ and each successive bound is at most half its predecessor. The tail before squaring is therefore at most $ρ ε\/4$. Squaring can amplify both this error and roundoff. A nonfinite initial one-norm raises `DomainError`.

=== Which velocity is being integrated?

Suppose $G=g(Ω)$ acts on the left. The matrix $X=G' G^(-1)$ is a rate in the original equation. The rate $H=Ω'$ in the local coordinates must satisfy $X=(D g(Ω)[H]) G^(-1)$. Multiplication on the right by the inverse is called right trivialisation. The distinction fixes the sign of every odd commutator #source(<Iserles2000>,supplement:[p. 249, (2.46) and (2.47)]) #source(<Hairer2002>,supplement:[Ch. IV, sections 8 and 9]).

#proposition[Write $T X=[Ω,X]$. The inverse differential of the exponential near zero and that of the Cayley map on its group chart are
$ "dexp"_Ω^(-1) (X) &= X - 1/2 T X + 1/12 T^2 X - 1/720 T^4 X + … , \
  "dcay"_Ω^(-1) (X) &= X - 1/2 [Ω,X] - 1/4 Ω X Ω . $
For $X=G^(-1) G'$ replace $Ω$ by $-Ω$ in these formulas.] <lie-inverses>

#proof[Differentiate $exp(s(Ω+δ H))$ in $δ$ at zero. The derivative $W$ solves $W'=Ω W+H exp(s Ω)$, $W(0)=0$. Variation of constants gives
$ W(1) exp(-Ω) = integral_0^1 exp(u Ω) H exp(-u Ω) dif u
  = sum_(j=0)^∞ (T^j H) / (j+1)! . $
Indeed the integrand solves $F'=T F$ with $F(0)=H$. The inverse scalar series is $z\/(e^z-1)$. Its singularity at zero is removable and the nearest poles are at $±2 π i$, so $norm(T)<2 π$ suffices. Multiplying the series gives the Bernoulli coefficients
$ d_0=1, quad d_k = - sum_(j=1)^k d_(k-j) / (j+1)!, quad d_k=B_k\/k! . $
The first four after unity are $-1\/2,1\/12,0,-1\/720$. All later odd terms vanish because $z\/(e^z-1)+z\/2$ is even.

For the Cayley map differentiate $D G=N$ in the direction $H$. The result is $D G'=H(I+G)\/2=H D^(-1)$. Hence $X=D^(-1) H N^(-1)$ and $H=D X N$. Expansion gives the second formula. Moving $G^(-1)$ to the left in the exponential integral reverses the conjugation. In the rational case it gives $H=N X D$. Both changes amount to $Ω ↦ -Ω$.]

The call #name("dexpinv")`(Ω,X,order)` retains powers $0 ⩽ k < "order"$. The default is four, so the term with four brackets first appears at order five. The order must be a positive integer. The call #name("dcayinv")`(Ω,X)` evaluates the polynomial exactly apart from rounding. Both arguments must be square and of the same size.

== Runge–Kutta–Munthe-Kaas methods <rkmk-methods>

The method of Munthe-Kaas starts each step with $Ω=0$. The unknown is the motion from the current state $Y_0$ during this step. An ordinary Runge–Kutta formula now applies to $Ω$ #source(<Iserles2000>,supplement:[p. 255, (3.4)]). For further reading on higher orders on manifolds see #cite(<Munthe-Kaas1999>), and for rigid bodies see #cite(<Celledoni2003a>).

Give #name("LieGroupProblem") a function `generator!(A,Y,t)` that fills the entire square matrix $A$ in inverse time units, or inverse length for spatial propagation. Leave $Y$ unchanged. Unwritten or nonfinite entries and changes to the state raise `ArgumentError`. Use a one-based vector or matrix with real or complex floating-point entries. The action determines both the equation and the size of $A$, as in #cite(<Christiansen2011>,supplement:[p. 13]).

#figure(kind:table,placement:none,{
  set text(size:9.5pt)
  set par(justify:false)
  table(columns:(auto,auto,auto,1fr),align:left,inset:5pt,
    table.header([*Action*],[*Equation*],[*New state*],[*Dimension of the generator*]),
    [`:left`],[$Y'=A Y$],[$G Y_0$],[Rows of $Y$, also for a vector],
    [`:right`],[$Y'=Y A$],[$Y_0 G$],[Columns of a matrix, even for one row],
    [`:adjoint`],[$Y'=[A,Y]$],[$G Y_0 G^(-1)$],[Rows of a square matrix])
},caption:[The same generator acts in three ways. The default is left multiplication. Conjugation uses a solve for $Y G=G Y_0$ with ordinary transposes, also for complex matrices.]) <lie-actions>

A custom left action `action(Ω,Y)` takes an increment of dimension `size(Y,1)`. Return the action of $exp(Ω)$ with the axes of $Y$ and use `retract = :exp`. For the built-in actions the problem accepts `:exp` by default or `:cayley`. A method with `retract = nothing` inherits this choice. Pass either symbol to the method to override it. The optional `energy(Y)` measures an invariant. The method imposes no energy condition. Use `model` to identify the equation and its parameters on restart.

*The local equation.* For the left action set $Y=G Y_0$ and $G'=A(Y,t) G$. Then $Y'=A(Y,t) Y$. Differentiating $G Y_0 G^(-1)$ with the same $G'$ gives the commutator. For these actions put $σ=1$, also for a custom left action. For $Y=Y_0 G$ take $G'=G A(Y,t)$ and $σ=-1$. With $g$ the selected map and $g(Ω) dot Y_0$ denoting its action, @lie-inverses now gives
$ Ω'=F(Ω,t)="d" g_(σ Ω)^(-1) (A(g(Ω) dot Y_0,t)), quad Ω(t_0)=0 . $ <lie-local>
Here $"d" g^(-1)$ denotes the inverse of the trivialised differential. For example, the left exponential rule uses $"dexp"_Ω^(-1)(A(exp(Ω) Y_0,t))$.

For a strictly lower triangular array $C$, nodes $c=C bold(1)$ and weights $b$, the rates and final increment are
$ Ω_i=h sum_(j<i) C_(i j) F_j , quad F_i=F(Ω_i,t_0+c_i h), quad Ω_* = h sum_i b_i F_i . $
Apply $g(Ω_*)$ once to $Y_0$ and reset the coordinates. The explicit midpoint, Kutta's third-order rule and the classical fourth-order rule give @lie-tableaux #source(<Butcher2016>,supplement:[p. 99]) #source(<Hairer2002>,supplement:[Algorithm IV.8.3]).

#figure(kind:table,placement:none,{
  set text(size:9pt)
  set par(justify:false)
  table(columns:(auto,auto,1fr,auto),align:(left,center,center,center),inset:4pt,
    table.header([*Method*],[*Nodes*],[*Rows of $C$ after the first*],[*Weights*]),
    [#name("RKMK2")],[$(0,1\/2)$],[$(1\/2)$],[$(0,1)$],
    [#name("RKMK3")],[$(0,1\/2,1)$],[$(1\/2),(-1,2)$],[$(1,4,1)\/6$],
    [#name("RKMK4")],[$(0,1\/2,1\/2,1)$],[$(1\/2),(0,1\/2),(0,0,1)$],[$(1,2,2,1)\/6$])
},caption:[The number of stages equals the order. Each row stops just before its diagonal. The default for a state-dependent generator is the fourth-order method.]) <lie-tableaux>

#proposition[For a smooth field and sufficiently small steps these formulas have orders two, three and four in either chart. If each sampled generator preserves the form infinitesimally, every stage motion and the final motion preserve it in exact arithmetic. Conjugation preserves the characteristic polynomial for any invertible step matrix.] <lie-structure>

#proof[In the ordinary Runge–Kutta order conditions write $⟨v⟩=b^T v$ and take powers and products of vectors componentwise. Substitution of the rows gives $⟨bold(1)⟩=1$, $⟨c⟩=1\/2$ in all three cases. The last two give $⟨c^2⟩=1\/3$, $⟨C c⟩=1\/6$, and the last gives
$ ⟨c^3⟩=1\/4, quad ⟨C c^2⟩=1\/12, quad ⟨c (C c)⟩=1\/8, quad ⟨C^2 c⟩=1\/24 . $
These are all the conditions through the stated orders. In exponential coordinates the first omitted power at order $p$ is at least $p$. Since each $Ω_i=O(h)$, the rate changes by $O(h^p)$. Induction over the explicit stages shows that the change in $Ω_*$ is $O(h^(p+1))$. The Cayley differential has no truncation. Smooth action on the state preserves the local order, and summation on a bounded interval loses one power of $h$. To see that each order is sharp, start a scalar left action at $Y_0=1$ and prescribe $Ω'=1+Ω$. This is a smooth generator near $Y=1$ in either chart. Set $Ω=g^(-1)(Y)$ and $A(Y)=g'(Ω)(1+Ω)\/g(Ω)$. The exact increment is $e^h-1$. With $p$ explicit stages the computed increment is a polynomial of degree at most $p$, so it misses the term of degree $p+1$.

Define $X^(star)=M^(-1) X^T M$. This operation reverses products. If $Ω^(star)=-Ω$ and $X^(star)=-X$, then $[Ω,X]^(star)=-[Ω,X]$ and $(Ω X Ω)^(star)=-Ω X Ω$. Thus every rate and every linear combination used in a stage stays in the algebra. The result follows from @lie-forms by induction. Finally $λ I-G Y_0 G^(-1)=G(λ I-Y_0)G^(-1)$ gives equality of the determinants for every $λ$.]

The library does not infer the algebra from a general generator. Check its defining identity and monitor the relevant defect. All members of #name("LieGroupMethod") use a fixed `step` without an embedded error estimate, relaxation along a chord or additive noise. Halve the step to test the phase even when the defect is small.

== Magnus and commutator-free exponential integrators <magnus-methods>

When the generator depends only on time, the motion can be found without evaluating a single intermediate state. Give #name("LinearNonautonomousProblem") a function `generator!(A,t)`, with the same units, actions and `model` convention as before. The Runge–Kutta methods still apply. The Magnus expansion approximates the logarithm of the motion directly #source(<Blanes2009>). It matters which rate acts first. For two successive constant rates the product for a left action is $exp(h_2 A_2) exp(h_1 A_1)$, which need not equal $exp(h_1 A_1+h_2 A_2)$.

#figure(kind:table,placement:none,{
  set text(size:9.5pt)
  set par(justify:false)
  table(columns:(auto,1fr,auto,auto),align:(left,center,center,center),inset:4pt,
    table.header([*Rule*],[*Gauss nodes*],[*Weights*],[*Cost*]),
    [#name("Magnus2")],[$1\/2$],[$1$],[$(1,0)$],
    [#name("Magnus4")],[$1\/2 ± sqrt(3)\/6$],[$(1,1)\/2$],[$(1,1)$],
    [#name("Magnus6")],[$1\/2-sqrt(15)\/10, 1\/2, 1\/2+sqrt(15)\/10$],[$(5,8,5)\/18$],[$(1,3)$],
    [#name("CommutatorFree4")],[$1\/2 ± sqrt(3)\/6$],[$(1,1)\/2$],[$(2,0)$])
},caption:[Sample at $t_0+c h$ in increasing order of the nodes $c$. The weights integrate the rate over a unit interval. The cost counts exponentials and commutators per step in that order. The last rule divides each weight between two exponentials.]) <lie-gauss>

*One exponential.* For one node the increment is $Ω_2=h A(t_0+h\/2)$. For two nodes call the earlier sample $A$ and the later one $B$. Writing $σ=-1$ for right multiplication and $σ=1$ otherwise, the default rule is
$ Ω_4=h\/2 (A+B)-σ (sqrt(3) h^2)/12 [A,B] . $ <lie-magnus-four>
For three nodes call the samples $X,Y,Z$ in that order. The middle letter here denotes a sample of the generator. Use the moments of #cite(<Blanes2000a>,supplement:[formula (41)]) in the three-bracket form of #cite(<Blanes2009>,supplement:[formulas (251) and (257)]),
$ a=h Y, quad b=(sqrt(15) h)/3 (Z-X), quad c=(10 h)/3 (Z-2 Y+X) . $
Two intermediate brackets leave just one bracket to evaluate in the sum
$ C_1 &= [a,b], quad C_2 = [a,2 c+σ C_1], \
  Ω_6 &= a+c/12+σ/240 [-20 a-c+σ C_1, b-σ C_2\/60] . $ <lie-magnus-six>
In each case apply $exp(Ω)$ to the state. If all samples commute, the logarithms reduce to the Gauss rules in @lie-gauss. The identity $a+c\/12=h(5 X+8 Y+5 Z)\/18$ is a quick check on the second difference.

*Two exponentials.* To avoid commutators, use the two samples of @lie-magnus-four. With #box[$w_±=1\/4 ± sqrt(3)\/6$], form
$ U=h(w_+ A+w_- B), quad V=h(w_- A+w_+ B) . $ <lie-cf>
Apply $exp(U)$ first and $exp(V)$ second. The left product is $exp(V) exp(U)$, the right product $exp(U) exp(V)$. These weights give the composition of #cite(<Blanes2000>,supplement:[formulas (11) and (12)]). For related methods see #cite(<Blanes2006>,supplement:[§3.2]) and for the extension to Lie-group actions see #cite(<Celledoni2003>).

#remark[*Two misprints in the fourth-order formulas.* In the review by #cite(<Blanes2009>,supplement:[pp. 204–205 and 218]), the centred moment of degree one in formula (247) is $h sqrt(3)(B-A)\/12$. The conversion in (249) multiplies it by twelve. Thus the second coefficient is $α_2=h sqrt(3)(B-A)$. The extra divisor twelve in (253) would weaken the commutator by that factor. The final expression (254) agrees with @lie-magnus-four for the left action.

With $α_1=h(A+B)\/2$, the product (292) has exponents $α_1\/2±α_2\/6$, exactly $V$ and $U$ in @lie-cf. The weights printed below (294) are $1\/2±sqrt(3)\/72$. Each pair sums to one, so a constant generator would advance by $2 h$. The weights in @lie-cf sum to one half and give a single step of length $h$.] <lie-blanes>

=== Why do the commutators have these coefficients?

#proposition[For a smooth generator the local errors in the one-exponential rules of @lie-gauss are $O(h^3)$, $O(h^5)$ and $O(h^7)$ respectively. The two-exponential rule has local error $O(h^5)$.] <lie-magnus-order>

#proof[Consider the left action first. Keep the centre $m=t_0+h\/2$ fixed. In the scaled coordinate $-1\/2 ⩽ x ⩽ 1\/2$ write
$ h A(m+h x) = sum_(j=1)^6 a_j x^(j-1) + O(h^7), quad a_j = h^j / (j-1)! A^((j-1))(m) . $
Call $j$ the degree of $a_j$. Reversing $h$ inverts the exact propagator, so its logarithm near the identity is odd in $h$. We need only degrees one, three and five.

Here is a direct way to determine the signs and factors without assuming a formula for the logarithm. A word $i w$ denotes the product $a_i$ followed by the product for $w$. Substitute the integral equation for the propagator into itself. The latest factor lies on the left, so the coefficients of its words satisfy
$ I_∅ (x)=1, quad I_(i w) (x)=integral_(-1\/2)^x u^(i-1) I_w (u) dif u . $
Writing $q_w=I_w (1\/2)$, expand $log(I+P)$ with $P$ the propagator minus the identity. The coefficient of a nonempty word is
$ l_w=sum_(r=1)^("length"(w)) (-1)^(r-1)/r sum_(w=w_1 … w_r) q_(w_1) … q_(w_r) , $ <lie-word>
where the inner sum cuts the word into nonempty consecutive pieces. For example $I_2 (x)=x^2\/2-1\/8$ gives $q_2=0$, $l_12=q_12=-1\/12$. For the word $113$ one obtains $q_113=1\/60$ and $l_113=1\/60-(1\/24+1\/24)\/2+1\/36=1\/360$.

At degree one the coefficient is one. At degree three the words $3,12,21$ have coefficients $(1,-1,1)\/12$. At degree five the same integrations give the following complete list apart from pure powers of $a_1$, which cancel beyond degree one since a constant rate integrates exactly.
#block(width:100%,breakable:false,{
  set text(size:9.5pt)
  set par(justify:false)
  align(center,table(columns:(auto,auto,auto),align:(left,center,right),inset:(x:9pt,y:3pt),
    table.header([*Words*],[*Numerators in order*],[*Denominator*]),
    [$5,14,41$],[$1,-1,1$],[$80$],
    [$23,32$],[$1,-1$],[$240$],
    [$113,131,311$],[$1,-2,1$],[$360$],
    [$122,212,221$],[$1,-2,1$],[$240$],
    [$1112,1121,1211,2111$],[$1,-3,3,-1$],[$720$]))
})
Collecting the words into brackets gives the exact logarithm through degree six,
$ Ω &= a_1 + a_3/12 - [a_1,a_2]/12 + a_5/80 - [a_1,a_4]/80 + [a_2,a_3]/240 \
    &quad + [a_1,[a_1,a_3]]/360 - [a_2,[a_1,a_2]]/240 + [a_1,[a_1,[a_1,a_2]]]/720 + O(h^7) . $ <lie-log>

The midpoint retains $a_1$. At the two Gauss nodes $h(A+B)\/2=a_1+a_3\/12+O(h^5)$ and $h^2 [A,B]=[a_1,a_2]\/sqrt(3)+O(h^5)$. Thus @lie-magnus-four agrees through degree four. For the three nodes,
$ a=a_1, quad b=a_2+3/20 a_4+O(h^6), quad c=a_3+3/20 a_5+O(h^7) . $
In @lie-magnus-six the outer bracket, after division by $240$, contributes
$ -[a,b]/12 + [b,c]/240 - [b,C_1]/240 + [a,C_2]/720 + O(h^7) . $
Indeed $C_1$ starts in degree three and $C_2$ in degree four. Substituting their definitions and the three expansions reproduces every term of @lie-log, including $3\/(20 dot 12)=1\/80$ in both terms involving $a_4$ or $a_5$.

Finally, expanding $log(exp(V)exp(U))$ through products of two factors gives $U+V+[V,U]\/2$, precisely @lie-magnus-four for $σ=1$. Each higher homogeneous term vanishes at $U=V$ since $log(exp(V)exp(V))=2 V$ locally. It thus contains a difference $U-V=O(h^2)$ and at least two more factors. Reversing the step exchanges $U$ and $-V$, so the logarithm is odd and degree four vanishes. Right multiplication reverses each word, changing the sign at each bracket as prescribed by $σ$. Smooth exponentiation and action preserve these local orders.]

=== A test in which the order of multiplication matters

Let $R(t)=exp(t L)$ be the rotation of @lie-circle and $D="diag"(1,-1)$. The expanding direction of $A(t)=L+R(t) D R(t)^T$ turns with time. Setting $y=R(t) z$ cancels $L$ and gives $z'=D z$. Starting from the first coordinate vector, the exact answer at time one is $e (cos 1,sin 1)^T$. A test with a fixed diagonal matrix would miss a wrong commutator sign entirely.

#figure(kind:table,placement:none,{
  set text(size:9.5pt)
  set par(justify:false)
  table(columns:(auto,auto,auto,auto),align:(left,right,right,right),
    table.header([*Method*],[$E(1\/8)$],[$E(1\/16)$],[$log_2 (E(1\/8)\/E(1\/16))$]),
    [`Magnus2`],[$9.310 times 10^(-3)$],[$2.336 times 10^(-3)$],[$1.994$],
    [`Magnus4`],[$5.813 times 10^(-5)$],[$3.653 times 10^(-6)$],[$3.992$],
    [`Magnus6`],[$2.179 times 10^(-7)$],[$3.420 times 10^(-9)$],[$5.993$],
    [`CommutatorFree4`],[$6.818 times 10^(-6)$],[$4.268 times 10^(-7)$],[$3.998$])
},caption:[The Euclidean error $E(h)$ at time one for the turning generator, measured in double precision. The last column estimates the global order from the unrounded errors.]) <lie-turning>

Each row of `errors` gives two errors and the observed order as in @lie-turning.

#block(breakable:false)[

```julia
using WaveTimeSteppers, LinearAlgebra

function rotating!(A, t)
    s, c = sincos(2t)
    A[1,1], A[1,2] = c, s - 1
    A[2,1], A[2,2] = s + 1, -c
end

function endpoint_error(method, h)
    p = LinearNonautonomousProblem(rotating!)
    y = [1.0, 0.0]
    evolve!(y, p, 1.0; method, step = h)
    return norm(y - exp(1.0) * [cos(1.0), sin(1.0)])
end

methods_to_test = (Magnus2(), Magnus4(), Magnus6(), CommutatorFree4())
errors = map(methods_to_test) do m
    e, f = endpoint_error(m, 1/8), endpoint_error(m, 1/16)
    order = log2(e/f)
    @assert abs(order - method_order(m)) < 0.01
    (e, f, order)
end
```
]

== Stiefel and symplectic Lagrangian frames <stiefel-methods>

Suppose a column grows like $e^(2 t)$ and its neighbour decays like $e^(-t)$. Following the two lengths directly soon becomes harder than following their logarithms $2 t$ and $-t$. Continuous QR factorisation keeps the directions in a real matrix $Q$ with $n$ rows and $k ⩽ n$ orthonormal columns. The set of these matrices is the Stiefel manifold. This separation gives a way to compute Lyapunov exponents #source(<Bridges2001c>,supplement:[formulas (1.3) and (4.4)]).

Give #name("StiefelProblem") a function `vector_field!(out,Q,t)`. Fill its first argument completely with finite entries and leave the frame unchanged. The default `mode = :qr` asks for the $n times n$ generator $A$ of $Y'=A Y$. The choice `:tangent` asks directly for the $n times k$ velocity $V=Q'$ with $Q^T V$ skew. The choice `:skew` asks for an $n times n$ skew matrix $S$ with $Q'=S Q$. The rates have units inverse to those of the independent variable. Each choice admits a `model` identifier.

=== Where does the growth go?

#proposition[Let $Y=Q R$ have full column rank, $Q^T Q=I_k$ and $R$ upper triangular with positive diagonal. Put $H=Q^T A Q$. The unique upper triangular $B$ giving a tangent velocity $V=A Q-Q B$ has entries
$ B_(i i)=H_(i i), quad B_(i j)=H_(i j)+H_(j i) quad (i<j), quad B_(i j)=0 quad (i>j) . $
The logarithms $ℓ_i=log R_(i i)$ satisfy $ℓ_i'=H_(i i)$.] <lie-qr>

#proof[Differentiation and right multiplication by $R^(-1)$ give $A Q=Q'+Q B$ with $B=R' R^(-1)$ upper triangular. The derivative of $Q^T Q$ is $H+H^T-B-B^T$. Setting it to zero fixes first the diagonal and then every entry above it, exactly as stated. Conversely this choice makes $V$ tangent at every orthonormal frame. The equation $R'=B R$ preserves triangularity. Only the diagonal factors contribute to each diagonal entry of the product, so $R'_(i i)=B_(i i) R_(i i)$. An initially positive diagonal stays positive, giving the logarithmic equation. Conversely, solving these two equations gives $(Q R)'=A Q R$, as required.]

Set `track_R = true` only in QR mode. Supply a tuple or named tuple in the order `(Q, log_diag_R)` with a vector of $k$ natural logarithms in the same real precision as $Q$. Start with zeros for $R=I$. A Runge–Kutta step adds $h sum_j b_j H_(i i)^(j)$ to $ℓ_i$, using the same stages as the frame. Midpoint uses the final midpoint evaluation. The method never forms the exponentially large lengths or the off-diagonal entries of $R$. This removes overflow due to exponentiating a representable logarithm. The rates and sums themselves must still be finite. A change in $ℓ_i$ divided by elapsed time is a finite-time growth rate. Convergence to a Lyapunov exponent is a separate long-time question.

=== Turning a velocity into a rotation

To apply @lie-local we need a skew generator with $S Q=V$. For an ordinary frame put $K=Q^T V$, $Z=(V-Q K\/2) Q^T$ and $S=Z-Z^T$. Since $K^T=-K$, we have $Z Q=V-Q K\/2$ and $Z^T Q=-Q K\/2$. Their difference gives $V$. This leaves freedom to rotate the orthogonal complement when its dimension exceeds one.

For a Lagrangian frame choose `symplectic = true`, take $n=2 k$ and require $Q^T J Q=0$ as well as $Q^T Q=I_k$. The columns then span a point of the Lagrangian Grassmannian. This geometry enters the computation of the Maslov index #source(<Chardard2011a>,supplement:[formulas (2.2) to (2.5)]) and the symplectic Evans function #source(<Chardard2015>,supplement:[formula (12.9)]). A QR generator must be Hamiltonian. A supplied skew generator must also be Hamiltonian. A supplied tangent velocity must make $Q^T J V$ symmetric. In QR mode this follows since $Q^T J V=Q^T J A Q$ and $J A$ is symmetric.

#block(breakable:false)[
#proposition[For a Lagrangian frame and a tangent velocity $V$, there is a unique skew-symmetric Hamiltonian matrix sending $Q$ to $V$. With $P=[Q quad J Q]$ and $Z=V Q^T$, it is
$ S=[V quad J V] P^T = Z+J Z J^T . $
Both $exp(h S)$ and $"cay"(h S)$ preserve orthonormality and the Lagrangian condition for every real $h$.] <lie-lift>
]

#proof[The identity $J^T J=I$ gives $(J Q)^T J Q=I_k$. The cross blocks of $P^T P$ vanish and $P$ is square, so $P$ is orthogonal. A skew matrix is Hamiltonian exactly when $J S=S J$. Its action on $Q$ then forces $S J Q=J V$. These two actions determine the matrix on a complete basis and give the displayed candidate. It commutes with $J$ on both halves of the basis since $J^2=-I$.

Differentiating the two constraints gives $K=Q^T V=-K^T$ and $D=Q^T J V=D^T$. In the basis $P$ the candidate has matrix
$ P^T S P=mat(K,D;-D,K) . $
This matrix is skew, proving existence as well as uniqueness. By @lie-forms the motion $G$ preserves $I$ and $J$. Thus $(G Q)^T G Q=I_k$ and $(G Q)^T J G Q=0$. The Cayley denominator is always invertible because $S$ is skew.]

Here the word Hamiltonian means $S^T J+J S=0$. The term _skew-Hamiltonian_ would mean $S^T J=J S$, a different condition. The implementation takes the skew part of $Z+J Z J^T$. This gives the same matrix on the frame and still commutes with $J$ when an intermediate argument lies off the manifold.

=== Which frame step should I use?

The default #name("StiefelRKMK4") uses @lie-tableaux with four stages and `retract = :exp`. Choosing `retract = :cayley` gives the same fourth-order method as #name("StiefelCayley")`(4)`. The call `StiefelCayley()` defaults to order two, the explicit midpoint rule in Cayley coordinates. The only allowed positional orders are two and four. The lifts stay in the appropriate algebra, so @lie-structure applies at each stage.

For a symmetric step use #name("StiefelMidpoint"). The implicit midpoint rule #source(<Hairer2002>,supplement:[p. 30]) gives
$ M=(Q_0+Q_1)\/2, quad Q_1-Q_0=h S(M,t_0+h\/2) M . $
Solving for the endpoint with the rate held fixed gives $Q_1="cay"(h S) Q_0$. Consequently each iterate for the endpoint is a group action. Interchanging the endpoints and changing the sign of $h$ leaves the equation unchanged. For a smooth extension of the field the exact midpoint differs from the average of the exact endpoints by $O(h^2)$. Multiplication by $h$ and the midpoint quadrature error give a local residual $O(h^3)$. The derivative of the equation in $Q_1$ is the identity plus $O(h)$, giving order two on the nearby solution branch.

Start the iteration at $M=Q_0$. Evaluate the Cayley endpoint and replace $M$ by the new average until its largest entrywise change is at most $4 ε$ in the step precision. The limit is the larger of 64 and twice the precision in bits. A `DomainError` calls for a shorter step. The average can lie off the manifold, so the field must extend there. The tangent test in this iteration applies only at the initial frame. Solver tolerance and rounding limit time reversibility.

*Measuring drift.* The function #name("orthogonality_error") returns $norm(Q^star Q-I)_2$ using the conjugate transpose. For a real frame with an even number of rows, write $Q=mat(U;V)$ in equal halves. The function #name("symplectic_frame_error") returns
$ max(norm(Q^T Q-I)_2,norm(U^T V-V^T U)_2) . $
Both norms are spectral. A finite starting frame must have the relevant defect at most $128 n ε$ in its own precision. Each scalar field identity is checked against $128 n ε$ times the largest absolute entry of the supplied field. Incompatible dimensions raise `DimensionMismatch` and violations of the field or frame conditions give `ArgumentError`. If the norm iteration in extended precision fails to converge, check the data or raise the precision.

=== Checking the frame and the motion separately

Start along the expanding coordinate of $A="diag"(2,-1)$. The frame is stationary and its logarithm must reach four at time two. Replacing the initial column by the other coordinate instead gives minus two. Either column alone is a Lagrangian frame in this plane.

```julia
using WaveTimeSteppers
p = StiefelProblem((A, Q, t) -> (A .= [2 0; 0 -1]); track_R = true)
Q = reshape([1.0, 0.0], 2, 1)
growth = zeros(1)
evolve!((Q, growth), p, 2.0; step = 0.25)
@assert orthogonality_error(Q) == 0
@assert growth ≈ [4.0]
```

Now start with two columns in four dimensions and set $V=J Q$. The identity $J^2=-I$ gives $Q(t)=Q(0) cos t+J Q(0) sin t$. The lift is $J$ on the manifold by uniqueness. Thus the exponential method follows this motion to rounding accuracy. The midpoint method also keeps both frame constraints, but the phase error remains visible just as in @lie-circle.

#block(breakable:false)[
```julia
using WaveTimeSteppers, LinearAlgebra

I₂ = Matrix{Float64}(I, 2, 2)
O = zeros(2, 2)
J = [O I₂; -I₂ O]
Q = [I₂; O]
p = StiefelProblem((V, Q, t) -> mul!(V, J, Q);
                   mode = :tangent, symplectic = true)
exact = [cos(1.0)*I₂; -sin(1.0)*I₂]
X = copy(Q)
evolve!(Q, p, 1.0; step = 1/8)
evolve!(X, p, 1.0; method = StiefelMidpoint(), step = 1/8)
@assert Q ≈ exact
@assert max(symplectic_frame_error(Q), symplectic_frame_error(X)) < 1e-13
@assert 0.0072 < norm(X - exact) < 0.0073
```
]

With eight steps the Frobenius distance of the midpoint frame from the exact frame is about $0.00728$, while both constraint defects are below $10^(-13)$. A small defect answers the question of admissibility. The error in the motion still needs its own test.
