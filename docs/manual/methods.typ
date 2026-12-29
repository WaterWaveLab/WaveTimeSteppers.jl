// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#let source = cite.with(form: "normal")
#let step(title) = [_#title._]

// The tables of coefficients come from the data of the library. A name such as a₃₁ in them becomes a symbol of the text.
#let symbols(body) = {
  let low = "₀₁₂₃₄₅₆₇₈₉".clusters()
  show regex("[abc]⋆?[₀₁₂₃₄₅₆₇₈₉]+(,[₀₁₂₃₄₅₆₇₈₉]+)?"): it => {
    let letters = it.text.clusters()
    let star = letters.at(1) == "⋆"
    let index = letters.slice(if star { 2 } else { 1 }).map(x => if x == "," { "," } else { str(low.position(l => l == x)) }).join()
    math.equation(math.attach(math.italic(letters.first()), b: index, t: if star { sym.star }))
  }
  body
}
#let marks = ("b": $b$, "b⋆": $b^star$)
#let butcher(key) = {
  let (head, ..rows) = data.tables.at(key)
  let (stages, results) = (rows.filter(r => r.first() not in marks), rows.filter(r => r.first() in marks))
  set text(size: 9pt)
  set par(justify: false)
  table(columns: head.len(), stroke: none, inset: (x: 3.6pt, y: 3.4pt), align: right,
    table.vline(x: 1, stroke: 0.5pt), ..stages.flatten(),
    table.hline(stroke: 0.5pt), ..results.map(r => (marks.at(r.first()), ..r.slice(1))).flatten())
}
#let coefficients(key) = {
  let (head, ..rows) = data.tables.at(key)
  set text(size: 9pt)
  set par(justify: false)
  table(columns: (auto, auto, 1fr), align: left, inset: (x: 5pt, y: 3.4pt),
    table.header(..head.map(strong)), ..rows.map(((i, c, a)) => (marks.at(i, default: i), c, symbols(a))).flatten())
}

= The methods, written out <methods>

This chapter writes out every Lawson and exponential method of the library: its formula and its coefficients, the reason for its order, the way it judges its own error, what a step costs and who found it (the stiff, geometric, Lie-group and high-order families follow in @stiff-imex through @high-order). With these pages and a pencil, or another programming language, you can rebuild each of them. @split says which waves a method suits and @choice leads from a wave to a call, so that a first reading may pass over this chapter and return to it with a question. @glance shows them side by side. The next sections explain its columns.

#figure(kind:table,placement:none,{
  let (head, ..rows) = data.tables.methods
  set text(size: 9pt)
  set par(justify: false)
  table(columns: (auto, 0.7fr, 1.3fr, 1.15fr, 1.35fr, 1.15fr, 1.05fr, 1.1fr), align: (left, ..(right,) * 7), inset: (x: 4pt, y: 3.4pt),
    table.header(..head.map(strong)), ..rows.flatten())
},caption:[The methods of the library, without noise and without relaxation. The calls to $N$ in one step are counted once with a tolerance and once with equal steps, in a run under way. The two limits are the largest $abs(h μ)$ up to which a part $μ u$ of the force does not make an undamped wave with one rate grow, for a shift of the frequency and for a damping (@lawson-order). A zero means that the smallest shift already makes it grow a little. The last column is the error constant of @error-constant. For the exponential methods these three columns hold at $h L = 0$.]) <glance>

== What does the order of a method mean? <order-of-a-method>

One step of length $h$ replaces the exact state $u(t+h)$ by a computed one. A method has the _order_ $p$ when, for every smooth equation, the two differ by $O(h^(p+1))$ after one step from exact data, and $p$ is the largest number with this property. In the usual bound for the whole run one power is lost, because a run of duration $T$ makes $T\/h$ such errors.

#proposition[Let a step of length $h>0$ turn the state $v$ at time $t$ into $Phi_h (v,t)$. Suppose that $abs(Phi_h (u(t),t) - u(t+h)) ⩽ C h^(p+1)$ along the exact solution $u$, and that $abs(Phi_h (v,t) - Phi_h (w,t)) ⩽ (1 + Λ h) abs(v-w)$ with $Λ>0$ for all states in a set that contains the exact and the computed ones. After $n$ steps from the exact start the error is at most $C h^p (e^(Λ n h) - 1)\/Λ$.
] <run-error>

#proof[Let $e_n$ be the error after $n$ steps, $e_0 = 0$. A step from the computed state and one from the exact state end at most $(1+Λ h) e_n$ apart, and the second one misses the solution by at most $C h^(p+1)$. Hence $e_(n+1) ⩽ (1+Λ h) e_n + C h^(p+1)$. Repeated from $e_0=0$ this gives
$ e_n ⩽ C h^(p+1) sum_(j=0)^(n-1) (1+Λ h)^j = C h^p ((1+Λ h)^n - 1)/Λ ⩽ C h^p (e^(Λ n h)-1)/Λ, $
where the last step uses $1+x ⩽ e^x$.]

This is the classical argument #source(<Hairer1993a>, supplement: [p. 162]). For the methods that integrate the linear part exactly the free motion enters $Phi_h$ through $e^(h L)$. It does not amplify a wave with one rate that turns or decays. A pair of fields calls for a norm that fits its matrix, such as the square root of a positive quadratic energy. The number $C$ depends on the force, on the solution and in general on $L$. When a wave turns or decays far within one step, a small power of $h$ can therefore be hidden in $C$, and the order seen in a computation falls (@strong-damping).

*The classical formulas.* For an equation $v' = f(v,t)$ an explicit formula of Runge and Kutta computes, with $V_1 = v_0$,
$ V_j = v_0 + h sum_(l<j) a_(j l) F_l, quad F_j = f(V_j, t + c_j h), quad v_1 = v_0 + h sum_j b_j F_j . $ <classical>
Each _stage_ $V_j$ stands at the fraction $c_j = sum_l a_(j l)$ of the step, its node. The numbers $b_j$ are the weights of the result. A table shows the nodes on the left, the coefficients of each stage in its row and the weights below a line. The method `ClassicalRK4()` uses the classical four stages directly on $f(u,t)=L u+N(u,t)$.

When does such a formula have order $p$? Expand the exact and the computed state in powers of $h$. Every term is a derivative of $f$ into which other values of $f$ and of its derivatives are inserted, and such a term can be drawn as a tree. A vertex is a factor $f$, and each branch that leaves it inserts one factor into one of its derivatives. Both expansions contain the same trees with different numbers in front of them. The conditions for order $p$ say that these numbers agree for all trees with at most $p$ vertices. A force that depends on time gets the time as a further variable with the derivative one, whose values in the stages are the sums of the rows.

Let $abs(τ)$ be the number of vertices of the tree $τ$. For the tree with one vertex put $Phi_j = 1$ and $γ = 1$. If the root of $τ$ carries the branches $τ_1, ..., τ_m$, put
$ Phi_j (τ) = product_(i=1)^m sum_l a_(j l) Phi_l (τ_i), quad γ(τ) = abs(τ) product_(i=1)^m γ(τ_i) . $ <tree-weights>
By a theorem of Butcher the formula has order $p$ or more if and only if $sum_j b_j Phi_j (τ) = 1\/γ(τ)$ for every rooted tree with at most $p$ vertices #source(<Hairer1993a>, supplement: [Theorem 2.13, p. 153]).

#drawing("trees",width:100%,caption:[The eight rooted trees with at most four vertices, the root below, and their conditions. A formula of Runge and Kutta has order four when it satisfies all of them.]) <fig-trees>

Orders one to nine take 1, 2, 4, 8, 17, 37, 85, 200 and 486 conditions #source(<Hairer1993a>, supplement: [Table 2.3, p. 154]). The tests of the library compute all of them for each of its Lawson pairs, up to the order of each of the two results, in numbers of 77 digits, and #name("LawsonRungeKutta") grows the trees for a formula that you bring. Up to order four this book needs no citation. For $L=0$ the proof of @etd-order below is a derivation of the eight conditions of @fig-trees.

*What the order leaves.* The first terms that a formula misses carry $h^(p+1)$, one for each tree with $p+1$ vertices. Let $σ(τ)$ be the number of symmetries of a tree. It is one for a single vertex, and otherwise the product of the $σ$ of the branches and of $k!$ for each group of $k$ equal branches. The coefficient of the missed term is $(1\/γ - sum_j b_j Phi_j)\/σ$. In #cite(<Hairer1993a>, supplement: [Eqs. (3.11) and (3.12), p. 158]), it is written as $α (1 - γ sum_j b_j Phi_j)\/#box[$(p+1)!$]$, where $α = (p+1)!\/(γ σ)$ counts the ways to number the vertices of the tree from the root upwards. We measure all of them by one number, the _error constant_
$ (sum_(abs(τ)=p+1) 1/σ(τ)^2 (1/γ(τ) - sum_j b_j Phi_j (τ))^2)^(1\/2) . $ <error-constant>
Two methods of the same order and the same cost can be compared by it on a smooth problem with short steps.

*The estimate.* A pair of formulas computes a second result $u_1^star$ with other weights $b_j^star$ from the same forces. Its companion has order $p-1$ in the built-in pairs. The difference $u_1 - u_1^star$ is then what the companion misses, up to $O(h^(p+1))$, and is $O(h^p)$. The run goes on from the better value $u_1$. For short steps this error is as a rule larger than that of $u_1$, so that a step is judged by more than its own error. A wave for which the first missed term of the companion vanishes is the exception, and @estimate shows such waves.

== When does a classical formula become a method of Lawson? <lawson-tables>

The answer is short: always. The variable $v(s) = e^(-s h L) u(t+s h)$ no longer contains the free motion (@identity), and the method of @lawson is the formula of @classical applied to its equation. It keeps the order, and the free motion alone costs no truncation error.

#proposition[Let $L$ be fixed and $N$ smooth. (a) A classical formula of order $p$ gives a method of Lawson of order $p$. (b) For $u' = λ u + μ u$ with $μ u$ in the remainder, one step multiplies $u$ by $e^(h λ) R(h μ)$, where
$ R(ζ) = 1 + sum_(m⩾1) r_m ζ^m, quad r_1 = sum_j b_j, quad r_2 = sum_(j,l) b_j a_(j l), quad r_3 = sum_(j,l,q) b_j a_(j l) a_(l q), quad ... $ <stability-function>
is a polynomial and depends on the formula alone. For a formula of order $p$ one has $r_m = 1\/m!$ up to $m=p$.
] <lawson-order>

#proof[(a) In the time $τ = s h$ since the start of the step the equation for $v$ is $dif v\/dif τ = e^(-τ L) N(e^(τ L) v, t+τ)$. Its right side is smooth and does not depend on $h$. One step of the formula therefore misses $v$ by $O(h^(p+1))$, and $u_1 = e^(h L) v_1$ multiplies this error by a bounded matrix. (b) Here $e^(-τ λ) μ e^(τ λ) v = μ v$, and the formula is applied to $v' = μ v$. Insert the stages into each other in $v_1 = v_0 + h μ sum_j b_j V_j$ and $V_j = v_0 + h μ sum_l a_(j l) V_l$. Each insertion adds one factor $h μ$ and one sum over earlier stages, and this ends after finitely many insertions, because the first stage is $v_0$. This gives @stability-function. The exact factor is $e^(h μ)$, from which a formula of order $p$ differs by $O(h^(p+1))$, so that the first coefficients are those of the exponential.]

For $"Re" λ = 0$ the stability therefore depends on $h μ$ alone, on the force that stays in $N$, and no longer on the free motion. Let the interaction shift the frequency of a wave, $μ = i α$ with real $α$, and put $y = h α$. For the classical method $R(ζ) = 1+ζ+ζ^2\/2+ζ^3\/6+ζ^4\/24$, and
$ abs(R(i y))^2 = (1 - y^2/2 + y^4/24)^2 + (y - y^3/6)^2 = 1 - (y^6 (8-y^2))/576 . $ <classical-limit>
The wave does not grow as long as $abs(h α) ⩽ 2 sqrt(2)$. A formula of order five has $r_m = 1\/m!$ up to $m=5$, and the same expansion gives
$ abs(R(i y))^2 = 1 - 2 (r_6 - 1/720) y^6 + O(y^8) . $ <fifth-limit>
It therefore damps a small shift if $r_6 > 1\/720$, as the formulas of Dormand and Prince ($r_6 = 1\/600$) and of Tsitouras ($r_6 ≈ 0.001432$) do, and amplifies it if $r_6 < 1\/720$, as that of Cash and Karp does ($r_6 = 1\/800$). The leading growth is slow, $y^6\/7200$ of the amplitude in a step. @fig-regions shows the regions around zero in which a wave does not grow.

#drawing("regions",width:100%,caption:[The upper half of the region around zero in which $abs(R(h μ)) ⩽ 1$ and a force $μ u$ in the remainder does not make a wave grow. The lower half is its mirror image. On the left stand the formulas of orders three to five, on the right those of Verner. The free motion does not enter.]) <fig-regions>

*Two ways to compute one step.* The first carries every force back to the start of the step. With $K_j = e^(-c_j h L) N_j$ it reads
$ U_j = e^(c_j h L) (u_0 + h sum_(l<j) a_(j l) K_l), quad u_1 = e^(h L) (u_0 + h sum_j b_j K_j) . $
With strong damping the factor $e^(-c_j h L)$ would overflow. The second way travels with the stages. Before stage $j$ it multiplies the state $u_0$ and all forces still needed by $e^((c_j - c_(j-1)) h L)$. A last factor carries them to the end of the step. For a damped wave with one rate none of these factors exceeds one if the nodes do not decrease and none lies beyond one. The library takes the first way when no wave of the problem decays or grows and, for pairs of fields, every matrix has zero trace. Otherwise all waves take the second way. A formula with a node smaller than the one before it, or larger than one, would need growing factors in the second way as well. This concerns #name("LawsonCashKarp54") and the orders seven to nine of #name("LawsonVerner"). The library refuses them for waves that decay in the direction of the step. Rounding alone can give the eigenvalues $x plus.minus r$ of a pair a real part. One of modulus at most $8 ε (abs(x)+abs(r))$ counts as zero, where $ε$ is the distance from one to the next number.

*The classical method and its companion.* The classical four-stage formula of Kutta #cite(<Hairer1993a>, supplement: [p. 138], form: "normal") stands on the left of @small-tables. Its four forces do not allow a companion of order three beside the weights themselves (@estimate). The pair #name("LawsonRK43") therefore evaluates one more force, at three quarters of the step, from the stage with $a_(4 2) = 3\/4$. Its companion with the weights 2/9, 1/3 and 4/9 is a formula of Ralston, which #cite(<Bogacki1989>, supplement: [Eq. (2.6), p. 322]) take as their main formula and which shares the first two stages with the classical method. Its order three follows from $2\/9+1\/3+4\/9 = 1$, $1\/3 dot 1\/2 + 4\/9 dot 3\/4 = 1\/2$, $1\/3 dot 1\/4 + 4\/9 dot 9\/16 = 1\/3$ and $4\/9 dot 3\/4 dot 1\/2 = 1\/6$.

#figure(kind:table,grid(columns:2,column-gutter:12mm,align:horizon,butcher("tableauRK43"),butcher("tableauBS32")),caption:[Left, the classical method with the companion of #name("LawsonRK43"), whose fourth stage serves the estimate alone. The method #name("LawsonRK4") leaves out this stage and the last row. Right, #name("LawsonBS32"). Empty places are zeros.]) <small-tables>

*Pairs whose last stage is the result.* In #name("LawsonBS32"), #name("LawsonDP54") and #name("LawsonTsit54") the last stage has the node one and the weights $b_j$ of the main formula as its coefficients. This stage is therefore the result, and its force is the first one of the next step. A step costs one call less than the number of stages once the run is under way, namely three, six and six. The bottom row of @small-tables on the right gives the companion of order two of Bogacki and Shampine (their p. 324).

*Pairs of order five.* The pair of #cite(<Cash1990>, supplement: [Eq. (5), p. 206]) uses six forces for both formulas (@ck-table), while #cite(<Dormand1980>, supplement: [Table 2, p. 23]) use seven, of which the last serves again (@dp-table). The construction of #cite(<Tsitouras2011>, supplement: [Table 1, p. 772]) solved the conditions for seven stages with fewer simplifying assumptions and found a pair with the smallest error constant of the three (@glance). He prints rounded numbers. We keep his values $c_2 = 161\/1000$, $c_3 = 327\/1000$, $c_4 = 9\/10$ and $b_2 = 1\/100$ and the last weight $1\/66$ of his companion, and compute all others to 84 digits from the order conditions and his simplifying assumption (2) on p. 771. @long-tables prints twenty of them. In his table the column headed $hat(b)$ gives rounded differences $b_j - b_j^star$ up to the sixth.

#figure(kind:table,butcher("tableauCashKarp"),caption:[The pair #name("LawsonCashKarp54").]) <ck-table>

#figure(kind:table,butcher("tableauDormandPrince"),caption:[The pair #name("LawsonDP54"). The last stage is the result.]) <dp-table>

*Pairs of orders six to nine.* The family of #cite(<Verner1978>, supplement: [Tables 5 to 8, pp. 786--789]) constructs pairs of orders 6(5), 7(6), 8(7) and 9(8) with 8, 10, 13 and 16 stages. The method #name("LawsonVerner") takes the row of the higher order as the result. In the pair of order six we have exchanged the sixth and the seventh stage, which do not use each other, so that no node is smaller than the one before it. The pair of order nine evaluates the force at $4\/3$ of the step, beyond its end. All coefficients stand in @long-tables.

*Earlier work.* The integrating factor with a formula of Runge and Kutta is the idea of #cite(<Lawson1967>, supplement: [p. 374]).

== How is an exponential method built? <exponential-tables>

An exponential method is the formula of @classical with functions of $z = h L$ in place of the numbers and with the exact motion of the free waves,
$ U_j = e^(c_j z) u_0 + h sum_(l<j) a_(j l) (z) N_l, quad N_l = N(U_l, t + c_l h), quad
  u_1 = e^z u_0 + h sum_j b_j (z) N_j . $ <etd-step>
A single rule gives the weights: replace the force by a polynomial in time through values already known, and integrate it exactly, up to the end of the step for the result and up to the fraction $c$ for a stage. By @weights a constant force $N_1$ and the line through $N_1$ at the start and a value $A$ at the fraction $θ$ contribute
$ c h thin φ_1 (c z) N_1 quad "and" quad c h thin φ_1 (c z) N_1 + (c^2 h)/θ thin φ_2 (c z) (A - N_1) . $ <line>

*The result.* The methods of Cox and Matthews and of Krogstad end with the parabola of @parabola through $N_1$ at $0$, $(N_2+N_3)\/2$ at $1\/2$ and $N_4$ at $1$. In the notation of @weights it has $P_0 = N_1$, $P_1 = -3 N_1 + 2 (N_2+N_3) - N_4$ and $P_2 = 4 N_1 - 4 (N_2+N_3) + 4 N_4$. Hence
$ b_1 = φ_1 - 3 φ_2 + 4 φ_3, quad b_2 = b_3 = 2 φ_2 - 4 φ_3, quad b_4 = 4 φ_3 - φ_2 $ <etd-weights>
at $z$. For $z=0$ these are the classical weights $1\/6$, $1\/3$, $1\/3$ and $1\/6$. The method of Hochbruck and Ostermann uses the same parabola with the value $N_5$ of a fifth stage in the middle, whose weight is $b_5 = 4 φ_2 - 8 φ_3$, and has $b_2 = b_3 = 0$.

*The stages.* All three methods reach the middle of the step first with the constant force $N_1$. Then they differ. The stages of #cite(<Cox2002>, supplement: [Eqs. (26) to (29), p. 436]) keep to constant forces. Their third stage repeats the half step with $N_2$. The fourth goes on from $U_2$ with the force $2 N_3 - N_1$, which the line through $N_1$ and $N_3$ reaches at the end of the step. The scheme of #cite(<Krogstad2005>, supplement: [Eq. (51), p. 80]) takes lines. The third stage uses the line that starts at $N_1$ and has the mean $N_2$ over the half step, so that $θ=1\/4$ in @line. The fourth uses the line through $N_1$ and $N_3$, with $θ = 1\/2$. The method of #cite(<Hochbruck2005>, supplement: [Eq. (5.19), p. 1087]) draws this last line through $N_1$ and the mean $(N_2+N_3)\/2$, and adds the fifth stage
$ a_(5 2) = a_(5 3) = 1/2 φ_2 (z/2) - φ_3 (z) + 1/4 φ_2 (z) - 1/2 φ_3 (z/2), quad a_(5 4) = 1/4 φ_2 (z/2) - a_(5 2), $ <fifth-stage>
with $a_(5 1) = φ_1 (z\/2)\/2 - 2 a_(5 2) - a_(5 4)$. We derive it after the next theorem. @etd-tables collects the coefficients.

#let half(m) = $macron(φ)_#m$
#let grid-of(..cells) = table(columns: 5, stroke: none, inset: (x: 5pt, y: 4.5pt), align: left, table.vline(x: 1, stroke: 0.5pt), ..cells)
#figure(kind:table,block[
  #set text(size:9.5pt)
  #set par(justify:false)
  #grid(columns:2,column-gutter:10mm,row-gutter:5mm,align:bottom+left,
    grid(row-gutter:1.5mm,[*Cox and Matthews*],grid-of(
      $0$,[],[],[],[],
      $1\/2$,$half(1)\/2$,[],[],[],
      $1\/2$,$0$,$half(1)\/2$,[],[],
      $1$,$φ_1-half(1)$,$0$,$half(1)$,[])),
    grid(row-gutter:1.5mm,[*Krogstad*],grid-of(
      $0$,[],[],[],[],
      $1\/2$,$half(1)\/2$,[],[],[],
      $1\/2$,$half(1)\/2-half(2)$,$half(2)$,[],[],
      $1$,$φ_1-2φ_2$,$0$,$2φ_2$,[])),
    grid(row-gutter:1.5mm,[*Hochbruck and Ostermann*],grid-of(
      $0$,[],[],[],[],
      $1\/2$,$half(1)\/2$,[],[],[],
      $1\/2$,$half(1)\/2-half(2)$,$half(2)$,[],[],
      $1$,$φ_1-2φ_2$,$φ_2$,$φ_2$,[],
      $1\/2$,$a_(5 1)$,$a_(5 2)$,$a_(5 2)$,$a_(5 4)$)),
    grid(row-gutter:1.5mm,[*Heun*],grid-of(
      $0$,[],[],[],[],
      $1$,$φ_1$,[],[],[],
      table.hline(stroke:0.5pt),[],$φ_1-φ_2$,$φ_2$,[],[])))
],caption:[The stages of the exponential methods, with the node of each stage on the left. The functions $φ_m$ have the argument $z = h L$, and those with a bar have $z\/2$. The first two end with the weights of @etd-weights. In the third the fifth stage has the row of @fifth-stage and takes the sum of the two middle weights.]) <etd-tables>

*The method of order two.* The method #name("ETDHeun21") goes to the end of the step with the constant force $N_1$, and then uses the line through $N_1$ and the force $N_2$ found there #source(<Cox2002>, supplement: [Eqs. (20) and (22), p. 435]). The first of the two results is its companion. For $z=0$ it is the method of Heun.

== Why do they have order four? <exponential-order>

Cox and Matthews let a computer algebra package confirm the order of their method (their p. 436). A pencil is enough. Each stage misses the exact state at its own time by a little, and the result adds these defects up. The next theorem measures them by two functions for each stage and names the sums that must vanish. We say that a step has the _order_ $p$ or more when it misses the solution by $O(h^(p+1))$ from exact data, for every smooth force and every matrix $L$ that does not depend on $h$.

#theorem[_The order of an exponential step._ In @etd-step take fixed real nodes and finite real linear combinations of $φ_m (c z)$ with real $c$ as coefficients. Require the order for every fixed matrix $L$ and smooth $N$. A complex field counts as two real ones. Suppose that for every $z$ each stage follows a constant force exactly, and the result a force that is a parabola in time,
$ sum_l a_(j l) (z) = c_j φ_1 (c_j z), quad sum_j b_j (z) c_j^m = m! thin φ_(m+1) (z) quad (m = 0, 1, 2). $ <exact-forces>
Measure what stage $j$ misses under forces $s$ and $s^2$, where $s$ is the time since the step began, by
$ ψ_j (z) = sum_l a_(j l) (z) c_l - c_j^2 φ_2 (c_j z), quad
  χ_j (z) = sum_l a_(j l) (z) c_l^2 - 2 c_j^3 φ_3 (c_j z) . $ <stage-defects>
The step has order three or more if and only if $sum_j b_j ψ_j = 0$ at $z = 0$. It has order four or more if and only if, in addition, the following numbers take the values written here at $z = 0$, where a prime denotes the derivative in $z$:
$ sum_j b_j c_j^3 = 1/4, quad
  sum_j b_j c_j ψ_j = sum_j b_j χ_j = sum_(j,l) b_j a_(j l) ψ_l = sum_j b'_j ψ_j = sum_j b_j ψ'_j = 0 . $ <order-four>
] <etd-order>

#proof[Write $g(s) = N(u(t+s), t+s)$ for the force along the exact solution, with the derivatives $dot(g)$, $dot.double(g)$ and $dot.triple(g)$ at $s=0$. Let $J(s)$ be the matrix of derivatives of $N$ in $u$ along the same solution, with $J = J(0)$ and $dot(J) = J'(0)$. It is linear over the real numbers, which is why the factors have to be real. A function of $z$ without its argument stands at $z=0$.

#step[The stages with exact forces] By @phi, $integral_0^τ e^((τ-s) L) s^m\/m! dif s = τ^(m+1) φ_(m+1) (τ L)$. The exact solution at the time of stage $j$ is therefore
$ u(t + c_j h) = e^(c_j z) u_0 + h (c_j φ_1 (c_j z) g(0) + c_j^2 φ_2 (c_j z) h dot(g) + c_j^3 φ_3 (c_j z) h^2 dot.double(g)) + O(h^4) . $
Were the stage computed with the exact forces $g(c_l h) = g(0) + c_l h dot(g) + (c_l h)^2 dot.double(g)\/2 + O(h^3)$, it would miss this value by $h^2 ψ_j (z) dot(g) + h^3 χ_j (z) dot.double(g)\/2 + O(h^4)$, because the first relation of @exact-forces cancels the terms with $g(0)$.

#step[The stages with their own forces] Let $Δ_j = U_j - u(t + c_j h)$. The first stage has $Δ_1 = 0$, and by induction on $j$ every $Δ_j$ is $O(h^2)$. Therefore $N_l - g(c_l h) = J(c_l h) Δ_l + O(h^4) = J Δ_l + O(h^3)$, and
$ Δ_j = h^2 ψ_j (z) dot(g) + h^3 (1/2 χ_j dot.double(g) + sum_l a_(j l) ψ_l J dot(g)) + O(h^4) . $

#step[The result] With exact forces the result would miss $u(t+h)$ by the sum over $m = 0, ..., 3$ of $h^(m+1)\/m!$ times $(sum_j b_j (z) c_j^m - m! φ_(m+1) (z)) g^((m)) (0)$, up to $O(h^5)$. The second relation of @exact-forces cancels the terms with $m ⩽ 2$. Since $3! φ_4 (0) = 1\/4$, the last one leaves $h^4 (sum_j b_j c_j^3 - 1\/4) dot.triple(g)\/6 + O(h^5)$. The errors of the stages add $h sum_j b_j (z) (J + h c_j dot(J)) Δ_j + O(h^5)$. Insert $b_j (z) = b_j + h b'_j L + O(h^2)$ and $ψ_j (z) = ψ_j + h ψ'_j L + O(h^2)$ and collect the powers of $h$:
$ u_1 - u(t+h) = h^3 sum_j b_j ψ_j thin J dot(g)
  + h^4 (1/6 (sum_j b_j c_j^3 - 1/4) dot.triple(g) + sum_j b'_j ψ_j thin L J dot(g) + sum_j b_j ψ'_j thin J L dot(g) \
  + sum_j b_j c_j ψ_j thin dot(J) dot(g) + 1/2 sum_j b_j χ_j thin J dot.double(g) + sum_(j,l) b_j a_(j l) ψ_l thin J^2 dot(g)) + O(h^5) . $ <etd-defect>
Under the conditions of the theorem the term with $h^3$ vanishes, and then the bracket. They are sufficient.

#step[They are necessary] Choose any smooth vector $F(s)$ and any smooth matrix $K(s)$. Let $y$ solve $y' = L y + F(s)$ with $y(0) = u_0$, and take the force $N(v, t+s) = F(s) + K(s) (v - y(s))$. Its exact solution is $y$, the force along it is $g = F$, and its matrix of derivatives is $J = K$. Both can thus be prescribed freely. Let $w$ be a fixed vector, $w ≠ 0$, and let $L = 0$ at first. With $F = s w$ and $K = I$ the error is $h^3 sum_j b_j ψ_j w + O(h^4)$, so that this sum has to vanish. Then $F = s^3 w$, $K = 0$ leaves the first term of the bracket alone, $F = s^2 w$, $K = I$ the one with $χ_j$, $F = s w$, $K = s I$ the one with $c_j ψ_j$, and $F = s w$, $K = I$ the double sum. For the last two take three components with the unit vectors $e_1$, $e_2$, $e_3$, the force $F = s e_1$, and the matrices $E_(i j)$ that send $e_j$ to $e_i$ and the other two vectors to zero. With $K = E_(2 1)$ and $L = E_(3 2)$ one has $K dot(g) = e_2$, $L K dot(g) = e_3$, $K L dot(g) = 0$ and $K^2 = 0$, which leaves $h^4 sum_j b'_j ψ_j e_3$. With $K = E_(3 2)$ and $L = E_(2 1)$ one has $K dot(g) = 0$ and $K L dot(g) = e_3$, which leaves $h^4 sum_j b_j ψ'_j e_3$. Each of these numbers must therefore vanish in a step of order four.]

For $L=0$ the three relations of @exact-forces for the result and the five conditions without a prime are the eight conditions of @fig-trees. Indeed, $sum_j b_j ψ_j = sum_(j,l) b_j a_(j l) c_l - 1\/6$. Once $sum_j b_j c_j^3 = 1\/4$, also $sum_j b_j c_j ψ_j = sum_(j,l) b_j c_j a_(j l) c_l - 1\/8$ and $sum_j b_j χ_j = sum_(j,l) b_j a_(j l) c_l^2 - 1\/12$. Once the last sum vanishes, $sum_(j,l) b_j a_(j l) ψ_l = sum_(j,l,q) b_j a_(j l) a_(l q) c_q - 1\/24$. The three relations for the result are necessary at $z=0$, as the choice $F = s^m w$, $K = 0$ shows. An exponential method has to meet two more conditions, those with a prime, because $L$ and $J$ need not commute.

#proposition[(a) The methods of Cox and Matthews, of Krogstad and of Hochbruck and Ostermann have order four and not five. (b) The method #name("ETDHeun21") has order two and not three, and its companion order one.
] <etd-orders>

#proof[(a) All of them satisfy @exact-forces. The rows of @etd-tables add up to $c_j φ_1 (c_j z)$. In the fourth stage of Cox and Matthews, $U_4 = e^(z\/2) U_2 + h thin φ_1 (z\/2) (2 N_3 - N_1)\/2$, the force $N_1$ has the factor $φ_1 (z\/2) (e^(z\/2) - 1)\/2$. This is the entry $φ_1 (z) - φ_1 (z\/2)$ of the table, because $φ_1 (z) = φ_1 (z\/2) (e^(z\/2) + 1)\/2$. The weights integrate every parabola exactly by construction. @defects lists the numbers at $z=0$ that follow from $φ_m (z) = 1\/m! + z\/(m+1)! + O(z^2)$. With them each sum of the theorem is checked at once, for example for Cox and Matthews
$ sum_j b_j χ_j = 1/3 (-1/24 + 1/12) - 1/6 dot 1/12 = 0, quad
  sum_(j,l) b_j a_(j l) ψ_l = 1/3 dot 1/2 dot (-1/8) + 1/6 dot 1/8 = 0, \
  sum_j b_j ψ'_j = 1/3 (-1/48 + 1/24) - 1/6 dot 1/24 = 0 . $
For Krogstad $ψ_2 (z) = -φ_2 (z\/2)\/4 = -ψ_3 (z)$ and $ψ_4 (z) = 0$ hold for every $z$, and since $b_2 = b_3$, $b'_2 = b'_3$, $c_2 = c_3$ and $a_(4 3) = 1$ at $z = 0$ all sums vanish as before. In the method of Hochbruck and Ostermann only $b_1$, $b_4$ and $b_5$ differ from zero, and $ψ_4 (z) = ψ_5 (z) = 0$ for every $z$. The double sum vanishes because $a_(4 2) = a_(4 3)$, $a_(5 2) = a_(5 3)$ and $ψ_2 = -ψ_3$, and $sum_j b_j χ_j = -1\/72 + 1\/72$. Finally $sum_j b_j c_j^3 = 1\/4$ for all three. The force $s^4 w$ with $L = 0$ shows that the order is not five, since $sum_j b_j c_j^4 = 5\/24$ and not $1\/5$.
(b) Here $c_2 = 1$, and the relations for the result hold for $m ⩽ 1$ only. The expansions of the proof of @etd-order give the error $h^3 ((b_2 - 1\/3) dot.double(g)\/2 + b_2 ψ_2 J dot(g)) + O(h^4)$ with $b_2 = 1\/2$ and $ψ_2 = -1\/2$, that is, $h^3 (dot.double(g)\/12 - J dot(g)\/4) + O(h^4)$. The companion takes the force constant and has error $-h^2 dot(g)\/2 + O(h^3)$.]

#figure(kind:table,block[
  #set text(size:9.5pt)
  #set par(justify:false)
  #table(columns:7,align:(left,center,right,right,right,right,right),inset:(x:6pt,y:4.5pt),
    table.header([*Method*],[*Stage*],$b_j$,$b'_j$,$ψ_j$,$ψ'_j$,$χ_j$),
    [Cox and Matthews],[2],$1\/3$,$1\/6$,$-1\/8$,$-1\/48$,$-1\/24$,
    [],[3],$1\/3$,$1\/6$,$1\/8$,$1\/24$,$1\/12$,
    [],[4],$1\/6$,$0$,$0$,$-1\/24$,$-1\/12$,
    [Krogstad],[2],$1\/3$,$1\/6$,$-1\/8$,$-1\/48$,$-1\/24$,
    [],[3],$1\/3$,$1\/6$,$1\/8$,$1\/48$,$1\/12$,
    [],[4],$1\/6$,$0$,$0$,$0$,$-1\/12$,
    [Hochbruck and Ostermann],[4],$1\/6$,$0$,$0$,$0$,$-1\/12$,
    [],[5],$2\/3$,$1\/3$,$0$,$0$,$1\/48$)
],caption:[The numbers of @etd-order at $z=0$. The first stage misses nothing. The stages 2 and 3 of Hochbruck and Ostermann are those of Krogstad and have no weight in the result.]) <defects>

*Where the fifth stage comes from.* Three requirements determine it. The stages 2 and 3 have opposite defects, $ψ_2 = -ψ_3$, and cancel in the fifth if $a_(5 2) = a_(5 3)$. The fifth stage itself shall follow a force that is linear in time, $ψ_5 (z) = 0$, which means $a_(5 2) + a_(5 4) = φ_2 (z\/2)\/4$. Finally the two stages with weight shall compensate each other under a quadratic force, at least where the result itself has a small rate. With the weights $1\/6$ and $2\/3$ at zero this asks for $χ_4 (z) + 4 χ_5 (z) = 0$, that is, $φ_2 (z)\/2 - 2 φ_3 (z) + φ_2 (z\/2) - 2 a_(5 2) - φ_3 (z\/2) = 0$. The solution is @fifth-stage. All three hold for every $z$ and not only at zero. This is the point of the method, as the next section shows.

*The companions.* The pairs #name("ETDRK43") and #name("Krogstad43") take the fifth stage of @fifth, with $a_(5 1) = -(1-c_5) φ_1 (c_5 z)$ and $a_(5 2) = φ_1 (c_5 z)$. The parabola through $N_1$, $N_2$ and $N_5$ at $0$, $1\/2$ and $c_5 = G\/2$, with the golden ratio $G$, has the weights
$ b_1^star = φ_1 - 2 G φ_2 + 8 (G-1) φ_3, quad b_2^star = 2 G^2 φ_2 - 8 G φ_3, quad b_5^star = 8 φ_3 - 2 φ_2 . $ <golden-weights>
At $z=0$ they are $(G-1)\/3$, $1 - G\/3$ and $1\/3$, and $ψ_5 = 1\/2 - G^2\/8 = (3-G)\/8$, so that $sum_j b_j^star ψ_j = 0$. The order is three. It is not four, because $sum_j b_j^star c_j^3 = (4+G)\/24$ and not $1\/4$. In #name("DingKang43") the fifth stage is the result, $a_(5 j) = b_j$, and the companion has the weights of @etd-weights, with $b_4$ moved to $N_5$. Now $ψ_5 (z) = χ_5 (z) = 0$ by @exact-forces. The sum $sum_j b_j^star ψ_j$ vanishes, and $sum_j b_j^star χ_j = 1\/72$ does not. The order is again three. A run with a tolerance therefore compares $N(u_0,t)$ with $N(u_0,t+h)$ in its first trial, and stops if they differ. Two equal values are no proof that the force does not depend on the time.

*Earlier work.* Friedli derived such conditions up to order five from Taylor's formula, as #cite(<Hochbruck2005>, supplement: [p. 1071]) report. The general theory of Berland, Owren and Skaflestad describes them for every order by trees with two colours #source(<Berland2006a>, supplement: [Theorem 3.1, pp. 47 and 48]). It counts 1, 2, 5 and 13 new conditions at orders one to four. @etd-order is the part of this theory that the methods of the library need.

== What is left of the order under strong damping? <strong-damping>

The order concerns a fixed matrix $L$ and steps that tend to zero. On a fine grid a damped wave decays far within one step, $h L$ is large, and the promised order may lie beyond all steps that one would take. What decides then is whether the defects cancel for every $z$ and not only at zero. Let a fast wave $y$ drive a slow one $x$,
$ y' = -λ y + t + t^2/2, quad x' = y, quad x(0) = 0, $ <relay>
with the slowly varying solution $y(t) = (t + t^2\/2)\/λ - (1+t)\/λ^2 + 1\/λ^3$. The three exponential methods of order four give $y$ exactly at the ends of the steps, since the force on it is a parabola in time. The error of $x$ comes from the values of $y$ inside the steps alone.

#proposition[Let $h = 1\/n$ with a whole number $n ⩾ 1$, let $λ = 2\/h$ and $w = e^(-1)$, and let $y$ start on its slowly varying solution. At time one the computed $x$ minus the exact $x$ is
$ h^2 (3-h)/2 D + h^3 E, $
where $D = (3 - 8 w - w^2)\/24 ≈ -0.0033$ and $E = (w^2 + 2 w - 1)\/48$ for the method of Cox and Matthews, $D = 0$ and $E = (3 w^2 + 12 w - 5)\/96 ≈ -0.0019$ for that of Krogstad, and $D = E = 0$ for that of Hochbruck and Ostermann.
] <damped-orders>

#proof[In the step that starts at $t$ the force on $y$ has the derivatives $1+t$ and $1$. By the first part of the proof of @etd-order, where the remainder vanishes for a quadratic force, stage $j$ misses $y$ by $h^2 ψ_j (z) (1+t) + h^3 χ_j (z)\/2$ with $z = -λ h = -2$. The rate of $x$ is not damped, so its weights are $b_j (0)$. They integrate the parabola $y$ exactly, and the step adds to $x$ the error $h^3 (1+t) D + h^4 E$ with $D = sum_j b_j (0) ψ_j (z)$ and $E = sum_j b_j (0) χ_j (z)\/2$. The sum over the starts $t = 0, h, ..., 1-h$ is $h^3 D (n + (n-1)\/2) + h^4 n E$, which is the formula with $n = 1\/h$. It remains to insert the values
$ φ_1 (-1) &= 1-w, quad & φ_2 (-1) &= w, quad & φ_3 (-1) &= 1/2-w, \
  φ_1 (-2) &= (1-w^2)/2, quad & φ_2 (-2) &= (1+w^2)/4, quad & φ_3 (-2) &= (1-w^2)/8 . $
For Cox and Matthews $D = (φ_1 (-1) - φ_2 (-1) - φ_2 (-2))\/6$ and $E = φ_1 (-1)\/24 - φ_3 (-1)\/12 - φ_3 (-2)\/6$. For Krogstad $ψ_2 + ψ_3 = ψ_4 = 0$, and $E = (φ_2 (-1) - 2 φ_3 (-1) + φ_2 (-2) - 4 φ_3 (-2))\/24$. For Hochbruck and Ostermann $ψ_4 = ψ_5 = 0$ and $χ_4 + 4 χ_5 = 0$ at every $z$.]

The solution and all its derivatives are bounded on $[0,1]$ for $λ⩾1$, and the damping grows as the step shrinks, as it does for the shortest waves of a refined grid. The error then falls like $h^2$ or like $h^3$, or it is absent. Two and three are the orders that #cite(<Hochbruck2005>, supplement: [p. 1086]) name for the first two methods in the worst case, and they built the third to keep order four (p. 1087). @etd-orders still holds: for any fixed $λ$ all three methods reach at least order four in the end.

How bad is it on a less special wave? @fig-damped follows the heat equation with a reaction. Between two ends held at zero the force does not vanish at the ends, although every state does. Many short waves then carry a part of the force. The order of the method of Cox and Matthews falls to about three, and that of the plain methods of Lawson to one. @fig-weights shows why the latter suffer most. The weight of their last force does not fall with the damping, so that a slow force counts far too much. On a smooth periodic wave the measured slopes are close to the classical orders.

#drawing("damped",width:100%,caption:[Largest error at time one for the equation $u_t = u_(x x) + 1\/(1+u^2) + Φ$, where $Φ$ is chosen so that the solution is known. Left, $u = x (1-x) e^t$ on $0 ⩽ x ⩽ 1$, with both ends held at zero. Its grid divides the interval into 201 parts, and the second derivative is the centred difference, which is exact for this $u$. Right, the travelling wave $u = sin (8 x - 12 t)$ with the period $2 π$, computed with Fourier modes on 256 points. The key gives the slope over the last halving of the step, and "Generalized (1)" is `GeneralizedLawson(LawsonDP54(), 1)`.]) <fig-damped>

#drawing("weights",width:100%,caption:[The weights of the forces at the start, in the middle and at the end of a step against the damping $-z$. Left, the exponential methods of order four, whose sum falls like $1\/(-z)$, as the effect of a constant force does. For Hochbruck and Ostermann the weight in the middle is $b_5$. Right, the classical method of Lawson. Its last weight stays at $1\/6$.]) <fig-weights>

== Fifth-order exponential pairs <exponential-fifth>

At tight tolerances a fourth-order exponential pair pays for its order, because cutting the error by a factor of ten raises the number of calls by $10^(1\/4) approx 1.78$. A fifth-order exponential pair lowers that factor to $10^(1\/5) approx 1.58$ while keeping the freedom from grid-driven step limits on bound waves and travelling trains. The library provides two pairs built on the same six-stage fifth-order main step on symmetric nodes $c = (0, 1\/4, 1\/4, 1\/2, 3\/4, 1)$: #name("ETDRK54"), which adds a seventh force evaluation at half the golden ratio for a non-blind error estimate, and #name("ETDRK54FSAL"), which places its seventh stage at the accepted endpoint so that both adaptive and equal steps cost six calls once a run is under way.

*The shared fifth-order step.* Write $φ_m^((r)) = φ_m (r z)$ and $φ_m = φ_m (z)$ for $z = h L$. The six internal stages follow @etd-step with $U_1 = u_0$ and
$ U_2 &= e^(z\/4) u_0 + h/4 thin φ_1^((1\/4)) N_1, \
  U_3 &= e^(z\/4) u_0 + h/4 thin (φ_1^((1\/4)) - φ_2^((1\/4))) N_1 + h/4 thin φ_2^((1\/4)) N_2, \
  U_4 &= e^(z\/2) u_0 + h (1/2 φ_1^((1\/2)) - φ_2^((1\/2))) N_1 - h thin φ_2^((1\/2)) N_2 + 2 h thin φ_2^((1\/2)) N_3, \
  U_5 &= e^(3 z\/4) u_0 + h (3/4 φ_1^((3\/4)) - 9/8 φ_2^((3\/4))) N_1 + 9/8 h thin φ_2^((3\/4)) N_4, \
  U_6 &= e^z u_0 + h sum_(l=1)^5 a_(6 l) (z) N_l, $ <etd5-stages>
where the five coefficients of the sixth stage are
$ a_(6 1) &= -3/7 φ_1 - 8/7 φ_1^((3\/4)) + 16/7 φ_2^((3\/4)), \
  a_(6 2) &= -1/2 φ_1 + 25/21 φ_1^((3\/4)) - 17/21 φ_2^((3\/4)), \
  a_(6 3) &= 37/14 φ_1 - 2 φ_2 + 23/21 φ_1^((3\/4)) - 43/21 φ_2^((3\/4)), \
  a_(6 4) &= -8/7 (φ_1^((3\/4)) + φ_2^((3\/4))), \
  a_(6 5) &= -5/7 φ_1 + 2 φ_2 + 12/7 φ_2^((3\/4)) . $ <etd5-row6>
Define the four cubic quadrature weights through the nodes $0$, $1\/4$, $3\/4$ and $1$ and the symmetric fourth-difference multiplier $X(z) = 2 (φ_2 - 2 φ_3)\/15$:
$ w_1 &= φ_1 - 19/3 φ_2 + 64/3 φ_3 - 32 φ_4, quad & w_3 &= 8 φ_2 - 112/3 φ_3 + 64 φ_4, \
  w_5 &= -8/3 φ_2 + 80/3 φ_3 - 64 φ_4, quad & w_6 &= φ_2 - 32/3 φ_3 + 32 φ_4 . $ <etd5-cubic>
The main step combines them with the fourth difference $Δ = (1, 0, -4, 6, -4, 1)$:
$ u_1 &= e^z u_0 + h ((w_1 + X) N_1 + (w_3 - 4 X) N_3 + 6 X N_4 \
      &quad + (w_5 - 4 X) N_5 + (w_6 + X) N_6) . $ <etd5-weights>
Notice that $b_2 (z) = 0$ identically. At $z = 0$, the identity $φ_m (0) = 1\/m!$ gives $w_1 (0) = 1\/18$, $w_3 (0) = 4\/9$, $w_5 (0) = 4\/9$, $w_6 (0) = 1\/18$ and $X(0) = 1\/45$, so the main weights reduce to Boole's classical fifth-order weights $w = b(0) = (7, 0, 32, 12, 32, 7)\/90$, and the classical stage matrix $A = A(0)$ has entries
$ A_(2 1) = 1/4, quad A_(3 1) = A_(3 2) = 1/8, quad A_(4 1) = 0, quad A_(4 2) = -1/2, quad A_(4 3) = 1, \
  A_(5 1) = 3/16, quad A_(5 4) = 9/16, quad A_(6 1) = -3/7, quad A_(6 2) = 2/7, quad A_(6 3) = 12/7, quad A_(6 4) = -12/7, quad A_(6 5) = 8/7 . $

*Order five for a fixed linear operator.* Why do six stages suffice here, and why do only two derivative conditions enter beyond the classical order-five equations? The idea is to expand the stage residuals along the exact trajectory up to degree five. Because $b_2 (z) = 0$ and every stage from the third onward integrates linear forces exactly, only stage two carries an $O(h^2)$ residual, and it can reach the endpoint only after passing through at least one later stage. All non-commuting products of $L$ and the Jacobian $J$ then reduce to two scalar numbers at $z = 0$.

#theorem[_Fixed-operator order five._ Consider $u' = L u + N(u, t)$ with a fixed finite matrix $L$ and smooth $N$ on a bounded time interval. Take an explicit six-stage exponential step of the form @etd-step on nodes $c = (0, r, r, 1\/2, 3\/4, 1)^top$ with $r = 1\/4$, classical matrix $A = A(0)$ above, weights of @etd5-weights, and analytic stage coefficients satisfying
$ sum_l a_(i l) (z) = c_i φ_1 (c_i z) quad (1 ⩽ i ⩽ 6), quad sum_l a_(i l) (z) c_l = c_i^2 φ_2 (c_i z) quad (3 ⩽ i ⩽ 6) . $ <etd5-moments>
Write $B = A'(0)$, $C = "diag"(c)$, $e_2 = (0, 1, 0, 0, 0, 0)^top$, and componentwise powers $c^m$. The method has order five on every such problem if and only if
$ E_2 = w B e_2 = 0, quad E_3 = w (B c^2/2 - c^4/24) = 0 . $ <etd5-conds>
Equivalently, $w B e_2 = 0$ and $w B c^2\/2 = 1\/120$. If either equality fails, the order on coupled systems is four. If both hold, the order is exactly five.
] <etd5-order>

#proof[#step[Quadrature moments and weight derivative] Write $q = b'(0)$. Every cubic polynomial is annihilated by the fourth difference $Δ = (1, 0, -4, 6, -4, 1)$, because on equidistant nodes $(0, 1\/4, 1\/2, 3\/4, 1)$ the four powers $1$, $c$, $c^2$ and $c^3$ give $Δ dot 1 = 0$, $Δ dot c = 0$, $Δ dot c^2 = 0$ and $Δ dot c^3 = 0$. By construction, the cubic Lagrange weights $(w_1, 0, w_3, 0, w_5, w_6)$ integrate $1$, $ξ$, $ξ^2$ and $ξ^3$ against $e^((1-ξ) z)$ over $[0, 1]$, so $b(z) c^m\/m! = φ_(m+1) (z)$ for $m = 0, 1, 2, 3$ and every $z$. At $z = 0$ the classical Boole weights satisfy $w c^4 = (32\/4^4 + 12\/2^4 + 32 dot 3^4\/4^4 + 7)\/90 = 1\/5$, so the quartic mismatch $(b(z) c^4\/24 - φ_5 (z))$ is $O(z) = O(h)$ and enters the step at $O(h^6)$. For $q = b'(0)$, differentiating $b(z) c^m\/m! = φ_(m+1) (z)$ at $z = 0$ yields $q c^m\/m! = 1\/(m+2)!$, while $w (I - C) c^m\/m! = (1\/(m+1) - 1\/(m+2))\/m! = 1\/(m+2)!$ for $m = 0, 1, 2, 3$. Both $q$ and $w (I - C)$ have second entry zero and fourth entry $6 X'(0) = 6 dot (2\/15)(1\/6 - 2\/24) = 1\/15 = w_4 (1 - 1\/2)$. Since the four remaining distinct nodes $(0, 1\/4, 3\/4, 1)$ determine a row uniquely from its four cubic moments, we obtain $q = w (I - C)$.

#step[Stage residuals and insertion] Let $g_m$ denote the $m$-th total time derivative of $N(u(t), t)$ at the start of the step, and define the column vectors
$ x(z) = A(z) e_2, quad y(z) = A(z) c^2/2 - c^3 φ_3 (c z), quad v = A c^3/6 - c^4/24, $
writing $x = x(0)$ and $y = y(0)$. Because $integral_0^(c_i h) e^((c_i h - s) L) s^m\/m! dif s = h^(m+1) c_i^(m+1) φ_(m+1) (c_i z)$, substituting the exact force samples $g(c_l h) = sum_(m=0)^3 (c_l h)^m g_m\/m! + O(h^4)$ into the stage formulas and using @etd5-moments cancels $g_0$ in every stage and $g_1$ in stages $3$ to $6$, leaving stage two with $-h^2 r^2 φ_2 (r z) g_1$. The vector of stage residuals with exact forces is therefore
$ ρ = -h^2 r^2 e_2 φ_2 (r z) g_1 + h^3 y(z) g_2 + h^4 v g_3 + O(h^5) . $
Let $cal(J)$ be block diagonal with blocks $J_i = N_u (u(t + c_i h), t + c_i h) = J + h c_i K + O(h^2)$. Only stage two has error $O(h^2)$, and its weight $b_2 (z)$ vanishes identically. Any quadratic remainder $O(Δ_2^2) = O(h^4)$ at stage two therefore passes through at least one off-diagonal entry $h a_(i 2)$ and then the outer factor $h b_i$, contributing $O(h^6)$. Every other stage has error $O(h^3)$, so its quadratic remainder contributes at least $O(h^7)$. Iterating the explicit lower-triangular matrix $h A(z) cal(J)$ up to two times gives the local error, numerical minus exact, through degree five as
$ u_1 - u(t + h) = h b(z) cal(J) (I + h A(z) cal(J) + h^2 A(z) cal(J) A(z) cal(J)) ρ + O(h^6) . $
Expanding $b(z) = w + h q L + O(h^2)$, $A(z) = A + h B L + O(h^2)$, $φ_2 (r z) = 1\/2 + r z\/6 + O(h^2)$ and $y'(0) = B c^2\/2 - c^4\/24$ collects the coefficients of each elementary differential: at $h^4$ we obtain $-r^2\/2 thin (w x) J^2 g_1 + (w y) J g_2$; at $h^5$ the terms from $g_1$ (multiplying $-r^2\/2$) are $(w C x) K J g_1 + (w A x) J^3 g_1 + (q x) L J^2 g_1 + (w B e_2) J L J g_1 + (w x)(r J K + (r\/3) J^2 L) g_1$, the terms from $g_2$ are $(w C y) K g_2 + (w A y) J^2 g_2 + (q y) L J g_2 + (w y'(0)) J L g_2$, and the term from $g_3$ is $(w v) J g_3$.

#step[Verification of classical identities] Direct multiplication on the explicit matrix $A$ and weights $w = (7, 0, 32, 12, 32, 7)\/90$ gives
$ x &= (0, 0, 1/8, -1/2, 0, 2/7)^top, \
  y &= (0, -1/384, 1/768, -1/192, 0, 1/336)^top, \
  v &= (0, -1/6144, 1/6144, -1/768, -3/2048, 11/1344)^top . $
Checking each inner product yields
$ w x &= (32/8 - 12/2 + 7 dot 2/7)/90 = (4 - 6 + 2)/90 = 0, \
  w C x &= (32/32 - 12/4 + 2)/90 = (1 - 3 + 2)/90 = 0, \
  w y &= (32/768 - 12/192 + 7/336)/90 = (2 - 3 + 1)/(48 dot 90) = 0, \
  w C y &= (32/(4 dot 768) - 12/(2 dot 192) + 7/336)/90 = (1/96 - 1/32 + 1/48)/90 = 0, \
  w v &= (32/6144 - 12/768 - 32 dot 3/2048 + 7 dot 11/1344)/90 = (1 - 3 - 9 + 11)/(192 dot 90) = 0 . $
Moreover, checking each column $j = 1, ..., 6$ gives $w A = w (I - C)$ (for instance, column $2$: $(32\/8 - 12\/2 + 7 dot 2\/7)\/90 = 0 = w_2 (1 - 1\/4)$; column $3$: $(12 dot 1 + 7 dot 12\/7)\/90 = 24\/90 = 32\/90 dot 3\/4$; column $4$: $(32 dot 9\/16 - 7 dot 12\/7)\/90 = 6\/90 = 12\/90 dot 1\/2$; column $5$: $(7 dot 8\/7)\/90 = 8\/90 = 32\/90 dot 1\/4$; column $6$: $0 = w_6 (1 - 1)$; column $1$: $w_1 (1 - 0) = 7\/90$ by row sums). Consequently $w A x = w (I - C) x = 0$, $w A y = w (I - C) y = 0$, $q x = w (I - C) x = 0$ and $q y = w (I - C) y = 0$. The local error collapses to
$ u_1 - u(t + h) = h^5 (E_3 thin J L g_2 - E_2/32 thin J L J g_1) + O(h^6) . $ <etd5-lead>
For fixed $L$, explicit substitution gives a one-step Lipschitz constant $1 + O(h)$, so @run-error gives global order five when $E_2 = E_3 = 0$, and at least order four otherwise.

#step[Necessity and exactness of order five] Take the scalar equation $u' = -u + N(u, t)$ with $L = -1$, exact solution $u^*$ solving $(u^*)' = -u^* + g(t)$ and force $N(u, t) = g(t) + (u - u^*(t))$. The exact flow transports errors with multiplier $1$ (since $L + J = 0$), while one numerical step has variation multiplier $1 + O(h^5)$ by the order-four bound on the homogeneous equation. With $g(t) = t$ ($g_1 = 1$, $g_2 = 0$), summing $n = 1\/h$ steps from $t = 0$ to $t = 1$ gives global error $h^4 E_2\/32 + O(h^5)$, forcing $E_2 = 0$. Once $E_2 = 0$, taking $g(t) = t^2\/2$ ($g_2 = 1$) gives global error $-h^4 E_3 + O(h^5)$, forcing $E_3 = 0$. Finally, on $u' = u$ with $L = 0$, direct multiplication yields $w A^4 c = 1\/640 != 1\/720$, so the order cannot exceed five even when both conditions hold.]

Let us verify @etd5-moments and @etd5-conds for @etd5-stages and @etd5-row6. Using $φ'_m (0) = 1\/(m+1)!$ and the chain rule on $φ_m (r z)$, the derivative $B = A'(0)$ has nonzero entries in columns $2$ to $5$:
$ B_(3 2) = 1/96, quad B_(4 2) = -1/12, quad B_(4 3) = 1/6, quad B_(5 4) = 9/64, \
  B_(6 2) = 2/21, quad B_(6 3) = 8/7, quad B_(6 4) = -4/7, quad B_(6 5) = 4/21 . $
The first derivative condition gives
$ E_2 = w B e_2 = 1/90 (32 dot 1/96 + 12 dot (-1/12) + 7 dot 2/21) = 1/90 (1/3 - 1 + 2/3) = 0 . $
For the second, the column $B c^2\/2$ has entries $(0, 0, 1\/3072, 1\/384, 9\/512, 1\/48)^top$, and its inner product with $w$ is
$ w B c^2/2 = 1/90 (32/3072 + 12/384 + 32 dot 9/512 + 7/48) = 1/(90 dot 96) (1 + 3 + 54 + 14) = 72/(90 dot 96) = 1/120, $
so $E_3 = 0$ as well. Both pairs built on @etd5-stages to @etd5-weights therefore achieve order five for every fixed linear operator $L$.

*Reflection symmetry and isolated harmonics.* Under a small Hermitian coupling $H$ on undamped modes $y' = -i (Ω + H) y$, the numerical step matrix $M = D - i h sum_j b_j (Z) H Y_j$ with $Z = -i h Ω$ and $α_k = -h Ω_k$ shifts each simple free eigenvalue $d_k = e^(i α_k)$ at first order in $h H$ by $abs(Λ_k)^2 = 1 + 2 h H_(k k) "Im" s(α_k) + O(h^2 norm(H)^2)$, where
$ S(α, β) = e^(-i α) sum_j b_j (i α) e^(i c_j β), quad s(α) = S(α, α) . $

#proposition[_Reflection symmetry eliminates first-order diagonal growth._ Let the coefficient functions satisfy $b_j (-i α) = overline(b_j (i α))$ and pair the weighted nodes by $c_(j') = 1 - c_j$ with
$ e^(-z) b_j (z) = b_(j') (-z) . $ <etd5-reflect>
Then $overline(S(α, β)) = e^(-i (β - α)) S(α, β)$, so $s(α)$ is real for every real $α$ and the first-order diagonal growth rate $H_(k k) "Im" s(α_k)$ vanishes identically. The main weights of @etd5-weights satisfy @etd5-reflect.
] <etd5-quiet>

#proof[Conjugating $S(α, β)$ and applying $b_j (-i α) = overline(b_j (i α))$, then @etd5-reflect at $z = i α$ and the pairing $c_(j') = 1 - c_j$, yields
$ overline(S(α, β)) &= e^(i α) sum_j b_j (-i α) e^(-i c_j β) = e^(i α) sum_j e^(-i α) b_(j') (i α) e^(-i (1 - c_(j')) β) \
  &= e^(-i β) sum_(j') b_(j') (i α) e^(i c_(j') β) = e^(-i (β - α)) S(α, β) . $
Setting $β = α$ gives $overline(s(α)) = s(α)$, so $"Im" s(α) = 0$. For @etd5-weights, the cubic cardinal polynomials $ell_j (ξ)$ on the symmetric nodes $(0, 1\/4, 3\/4, 1)$ satisfy $ell_(j') (1 - ξ) = ell_j (ξ)$. Since $φ_2 (z) - 2 φ_3 (z) = integral_0^1 e^((1 - ξ) z) ξ (1 - ξ) dif ξ$ and $Δ_(j') = Δ_j$, each weight has the representation $b_j (z) = integral_0^1 e^((1 - ξ) z) k_j (ξ) dif ξ$ with symmetric kernel $k_j (ξ) = ell_j (ξ) + (2\/15) Δ_j ξ (1 - ξ)$ obeying $k_(j') (1 - ξ) = k_j (ξ)$. Substituting $η = 1 - ξ$ gives
$ e^(-z) b_j (z) = integral_0^1 e^(-ξ z) k_j (ξ) dif ξ = integral_0^1 e^(-(1 - η) z) k_(j') (η) dif η = b_(j') (-z) . $
Real rational coefficients ensure $b_j (-i α) = overline(b_j (i α))$.]

*Sharp uniform order three under strong damping.* Just as in @strong-damping, order five holds for fixed $L$, whereas on a refined parabolic grid the uniform order drops to three.

#proposition[_Sharp uniform order three._ Let $L$ generate propagators with $norm(e^(t L)) ⩽ M$ on $[0, T]$, let $N$ be uniformly Lipschitz near the smooth solution $u$ with uniformly bounded derivatives $g_0, g_1, g_2, g_3$ along $u$, and advance with @etd5-stages to @etd5-weights. (a) The global error satisfies $norm(u_n - u(n h)) ⩽ C h^3$ uniformly in $L$. (b) This order is sharp: there exists $z < 0$ such that $D(z) = w y(z) != 0$, and for $h = 1\/n$, $λ = z\/h$,
$ u' = λ u + t^2/2, quad u(0) = -1/λ^3, quad v' = u, quad v(0) = 0, $
the computed second component satisfies $v_n - v(1) = h^3 D(z)$ at time one.
] <etd5-stiff>

#proof[(a) Every stage and weight coefficient is a finite linear combination of $φ_m (α z)$ with $α in [0, 1]$, each bounded in norm by $M\/m!$ from the integral representation
$ φ_m (α z) = integral_0^1 e^((1-θ) α z) θ^(m-1)/(m-1)! dif θ . $
Taylor expansion of $g(s)$ up to $g_2$ leaves exact-force stage residuals $O(h^2)$ at stage two and $O(h^3)$ elsewhere, which explicit substitution preserves. Endpoint quadrature with exact forces has residual $O(h^4)$ by cubic exactness, and because $b_2 (z) = 0$ the computed stage forces add only $O(h^4)$. Two steps starting from states $e_n$ apart differ by $e^(h L) e_n + h d_n$ with $norm(d_n) ⩽ K norm(e_n)$, where $K$ depends only on $M$, the Lipschitz constant of $N$ and the fixed coefficients. Summing $e_(n+1) = e^(h L) e_n + h d_n + O(h^4)$ via the semigroup property gives $norm(e_n) ⩽ C_0 h^3 + M K h sum_(j<n) norm(e_j)$, and discrete Gronwall induction yields $norm(e_n) ⩽ C_0 h^3 (1 + M K h)^n ⩽ C_0 e^(M K T) h^3$.
(b) Multiply $D(z) = w A(z) c^2\/2 - sum_i w_i c_i^3 φ_3 (c_i z)$ by $z^3$. Every stage coefficient in $A(z)$ is a combination of $φ_1 (α z)$ and $φ_2 (α z)$ with $α in {1\/4, 1\/2, 3\/4, 1}$. Multiplying $φ_1 (α z) = (e^(α z) - 1)\/(α z)$ and $φ_2 (α z) = (e^(α z) - 1 - α z)\/(α z)^2$ by $z^3$ gives $e^(α z)$ multiplied by $z^2\/α$ or $z\/α^2$ (no constant term in $z$), whereas $z^3 φ_3 (z) = e^z - 1 - z - z^2\/2$ contributes the unique term $-w_6 e^z = -(7\/90) e^z$ with a nonzero constant multiplying $e^z$ (every other $c_i < 1$). Dividing $z^3 D(z)$ by $e^z$ as real $z -> +infinity$ yields a polynomial with nonzero constant term $-7\/90$, so $D(z)$ is not identically zero. Because $D$ is entire, $D(z) != 0$ for some real $z < 0$ (for instance at $z = -1$, where $D(-1) approx -2.24 times 10^(-4)$). On the two-mode system, $u(t) = -t^2\/(2 λ) - t\/λ^2 - 1\/λ^3$ and all its derivatives remain uniformly bounded as $n -> infinity$. Each step returns $u$ exactly by quadratic quadrature, while at stage $i$ ($i != 2$) the error is exactly $h^3 y_i (z)$. The undamped mode $v$ integrates the quadratic $u(t)$ with weights $w = b(0)$ without error, adding exactly $h^4 w y(z) = h^4 D(z)$ per step. Summing $n = 1\/h$ steps gives $v_n - v(1) = h^3 D(z)$.]

*The six-call pair `ETDRK54FSAL()` and the symmetric-node obstruction.* Appending the accepted step as stage seven ($c_7 = 1$, row $7$ equal to $b$) lets its force $N_7$ start the next step, costing six evaluations per step once a run is under way. Replacing $X$ by $(5\/7) X$ and moving stage six to stage seven defines the companion
$ u_1^star &= e^z u_0 + h ((w_1 + 5/7 X) N_1 + (w_3 - 20/7 X) N_3 + 30/7 X N_4 \
           &quad + (w_5 - 20/7 X) N_5 + (w_6 + 5/7 X) N_7) . $ <etd5-fsal>
At $z = 0$ these weights equal $(3, 0, 16, 4, 16, 0, 3)\/42$, a member of the classical 5(4) family derived by #cite(<Balac2013a>, supplement: [preprint, tableau (60), p. 20]). Subtracting @etd5-fsal from @etd5-weights yields the factored error estimate
$ u_1 - u_1^star &= h (2/7 X(z) (N_1 - 4 N_3 + 6 N_4 - 4 N_5 + N_6) \
                 &quad + (w_6 (z) + 5/7 X(z)) (N_6 - N_7)) . $ <etd5-fsal-defect>
Because $b^star (z)$ integrates cubics for every $z$, has $b_2^star (z) = 0$, and satisfies $b^star (0) x = (16\/8 - 4\/2)\/42 = 0$ and $b^star (0) y = (16\/768 - 4\/192)\/42 = 0$ (with $x_7 = y_7 = 0$ because stage seven is the fifth-order step), the companion has fixed-operator order four, failing at degree five on $N(F, F, F, F)$ with residual $-1\/1680$. Yet no companion on six symmetric nodes can avoid rotating blind spots.

#proposition[_Symmetric-node obstruction._ Let $0 < a < 1\/2$, $r = 1 - 2 a$, and consider any fifth-order method on symmetric nodes $c = (0, a, a, 1\/2, 1 - a, 1)$ with a fourth-order companion whose classical weights differ from the main weights ($b_2 = b_2^star = 0$) and whose seventh stage reuses the endpoint ($c_7 = 1$). On the forced equation $u' = e^(i ν t)$ ($L = 0$) with angle $x = ν h$, the error estimate vanishes at some $x in (4 π, 4 π\/r]$, where the true error exceeds $(1\/3 - 1\/(2 π)) h$. For #name("ETDRK54FSAL") on $u' = i ω u + f(t)$ with $θ = ω h$, the estimate also vanishes for every positive root of $tan(θ\/2) = θ\/2$ ($θ approx 8.9868, 15.4505, 21.8082, ...$) and for every $θ = 8 π m$ ($m in bb(Z) backslash {0}$).
] <etd5-obstruction>

#proof[At $z = 0$ both $b(0)$ and $b^star (0)$ integrate cubics on the five distinct nodes $(0, a, 1\/2, 1-a, 1)$ and have second entry zero. Because a purely time-dependent force gives $N_6 = N_7$, the endpoint swap cancels and $b(0) - b^star (0)$ is a nonzero multiple $α d$ of the unique symmetric fourth difference annihilating cubics, $d = (1, 0, -1\/r^2, 8 a (1-a)\/r^2, -1\/r^2, 1)$. Evaluating $d$ on $e^(i c_j x)$ and factoring out $e^(i x\/2)$ yields
$ e^(-i x\/2) sum_j d_j e^(i c_j x) = 2 cos(x/2) - 2/r^2 cos(r x/2) + (2/r^2 - 2) = 4 (1/r^2 sin^2 (r x\/4) - sin^2 (x\/4)) . $
Set $g(x) = sin^2 (r x\/4)\/r^2 - sin^2 (x\/4)$. On $0 < x ⩽ 4 π$, writing $u = x\/4 in (0, π]$ gives $0 < r u < u ⩽ π$, and since $sin v\/v$ decreases strictly on $(0, π]$ we have $sin(r u)\/(r u) > sin(u)\/u$, hence $g(x) > 0$. At $x = 4 π\/r$, $sin(r x\/4) = sin π = 0$ gives $g(4 π\/r) = -sin^2 (π\/r) ⩽ 0$. By the intermediate value theorem, $g(x_0) = 0$ for some $x_0 in (4 π, 4 π\/r]$. For the symmetric quartic weights $w = (p, 0, s, m, s, p)$, the centred second moment $w (c - 1\/2)^2 = 1\/12$ reads $2 p (1\/4) + 2 s (r^2\/4) = 1\/12$, so $p + s r^2 = 1\/6$. At $x_0$, where $sin^2 (r x_0\/4) = r^2 sin^2 (x_0\/4)$, the centred main value is
$ e^(-i x_0\/2) sum_j w_j e^(i c_j x_0) &= 1 - 4 p sin^2 (x_0/4) - 4 s sin^2 (r x_0/4) \
  &= 1 - 4 (p + s r^2) sin^2 (x_0/4) = 1 - 2/3 sin^2 (x_0/4) ⩾ 1/3, $
whereas the centred exact integral has modulus $abs(sin(x_0\/2)\/(x_0\/2)) ⩽ 2\/x_0 < 1\/(2 π)$. The difference therefore exceeds $1\/3 - 1\/(2 π)$ in units of $h$.

For #name("ETDRK54FSAL") with any purely time-dependent force $f(t)$, $N_6 = N_7$ reduces @etd5-fsal-defect to $h (2\/7) X(i θ) (Δ dot N)$, where $X(i θ) = (2\/15) (φ_2 (i θ) - 2 φ_3 (i θ))$. Integrating $ξ (1 - ξ) e^((1 - ξ) i θ)$ twice by parts with $τ = θ\/2$ gives
$ φ_2 (2 i τ) - 2 φ_3 (2 i τ) = integral_0^1 e^(2 i τ (1 - ξ)) ξ (1 - ξ) dif ξ = e^(i τ) (sin τ - τ cos τ)/(2 τ^3) . $
This vanishes whenever $tan τ = τ$ with $τ > 0$, hiding any time-only force on that mode. When $f(t) = e^(i θ t)$ at a root $θ = 2 τ$, writing $F(τ) = sin(τ)\/τ$ gives $F'(τ) = 0$ and $F''(τ) = -F(τ)$, and interpolating $e^(i τ s)$ ($s = 2 ξ - 1$) at $plus.minus 1, plus.minus 1\/2$ gives numerical-to-exact ratio $G = cos τ (cos τ + 2 D\/τ)$ with $D = 4 (sin τ - 2 sin(τ\/2))\/3$, $abs(D) ⩽ 4$ and $abs(cos τ) = 1\/sqrt(1 + τ^2)$, so $abs(G) < 9\/τ^2$. Since the smallest positive root satisfies $τ > 5 π\/4$, we obtain $abs(1 - G) > 1 - 9\/(5 π\/4)^2 > 0.4$. Finally, at $θ = 8 π m$ ($m != 0$), $e^(i θ c_j) = 1$ for every node $c_j in {0, 1\/4, 1\/2, 3\/4, 1}$, so $Δ dot N = 0$ and $N_6 = N_7$, hiding both damping and rotating forces.]

*The seven-call pair `ETDRK54()` and non-vanishing on every rotating force.* To remove every rotating blind spot while keeping the same fifth-order step from @etd5-stages to @etd5-weights, #name("ETDRK54") replaces endpoint reuse with a seventh stage at the irrational fraction $c_7 = (1 + sqrt(5))\/4 = G\/2$, used by the error estimate alone. Writing $s = sqrt(5)$ and $v = φ_2 (c_7 z)$, the seventh stage is
$ U_7 &= e^(c_7 z) u_0 + h (c_7 φ_1 (c_7 z) + (-1 + 4 s/7 - 2 c_7) v) N_1 \
      &quad + h (-7/2 + 13 s/14) v N_2 + h (5 - 11 s/7) v N_3 + 4 s/7 h v N_4 . $ <etd5-stage7>
Direct summation of the $v$ coefficients gives zero and of their products with $c_l$ gives $(3 + sqrt(5))\/8 = c_7^2$, so stage seven integrates constant and affine forces exactly for every $z$. Define the cubic interpolation weights at $c_7$ through $(0, 1\/4, 1\/2, 1)$ and the error-estimate operator $W(z) = 3 φ_3 (z) - φ_2 (z)$:
$ L = (5/2 - s, thin 0, thin -4 + 4 s/3, thin (5 - s)/2, thin 0, thin s/6), \
  H(z) = 6 + 120 W(z), quad V(z) = 48 W(z) . $ <etd5-clear-weights>
The companion is $b_j^star (z) = b_j (z) + L_j H(z) + Δ_j V(z)$ for $j in {1, 3, 4, 5, 6}$ and $b_7^star (z) = -H(z)$, so that the error estimate $u_1 - u_1^star$ factors cleanly as
$ u_1 - u_1^star &= h (H(z) (N_7 - L dot N) - V(z) (Δ dot N)) \
                 &= 6 h (N_7 - L dot N) + h W(z) (120 (N_7 - L dot N) - 48 (Δ dot N)) . $ <etd5-clear-defect>
Because $L$ interpolates cubics at $c_7$, $Δ$ annihilates cubics, $W(0) = 0$, and the classical stage-seven residuals match $L x = -7\/4 + 13 s\/28$ and $L y = (L x)\/96$, the companion has fixed-operator order four, failing at degree five on $N(F, F, F, F)$ with residual $(9 sqrt(5) - 15)\/32$. In finite precision, forming $N_7 - L dot N = (N_7 - N_1) - L_3 (N_3 - N_1) - L_4 (N_4 - N_1) - L_6 (N_6 - N_1)$ and the nested differences $Δ dot N$ before multiplying by $6 h$ and $h W(z)$ ensures that constant forces yield an estimate of zero identically even in single precision.

#theorem[_No rotating force hides from `ETDRK54()`._ For $u' = i ω u + e^(i ν t)$ with any real linear angle $y = ω h$ and any nonzero forcing angle $x = ν h$, the error estimate @etd5-clear-defect of #name("ETDRK54") is nonzero.
] <etd5-clear>

#proof[#step[Positivity of $"Re" W(i y)$ and the disk of $V\/H$] For real $y != 0$, expanding $φ_2 (i y) = (e^(i y) - 1 - i y)\/(i y)^2$ and $φ_3 (i y) = (e^(i y) - 1 - i y + y^2\/2)\/(i y)^3$ gives
$ "Re" W(i y) = "Re"(3 φ_3 (i y) - φ_2 (i y)) = 1/y^2 (2 + cos y - (3 sin y)/y) . $
This expression is even in $y$, so assume $y > 0$. For $0 < y < π$, set $ψ(y) = 2 y + y cos y - 3 sin y$; then $ψ(0) = 0$ and $ψ'(y) = 2 - 2 cos y - y sin y = 2 sin(y\/2) (2 sin(y\/2) - y cos(y\/2)) > 0$ because $tan(y\/2) > y\/2$ on $(0, π\/2)$, so $ψ(y) > 0$ and $"Re" W(i y) > 0$. For $y ⩾ π$, the bounds $2 + cos y ⩾ 1$ and $abs(3 sin(y)\/y) ⩽ 3\/π < 1$ give $2 + cos y - 3 sin(y)\/y ⩾ 1 - 3\/π > 0$. Thus $"Re" W(i y) > 0$ for all real $y != 0$ (and $W(0) = 0$). In particular $"Re" H(i y) = 6 + 120 "Re" W(i y) ⩾ 6 > 0$, so $H(i y)$ never vanishes. Put $v = V(i y)\/H(i y) = 48 W(i y)\/(6 + 120 W(i y))$. For $y = 0$, $v = 0$. For $y != 0$, $1\/v = 1\/(8 W(i y)) + 5\/2$ satisfies $"Re"(1\/v) = "Re"(W)\/(8 abs(W)^2) + 5\/2 > 5\/2$; multiplying by $abs(v)^2$ gives $abs(v)^2 < (2\/5) "Re" v$, which rearranges to
$ abs(v - 1/5) ⩽ 1/5 . $

#step[Separation of the disk from the unit circle] Write $X = e^(i x\/4)$, $T = cos(x\/4)$, $B = 4 (1 - T)^2 = abs(1 - X)^4 ⩾ 0$, and $P = L_1 + L_3 X + L_4 X^2 + L_6 X^4$. Note that $(1 - X)^4 = (-2 i sin(x\/8))^4 X^2 = 16 sin^4 (x\/8) X^2 = 4 (1 - cos(x\/4))^2 X^2 = B X^2$. Dividing @etd5-clear-defect by $h H(i y) X^2$ shows that the estimate vanishes if and only if
$ e^(i (c_7 - 1\/2) x) = P/X^2 + B v . $ <etd5-cancel>
First suppose $B = 0$. Then $T = 1$, so $x = 8 π m$ with a nonzero integer $m$. Since $X = 1$ and $L_1 + L_3 + L_4 + L_6 = 1$, the right side of @etd5-cancel equals $1$, whereas the left side is $e^(i (sqrt(5) - 1) 2 π m) = e^(2 π i m sqrt(5)) != 1$ because $sqrt(5)$ is irrational. Next suppose $B > 0$. Expanding $abs(P)^2 - 1$ and $R = "Re"(P\/X^2)$ in $T = cos(x\/4)$ with $2 T^2 - 1 = cos(x\/2)$ and the exact weights $L$ yields
$ R = (L_1 + L_6)(2 T^2 - 1) + L_3 T + L_4, quad abs(P)^2 - 1 = B J(T), \
  J(T) = ((-30 + 15 s) T^2 + (-40 + 18 s) T + 55 - 24 s)/9 . $
Combining $J(T)$ and $R$ gives the quadratic
$ Q(T) = J(T) - 2/5 (1 - R) = (s - 4/3) T^2 + (-272/45 + 38 s/15) T + (257/45 - 38 s/15) . $
Its leading coefficient satisfies $s - 4\/3 > 0$, and its discriminant equals
$ (-272/45 + 38 s/15)^2 - 4 (s - 4/3)(257/45 - 38 s/15) = 303244/2025 - 45212 s/675 approx -0.0234 < 0 . $
Hence $Q(T) > 0$ for all real $T$. Multiplying by $B > 0$ gives
$ abs(P/X^2 + B/5)^2 - (1 + B/5)^2 = (abs(P)^2 - 1) + 2/5 B (R - 1) = B Q(T) > 0, $
so $abs(P\/X^2 + B\/5) > 1 + B\/5$. For every $v$ in the disk $abs(v - 1\/5) ⩽ 1\/5$, the reverse triangle inequality gives
$ abs(P/X^2 + B v) = abs((P/X^2 + B/5) + B (v - 1/5)) ⩾ abs(P/X^2 + B/5) - B/5 > 1, $
so the right side of @etd5-cancel lies strictly outside the unit circle and cannot equal $e^(i (c_7 - 1\/2) x)$.]

Two honest qualifications belong beside @etd5-clear. First, the theorem gives no uniform positive lower bound as $x -> infinity$, because at multiples $x = 8 π m$ where $m sqrt(5)$ approaches an integer, $e^(2 π i m sqrt(5)) - 1$ can become arbitrarily small. Second, superposed forces can cancel: for the real cosine $cos(x s)$ at $y = 0$, the real part of $e^(i c_7 x) - P$ changes sign near $x approx 15.31$ with error about $0.102 h$. Within the rotating square $abs(x), abs(y) ⩽ 100$, however, numerical enclosures show that wherever the true error exceeds one per cent of its peak, the ratio of error to estimate stays at most $0.763$ for #name("ETDRK54") (against $143.8$ for #name("ETDRK43")), at most $0.502$ for weak damping $u' = 200 i u - 0.01 u$ (against $143.3$), and at most $0.072$ for the slow cosine $u' = -40 i u + cos(3 t)$ at any starting phase (against infinity for both #name("ETDRK43") and #name("ETDRK54FSAL")). Because $H(i y) -> 6$ rather than $0$ as $abs(y) -> infinity$, #name("ETDRK54") remains directly sensitive to fast damping written in $N$.

*Measured cost and choice.* On the sixteen waves of @sixteen-waves (measured against the same per-wave minima as @scores), #name("ETDRK54") gives geometric-mean / worst ratios $3.31 \/ 7.00$ at final error $10^(-3)$, $1.32 \/ 2.39$ at $10^(-6)$ and $1.61 \/ 2.93$ at $10^(-9)$, against $1.94 \/ 3.31$, $2.24 \/ 4.75$ and $3.99 \/ 9.71$ for #name("ETDRK43"). The six-call pair #name("ETDRK54FSAL") gives $1.26 \/ 2.31$, $1.09 \/ 1.88$ and $1.33 \/ 2.51$, saving roughly a fifth of the calls of #name("ETDRK54") at the price of its exact blind spots. Because #name("ETDRK54") is dearer at loose accuracy ($10^(-3)$) and keeps more arrays per mode (@memory), #name("ETDRK43") remains the default for problems with a linear part, while #name("ETDRK54") is the recommended fifth-order exponential option at $10^(-6)$ and tighter tolerances.

*Earlier work.* As proved by #cite(<Butcher1964>, supplement: [pp. 180--186]), no five-stage explicit Runge–Kutta method reaches order five, and six-stage fifth-order processes exist; minimal-stage classical 5(4) families were constructed by #cite(<Papakostas1996>, supplement: [pp. 1165--1181]), and the classical endpoint-reusing family to which the zero-limit weights of #name("ETDRK54FSAL") belong was derived by #cite(<Balac2013a>). For exponential integrators, Berland, Owren and Skaflestad built a six-stage non-stiff fifth-order method from a table of Fehlberg without an error estimate #source(<Berland2006a>, supplement: [Chapter 3, Section 3.4]), which #cite(<Berland2007>, supplement: [preprint, Section A.2.13]) note usually performs worse than fourth-order methods because of a large error constant. Stiff exponential B-series were developed by #cite(<Luan2013>, supplement: [pp. 3431--3445]), and #cite(<Luan2014>, supplement: [Theorem 5.1, p. 174, and p. 178]) proved that no explicit exponential Runge–Kutta method reaches stiff order five in six or fewer stages and constructed eight-stage stiff fifth-order methods. The six-stage pair ETD35 was proposed by #cite(<Whalen2015>, supplement: [Table 2, p. 584, and Appendix B, pp. 596--599]), whose printed weight $b_3$ carries a misprint ($-497$ in place of $-467$ before $ψ_2$) and whose order conditions treat $L$ and $N_u$ as commuting, leaving ETD35 with order four rather than five on coupled non-commuting systems (for instance on $x' = x$, $y' = x + y$ with $L = "diag"(0, 1)$ and $N = (x, x)$, where the error in $y$ at time one falls like $-e\/(11520 n^4)$). The reflection condition in @etd5-reflect appears in #cite(<Celledoni2008>, supplement: [Eq. (8), p. 306]) as part of time-symmetry for exponential integrators. Deceived error estimators and quadrature null rules are examined in #cite(<Davis1984>, supplement: [pp. 420--424]), #cite(<Lyness1983>, supplement: [pp. 63--87]), #cite(<Berntsen1991>, supplement: [pp. 233--252]) and #cite(<Zoto2023>, supplement: [pp. 10--12]).

== Can one call to the force be enough? <adams>

The formulas so far need only the present state and time. The method #name("LawsonAdamsBashforth") remembers. Seen by the travelling wave, the force is $G(s) = e^(-s h L) N(u(t+s h), t+s h)$, and @identity reads $u(t+h) = e^(h L) (u(t) + h integral_0^1 G(s) dif s)$. Let $t = t_n = n h$ and $N_n = N(u_n, t_n)$. At the ends of the last steps $G$ is known without a new call, $G(-j) = e^(j h L) N_(n-j)$. The method of order $k$ integrates the polynomial through the $k$ values $j = 0, ..., k-1$:
$ u_(n+1) = e^(h L) u_n + h sum_(j=0)^(k-1) β_j e^((j+1) h L) N_(n-j), $ <adams-step>
$ k=3: quad β = 1/12 (23, -16, 5), quad quad k=4: quad β = 1/24 (55, -59, 37, -9). $
For three values, for example, the basis polynomials are $(s+1)(s+2)\/2$, $-s(s+2)$ and $s(s+1)\/2$, and their integrals over $[0,1]$ are $23\/12$, $-16\/12$ and $5\/12$. Once these values are there, a step costs a single call, whatever the order.

#proposition[Let $h>0$, let $abs(e^(s h L) v) ⩽ abs(v)$ for $s⩾0$, and let $G^((k))$ be the derivative of order $k$ in $s$. (a) From exact values one step of @adams-step has an error of at most $C_k h max abs(G^((k)))$ with $C_3 = 3\/8$ and $C_4 = 251\/720$, the maximum taken over $1-k ⩽ s ⩽ 1$. (b) If this error is at most $C h^(k+1)$, if $N$ satisfies $abs(N(v,t)-N(w,t)) ⩽ Λ abs(v-w)$ with $Λ>0$, and if the first $k$ values are exact, the error after $n$ steps is at most $C h^k (e^(Λ_k n h)-1)\/Λ_k$ with $Λ_3 = 11 Λ\/3$ and $Λ_4 = 20 Λ\/3$.
] <adams-error>

#proof[(a) The difference of $G(s)$ and the polynomial is $s (s+1) ... (s+k-1)$ times the divided difference of $G$ at $s, 0, -1, ..., -k+1$. The latter is the mean of $G^((k))\/k!$ over a simplex, so that its modulus is at most $max abs(G^((k)))\/k!$. On $[0,1]$ the product is not negative. Its integral, divided by $k!$, is $(1\/4+1+1)\/6 = 3\/8$ for $k=3$ and $(1\/5+3\/2+11\/3+3)\/24 = 251\/720$ for $k=4$. The factor $e^(h L)$ does not enlarge the error. (b) Let $m_n$ be the largest error up to step $n$. The computed and the exact values of $N_(n-j)$ differ by at most $Λ m_n$. Hence $m_(n+1) ⩽ (1 + h Λ sum_j abs(β_j)) m_n + C h^(k+1)$ with $sum_j abs(β_j) = 44\/12$ and $160\/24$. The proof of @run-error does the rest.]

The first $k-1$ steps are taken by #name("LawsonRK4"), and so are the first ones after every change of the length. A change of the state from outside also ends this past. A hundred equal steps of order four cost 109 calls. The price is the smaller room for a force $μ u$ in $N$. Let $"Re" λ=0$. A wave that each step multiplies by the same number $q e^(h λ)$ solves @adams-step when $q - 1 = ζ sum_j β_j q^(-j)$ with $ζ = h μ$. After a multiplication by $q^(k-1)$ this is an equation of degree $k$. A nonzero root that occurs several times brings powers of $n$ as factors, and a root zero concerns the first steps alone. All solutions stay bounded if and only if every root has modulus at most one and those of modulus one are simple. At $ζ=0$ one root is one and the others are zero. The root near one is $1+ζ+O(ζ^2)$ and lies inside the circle for small negative $ζ$. The numbers $ζ$ that belong to a root on the circle form a curve, which touches the imaginary axis at zero and runs to the right of it by the signs below. Small imaginary $ζ$ are therefore stable too, up to the first place where the curve crosses the axis. For $k=3$ and $q = e^(i θ)$ the real part of $ζ$ has the sign of $(1 - cos θ)^2 (10 cos θ - 1)$, so that $ζ$ is imaginary at $cos θ = 1\/10$. There $abs(ζ) = 12\/(5 sqrt(11)) ≈ 0.724$. For $k=4$ it has the sign of $(1-cos θ)^3 (9 cos θ + 4)$, which gives $abs(ζ) = (4\/15) sqrt(13\/5) ≈ 0.430$. For a damping $ζ$ is real. With $c = cos θ$ the imaginary part of $ζ$ has the sign of $sin θ (17 - 21 c + 10 c^2)$ for $k=3$ and of $sin θ (17 - 39 c + 46 c^2 - 18 c^3)$ for $k=4$. Neither bracket vanishes. The first has no real root, and the second is at least $17 - 39 c + 28 c^2 > 0$ for $0 ⩽ c ⩽ 1$ and at least $17$ for $c ⩽ 0$. A root therefore reaches the circle at $q=-1$, where $abs(ζ) = 2\/sum_j abs(β_j)$, that is, $6\/11$ and $3\/10$. At each of these four places the sign changes, so that the curve crosses the axis and a root leaves the circle. This root is simple there and all others lie inside, so that the limit itself is still allowed. The limits of the classical method, $2.83$ and $2.79$, are roughly four to nine times as large, and its step costs four calls. The method pays when the accuracy wanted asks for short steps anyway.

*Earlier work.* These are the formulas of Adams and Bashforth with an integrating factor. The constants $C_k$ stand in #cite(<Hairer1993a>, supplement: [Table 1.1, p. 358]), and the two-step integrating-factor method is given by #cite(<Cox2002>, supplement: [Eq. (31), p. 436]).

== How do the methods of Eichwald and Krogstad use the past? <parts>

@past took a polynomial $P$ out of the force, integrated it exactly, and left the rest to a method of Lawson. Written for $u$, the step is
$ U_j &= e^(c_j z) u_0 + Π(c_j) + h sum_(l<j) a_(j l) e^((c_j-c_l) z) (N_l - P(c_l)), \
  u_1 &= e^z u_0 + Π(1) + h sum_j b_j e^((1-c_j) z) (N_j - P(c_j)), $ <parts-step>
with the numbers of any formula of @classical and with $Π$ of @foretold. By @past-error the order is that of the formula, provided that $P_m$ is of the size $h^m$. The two methods differ in the polynomial. Let the last step have the length $H$ and the one before it the length $J$. In the first step both know the present force alone, and start with $P = N_n$. The lengths are those of the accepted steps, with their signs.

*From the values of the force.* The method #name("GeneralizedLawson") takes the polynomial through the last forces themselves; for equal steps, the formula is given by #cite(<Krogstad2005>, supplement: [Eqs. (58) and (59), p. 81]). With the slopes $D_1 = (N_n - N_(n-1))\/H$ and $D_2 = (N_(n-1) - N_(n-2))\/J$ and the curvature $C = 2 (D_1 - D_2)\/(H+J)$, Newton's formula at a time $τ$ after the start of the step reads $N_n + D_1 τ + C τ (τ+H)\/2$. Therefore
$ q=1: quad P_1 = h D_1, quad quad q=2: quad P_1 = h (D_1 + H C\/2), quad P_2 = h^2 C . $
With only one earlier force, or when the last two steps went in opposite directions, the second formula falls back to the first.

*From the motion of the last step.* The method #name("ModifiedLawson") takes the Taylor polynomial of the force, $P_1 = h N'$ and $P_2 = h^2 N''$, as #cite(<Eichwald2013>, supplement: [Eq. (IV.8), p. 61]) proposed. Eichwald computes the derivatives from an interpolation inside the last step that belongs to the formula. The library uses the two ends of the last step, where the state and the force are known for every formula. The function $v(s) = e^((H-s) L) u(t-H+s)$ carries that step forward to the present time $t$. By @equation its derivative is $v'(s) = e^((H-s) L) N(t-H+s)$, and differentiating twice more at $s=H$ gives
$ N' = v'' + L N, quad N'' = v''' + 2 L N' - L^2 N = v''' + 2 L v'' + L^2 N . $ <from-motion>
The slopes $A = e^(H L) N(t-H)$ and $N$ at the two ends and the mean slope $B = (u(t) - e^(H L) u(t-H))\/H$ determine a cubic polynomial. Its derivatives at the end are
$ v'' ≈ 1/H (2 (A-B) + 4 (N-B)), quad v''' ≈ 6/H^2 ((A-B) + (N-B)) . $ <hermite>
For both methods the degree $q$ of the polynomial is zero, one or two, and the terms beyond it are left out.

#proposition[Let $H>0$ and let $v$ have four continuous derivatives on $[0,H]$, with $abs(v^((4))) ⩽ M$. The two values in @hermite miss $v''(H)$ and $v'''(H)$ by at most $M H^2\/12$ and $M H\/2$.
] <hermite-error>

#proof[Derivatives without argument stand at $s=H$, where $v' = N$. Taylor's formula with integral remainder gives $v'(0) = N - H v'' + H^2 v'''\/2 - R_1$ and $v(0) = v(H) - H N + H^2 v''\/2 - H^3 v'''\/6 + R_2$ with
$ R_1 = integral_0^H s^2/2 v^((4)) (s) dif s, quad R_2 = integral_0^H s^3/6 v^((4)) (s) dif s . $
Hence
$ A = N - H v'' + H^2/2 v''' - R_1, quad B = 1/H (v(H) - v(0)) = N - H/2 v'' + H^2/6 v''' - R_2/H . $
Inserted in @hermite, the terms with $N$ cancel, those with $v''$ and $v'''$ add up to the exact values, and the errors are
$ 1/H (-2 R_1 + 6/H R_2) &= 1/H integral_0^H (s^3/H - s^2) v^((4)) dif s, \
  6/H^2 (-R_1 + 2/H R_2) &= 6/H^2 integral_0^H (s^3/(3 H) - s^2/2) v^((4)) dif s . $
Both factors of $v^((4))$ keep one sign on $[0,H]$. Their integrals have the moduli $H^3\/12$ and $H^3\/12$, which gives $M H^2\/12$ and $M H\/2$.]

Along a smooth solution, for a fixed $L$ and with earlier steps that stay bounded, both polynomials thus have $P_m = O(h^m)$, and the local order of the formula is kept. Which of the two is better depends on the wave. The first uses up to three forces, the second the state as well, and it needs no step before the last.

*From the present state alone.* The method #name("OptimizedLawson") applies @rotation at the start of each step. With $α = "Im"⟨u,N⟩\/⟨u,u⟩$, one number for all modes and fields and zero if the computed squared norm vanishes, it takes a step of the method of Lawson with $L + i α$ in place of $L$ and $N - i α u$ in place of $N$. The equation is unchanged. For bounded $α$ the proof of @lawson-order gives the same local order, since $α$ stays fixed throughout a step. The state must be complex and the linear part diagonal.

== Which waves may use the past of their force? <limit>

The method #name("GeneralizedLawson") draws a polynomial through the present force and up to two earlier ones, at the ends of accepted steps. The method #name("ModifiedLawson") estimates the derivatives of the force from the step before. Both subtract the polynomial from $N$ and integrate it exactly (@past). A polynomial predicts a slow force well and a fast one badly. The library therefore puts three questions to every component of the state in every step. It omits the polynomial in a component that fails one of them. Other components can still influence this one through the force.

*Can the formula follow the turn?* The answer is yes if $abs("Im"(h λ)) + "Re"(h λ) ⩽ 1$. A free wave may turn by one radian in the step, a damped wave by more. Beyond this limit the exact integral of the polynomial and its sampled values in the formula need no longer cancel, and the rest feeds the wave. For a constant force and a turn of ten radians the weights $b_j$ and nodes $c_j$ of #name("LawsonDP54") leave
$ abs((e^(10i)-1)/(10i) - sum_j b_j e^((1-c_j)10i)) approx #number("defect"). $

*Does the wave answer the force?* The answer is yes if $abs(λ u + N) ⩽ abs(N)$. For $λ ≠ 0$ the wave is then at least as close to the balance $-N\/λ$ as rest is. If $"Re"(h λ) ⩽ -1$, at most $1\/e$ of the free amplitude remains at the end of the step, and the weaker condition $"Re"((λ u + N) overline(N)) ⩽ abs(N)^2$ suffices. It still refuses a force $-μ u$ with $μ > 0$, a pure additional damping, which the polynomial could turn into growth.

*Is the force steady?* From the second step on let $D = (N_n - N_(n-1))\/H$ be the last change of the force divided by the length of the last step, for both methods. The answer is yes if $abs(h D) ⩽ abs(N)$ and $abs(D) ⩽ abs(D-λ N)$. The force must change little within a step, and not faster than it does in the frame of the wave. Take $u_0=0$, $λ=-0.1$, $N=e^(-50t)$ and $h=0.1$. After the first step the change of the force is #number("slope") times the force that remains, and the second step does without the polynomial.

A component that passes keeps the constant $P_0 = N$. The slope and the curvature of its polynomial must pass a last test. In the notation of @foretold the slope is kept if $abs(P_1) ⩽ abs(N)$, and the curvature if also $abs(P_2) ⩽ abs(P_1)$. In all these comparisons the answer is no when the right side is zero. A slope that was kept stays as it is when the curvature is dropped. A field without a linear part gets no polynomial. A field with rates that are given as zero goes through the tests.

A pair of fields $x$ and $y$ has a matrix with the rows $(a,b)$ and $(c,d)$ for each wave. Both of its eigenvalues must pass the test of the turn, and both must satisfy $"Re"(h λ) ⩽ -1$ to allow the weaker condition. In a standing wave each field vanishes in turn. When $abs(b c) > abs(a-d)^2\/4$ the library therefore measures the two fields together, with the squared size $abs(c) abs(x)^2 + abs(b) abs(y)^2$. Otherwise it tests each field by itself. In the tests $L u$ and $L N$ take the place of $λ u$ and $λ N$, and the weaker condition uses the real inner product with the same weights.

These limits are precautions. What do they leave? We put the questions to a free wave whose frequency is shifted by a force that acts on every wave of a sea, $u'=-i ω u+i α u$ with $i α u$ in $N$. The exact amplitude is constant.

#drawing("gain",width:92%,caption:[Mean logarithmic growth of the amplitude per step for the shifted wave with `GeneralizedLawson()`, in parts per million, against the turn $h ω$ of the wave and the turn $h α$ of the shift. The mean is taken over #number("gainSteps") steps. The scale is linear within 0.01 and logarithmic beyond. In the red regions the amplitude decays.]) <fig-gain>

In most of @fig-gain the amplitude decays or changes by less than a hundredth of a part per million. The largest growth in the figure, #number("gainWith") parts per million, would multiply an amplitude by #number("gainMillion") in a million steps. If both turns are at most half a radian in size, the largest growth is #number("gainHalf"), and the factor #number("gainHalfMillion"). Decay counts as well. At the largest measured decay a wave would lose #number("gainLoss") parts per million in a step, and #number("gainLossHalf") per cent of its amplitude in a million steps. For turns of at most a quarter of a radian the largest extrapolated loss is about #number("gainLossQuarter") per cent.

In a run of such length keep both turns below a quarter of a radian for every wave that matters. With the plain #name("LawsonDP54") only the additional turn $y = h α$ counts, because it works in the frame of the wave. In each step it multiplies the squared amplitude by
$ 1 - y^6/1800 + y^8/1600 - y^10/14400 + y^12/360000. $
This number is below one for $0 < abs(y) < 0.997$, whatever the turn $h ω$.

== How does a run choose its steps? <step-control>

Let $p$ be the power with which the estimate of a method shrinks, one more than the lower of the two orders of its pair. For the built-in pairs this is the order of the result. Let $"err"_n$ be the number $"err"$ of the step $n$ (@accept). In the last trial $"err" = φ h^p$, with a factor $φ$ that belongs to the wave. The length that just meets the tolerance is then $h thin "err"^(-1\/p)$. Apart from the limits below, the laws multiply the last length by $0.9$ times a product of powers of the last errors and lengths:
$ h_(n+1)/h_n = 0.9 thin f_n, quad cases(
  "ElementaryController" & f_n = "err"_n^(-1\/p),
  "PIController" & f_n = "err"_n^(-3\/(5 p)) thin "err"_(n-1)^(1\/(5 p)),
  "H211b" & f_n = ("err"_n "err"_(n-1))^(-1\/(4 p)) thin (h_n\/h_(n-1))^(-1\/4),
  "H211PI" & f_n = ("err"_n "err"_(n-1))^(-1\/(6 p)) .) $ <laws>
The default for a problem with a linear part, #name("SteadyController"), uses the first law and keeps $h_n$ as long as the proposal lies between $0.95 h_n$ and $1.2 h_n$ (@tolerance). In a wave with a constant factor $φ>0$ it therefore keeps any length from $3\/4$ to $18\/19$ of the longest one allowed, $φ^(-1\/p)$. Without a linear part a new length costs nothing, and #name("PIController") leads.

Why should one use the error before the last? A law that trusts the last error alone jumps to the new length at once, overshoots when the error is noisy, and pays with rejected steps. The others approach it gradually, as @fig-laws shows for a sudden change of the wave.

#proposition[Let $"err"_n = φ h_n^p$ with a constant $φ>0$ and $h_n>0$, and let no limit intervene. Then $log h_n$ tends to $log (0.9^κ φ^(-1\/p))$, where $κ = 1$, $5\/2$, $2$ and $3$ in the order of @laws. The difference between $log h_n$ and this limit is a linear combination of powers $q^n$, where $q$ is zero for the first law, $(1 plus.minus sqrt(6))\/5$ for the second, $1\/2$ or zero for the third, and $1\/2$ or $1\/3$ for the last.
] <law-roots>

#proof[With $x_n = log h_n$ and $log "err"_n = log φ + p x_n$ the laws become the recursions
$ x_(n+1) = c, quad x_(n+1) = 2/5 x_n + 1/5 x_(n-1) + c, quad x_(n+1) = 1/2 x_n + c, quad x_(n+1) = 5/6 x_n - 1/6 x_(n-1) + c, $
each with its own constant $c$. Their roots solve $q=0$, $q^2 = 2 q\/5 + 1\/5$, $q^2 = q\/2$ and $q^2 = 5 q\/6 - 1\/6$. These are the given numbers, all of modulus less than one, the largest being $(1+sqrt(6))\/5 ≈ 0.690$. In the limit $f_n = 1\/0.9$. The errors are then equal, and with the sum $-1\/(κ p)$ of their exponents, $1\/κ = 1$, $2\/5$, $1\/2$ and $1\/3$, the limit satisfies $"err" = 0.9^(κ p)$, which is $h = 0.9^κ φ^(-1\/p)$.]

#drawing("laws",width:100%,caption:[The length of the step under the five laws, for a method of order four. The factor $φ$ of its error $φ h^4$ is a hundred times smaller from step 6 to step 20 (shaded) than before and after. The first two laws reach the new length at once. The others approach it with the roots of @law-roots and would settle at $0.9^κ$ times the longest length allowed, $φ^(-1\/4)$. On the right the finer scale shows the second change, where every law repeats one step.]) <fig-laws>

*The limits.* From one step to the next the length changes at most by the factor five, and it does not grow after a rejection. A step is rejected when its result is not finite or when $"err" > 1$. It is then repeated from the same state with its length times $0.9 thin "err"^(-1\/p)$, at least one fifth and at most nine tenths of it, and with one fifth when the result is infinite or undefined. After twenty repetitions without success the run stops with a message, and earlier if the clock no longer moves. The laws with two errors take the error of the last accepted step in the same direction. When there is none, in the first step and after a step that was cut short, the elementary law takes over. An error below the relative spacing $ε$ of the numbers counts as $ε$. After a relaxation the length in the laws is the one that the step really had.

*The last step.* A proposal that reaches the end of the run, or misses it by rounding errors alone, is replaced by exactly what is left. With a relaxation a step can last longer than its trial. A proposal of more than nine tenths of what is left then takes half of it, and the last step ends by the rule of @relaxation-search. After a step that was cut short the run returns to the longer proposal and forgets the small error, so that a run continued later does not begin with a tiny step.

*The scale of a field.* The tolerance `atol` that the library chooses is $"rtol"\/100$ times the size of the field at the start, its largest modulus (@tolerance). In a standing wave, however, one of the two fields vanishes for an instant. For a pair with the rows $(a,b)$ and $(c,d)$ of @limit the size of $x$ is therefore the largest value of $abs(x)$ and $abs(b y) τ$ over all waves, and that of $y$ the largest of $abs(y)$ and $abs(c x) τ$, where
$ τ = min(ℓ, 1/sqrt(max(abs(b c), abs(a-d)^2\/4, abs(a+d)^2\/4))) $ <pair-scale>
and $ℓ$ is the length of the run. The equations $x' = b y$, $y' = c x$ with $b c = -ω^2$ show why. Their solution $x(t) = x_0 cos ω t + (b y_0\/ω) sin ω t$ owes at most $abs(b y_0)\/ω$ to the other field, and in a time $ℓ$ at most $abs(b y_0) ℓ$.

*The first trial.* Before the first step nothing is known of $φ$. If you give no `first_step`, the library adapts a proposal of #cite(<Hairer1993a>, supplement: [algorithm (4.14), p. 169]), who take up an idea of Gladwell, Shampine and Brankin, to the frame of the free waves, whose motion costs no error. Measure every field entry by entry in units of its tolerance at the start, as in @accept with $u_1 = u_0$, and let $d_0$ and $d_1$ be the largest moduli in $u$ and in $N(u,t)$. From here on let $ℓ$ be the length of the run, or `max_step` if this is shorter. A step $h_0 = d_0\/(100 d_1)$, at most $ℓ$, would change $u$ by one hundredth of its size through the force alone. Without a force at the start $h_0 = ℓ\/100$, and if $h_0$ vanishes, $h_0 = ℓ\/10^6$. One call at the end of this small step, for the state $tilde(u) = e^(h_0 L) (u + h_0 N(u,t))$, gives
$ d_2 = 1/h_0 norm(N(tilde(u), t+h_0) - e^(h_0 L) N(u,t)) , $
the size of the second derivative in the frame of the waves. In a run backwards $-h_0$ stands in the state, in the time and in the two exponentials. The first trial is the smallest of $100 h_0$, $ℓ$ and, unless $d_1$ and $d_2$ both vanish, $(100 max(d_1,d_2))^(-1\/p)$. The control corrects it from the first error on. If the small step ends in an undefined state, $h_0\/100$ is tried first.

*Earlier work.* The PI control is due to #cite(<Gustafsson1988>, supplement: [Eq. (9), p. 276]). The general form of such laws and the design by their roots are due to #cite(<Soderlind2003>, supplement: [Eq. (18), p. 7]). The library offers his PI.4.2 #source(<Soderlind2002>, supplement:[p. 15 of the preprint]) and, from the later paper, H211PI (p. 17 and Table III, p. 24) and H211b with $b=4$ (Eq. (31), p. 13); their unified recursion and computational stability in adaptive codes are examined in #cite(<Soderlind2006>, supplement: [pp. 230--231]). To keep a length that is nearly right is the advice of #cite(<Hairer1996>, supplement: [p. 124]), who use the limits 1 and 1.2.

== What does the estimate see after whole turns? <whole-turns>

By @hidden the estimate sees the weak damping of a wave to first order, for any fixed angle $ω h ≠ 0$. The critical case is a wave that makes one or more whole turns in each half of the step. The start, the middle and the end, where the result takes its four forces, then show the same phase. To first order the result contains nothing of the damping, and everything rests on the fifth value. How much does it reveal?

#proposition[Let the wave of @hidden make $2 r$ whole turns in the step, $r = 1, 2, ...$, with $u_0 ≠ 0$ and $μ ≠ 0$. At fixed $r$, to first order in $h μ$ the result $u_1$ contains nothing of the damping, and the share of the missed change $h μ u_0$ that the estimate sees satisfies
$ lim_(h μ → 0) abs(u_1^star - u_1)/abs(h μ u_0) > 1/(4 r^2). $
] <share>

#proof[In the notation of @hidden and its proof, $abs(z) = 4 π r$ and $e^z = e^(z\/2) = 1$. The parabola $cal(E)$ takes the value one at its three nodes and is equal to one. The forces $N_1$ to $N_4$ are $μ u_0$ to first order, so that $u_1 = u_0 + h μ u_0 φ_1(z) + O((h μ)^2)$, and $φ_1(z) = (e^z-1)\/z = 0$. The change of the exact solution is $h μ u_0$ to first order.

By @difference the difference sees the share $4 abs(e^(c z) - 1) abs(χ(z))$ of this change. With $G=(1+sqrt(5))\/2$ and $c = G\/2$, the first modulus is $abs(e^(-2 π i r G) - 1) = 2 abs(sin(π r G))$. By the formula for $z^3 χ(z)$ in the proof of @hidden, the second is $abs(2 z + z^2\/2)\/abs(z)^3$, which exceeds $1\/(2 abs(z))$ because $z$ is imaginary. The share is therefore larger than $abs(sin(π r G))\/(π r)$.

It remains to keep $r G$ away from the integers. Let $m$ be the integer nearest to $r G$ and $δ = abs(r G - m) ⩽ 1\/2$. Since $G(1-G) = -1$, the number
$ (r G - m)(r (1-G) - m) = m^2 - r m - r^2 $
is an integer. It is not zero, because $G$ is irrational. The second factor differs from the first by $r (2G-1) = r sqrt(5)$, so that its modulus is at most $δ + r sqrt(5)$. Hence $δ (δ + r sqrt(5)) ⩾ 1$ and $δ ⩾ 1\/(r sqrt(5) + 1\/2)$. With $abs(sin(π r G)) = sin(π δ) ⩾ 2 δ$ the share is larger than
$ 2/(π r^2 (sqrt(5) + 1\/(2 r))), $
which exceeds $1\/(4 r^2)$ for $r ⩾ 2$, since then $π (sqrt(5) + 1\/4) < 8$. For $r=1$ the share itself is $abs(sin(π G)) sqrt(1+π^2)\/π^2$, about $0.31$. It exceeds $1\/4$, since $abs(sin(π G)) ⩾ 2(2-G) = 3-sqrt(5)$ and $(3-sqrt(5)) sqrt(1+π^2)\/π^2 > 0.255$.]

The whole turns are special, but they are not quite the worst places. A wave that makes 2.1 turns shows #number("shareNear") of what the result misses, a little less than after two turns (@fig-estimate).

== When does a run warn of a hidden force? <warning>

An adaptive run with `ETDRK43()` or `Krogstad43()` computes the estimate $f_0$ of @trace for the waves that turn more than once in a step. It looks at steps 1, 2, 4, 8, ... after each change of the length and at about one in sixteen besides, those whose number $n$ gives $n G$ a fractional part below $1\/16$. A force that returns periodically cannot always fall between two looks. The estimate is credible when the residual $abs(N_5 - P(c_5))$ stands out twice. It must exceed $sqrt(2) abs(N_2-N_3)$, which shows the errors of the stages. And it must stand out from the bend $N_1-N_2-N_3+N_4$, which a slow force has as well: either it exceeds the bend divided by $sqrt(50)$, or the bend is that of a turning force, $(I - e^(h L\/2))^2 f_0$, to within two per cent. In a pair one credible field is enough, and the missed change of each field is compared with its own tolerance. The run warns once, when the missed change of a credible estimate exceeds twenty times the tolerance. These four thresholds were chosen on examples and not derived.

== How does relaxation find its state? <relaxation-search>

By @relaxed the state with the right energy lies on the line $u_0 + γ (u_1 - u_0)$ at a $γ$ close to one. The method #name("Relaxation") looks for the zero of
$ ρ(γ) = cal(H)(u_0 + γ (u_1-u_0)) - cal(H)_0, $ <residual>
where $cal(H)_0$ is the energy at the start of the run, so that the errors of the steps do not add up. At $γ=0$ this function vanishes as well, up to rounding errors, and an iteration must not run there. The search starts at $γ=1$ with the slope $(ρ(1+δ) - ρ(1-δ))\/(2 δ)$, $δ = 1\/4096$, takes one step of Newton and then steps of the secant, as long as each reduces $abs(ρ)$ to less than half and stays within a tenth of $γ=1$. This nearly always ends after one or two values. Otherwise the search takes the interval of radius $δ$ around one and doubles its radius, up to the same tenth, until $ρ$ changes its sign, and closes in on the zero by chords and by halvings of the interval in turn. It ends when $abs(ρ)$ is at most $4 ε abs(cal(H)_0)$ or at most the rounding error of the energy, which is larger when the energy is a difference of large terms. The library measures this error: when $ρ$ changes its sign between two neighbouring numbers $γ$, it is the smaller of the two values $abs(ρ)$, and the largest one met so far counts. If there is no zero, an adaptive run repeats the step with a shorter length, five times at most, and a run with equal steps stops with a message.

The clock moves by $γ h$. To end at a given time, at the distance $h$, the step is tried with the length $a=h$ and then with $a = h\/γ$, as long as the gap $abs(γ a - h)$ falls to less than half each time and is more than a rounding error of $h$. If the rounding errors of the energy stop this earlier, a gap of at most $sqrt(ε) abs(h)$ is accepted.

*Near rest.* A state at rest has no line to move along. A step that does not change the state is accepted as it is, and so is one that changes its energy by rounding alone. To know this, the library follows $A(s) = cal(H)(u_0 + s (u_1-u_0))$ and measures its noise $ν$, the largest of $4 ε abs(cal(H)_0)$, of $abs(A(d) - 2 A(0) + A(-d))\/2$ with $d = 4 ε norm(u_0)_∞\/norm(u_1-u_0)_∞$, and of half the third differences of $A$ at the five points $1 + j sqrt(ε)\/2$ with $j = -2, ..., 2$. A smooth function contributes next to nothing to these differences. The step is accepted if $abs(A(1)-A(0)) ⩽ 4 ν$ and $abs(ρ(1)) ⩽ ν\/sqrt(ε)$.

*The frame of the waves.* The line can also be drawn in the frame that moves with the free waves, $u_γ = e^(γ h L) (u_0 + γ (e^(-h L) u_1 - u_0))$, with the option `frame = :interaction`. The free motion between $u_0$ and $u_γ$ is then exact, and a free wave is not changed at all. If the search finds no state on this line, the straight one is tried.

== How are the random increments computed? <increments>

@kicks asks for two independent increments with covariances $C_1$ before and $C_2$ after the motion, which together have the exact covariance of the linear equation and of which the first is close to half of it. The library chooses them so for a step of any length. Separate waves, and separate fields of a diagonal linear part, get independent increments. For complex fields the covariances are complex, the star denotes the conjugate transpose, and a standard normal number has independent real and imaginary parts of variance one half.

*One rate for each wave.* The increments are complex numbers with uniform phase, or real for a real wave, and the free motion multiplies the mean square of the first by $e^(2 x)$ with $x = h "Re" λ$. Two equal mean squares $V$ then solve
$ e^(2 x) V + V = abs(σ)^2 h (e^(2 x) - 1)/(2 x), quad "so that" quad V = abs(σ)^2 h/2 (tanh x)/x . $ <half-kick>
At $x=0$, for a wave that neither grows nor decays, both quotients take their limit one, and $V = abs(σ)^2 h\/2$. For small $x$ the mean square is $abs(σ)^2 h\/2 thin (1 - x^2\/3 + ...)$, as @halves demands. The right side of the first equation is the mean square of @random.

*Two coupled fields.* The two amplitudes $(σ_1,σ_2)$ form a column $σ$, and both fields feel the same Brownian motion. Let $Γ ⩾ 0$ be the strongest damping of the pair, the largest of the numbers $-"Re" λ$ of its two eigenvalues, or zero if both grow. The library takes
$ C_1 = 1/2 integral_0^h e^(-s M) σ σ^* e^(-s M^*) dif s, quad M = L + 2 Γ I, quad quad
  C_2 = C(h) - e^(h L) C_1 e^(h L^*), $ <pair-kicks>
where $C(h)$ is the integral in @halves.

#proposition[For $h > 0$ the matrix $C_2$ is a covariance, and $C_2 - C(h)\/2$ has no negative eigenvalue. Both conditions of @halves hold.
] <second-half>

#proof[Replace $s$ by $h-τ$ in $e^(h L) C_1 e^(h L^*) = 1\/2 integral_0^h e^(-4 Γ s) e^((h-s) L) σ σ^* e^((h-s) L^*) dif s$. Then
$ C_2 = integral_0^h (1 - 1/2 e^(-4 Γ (h-τ))) e^(τ L) σ σ^* e^(τ L^*) dif τ . $
The factor in brackets lies between $1\/2$ and $1$, and every matrix under the integral is a covariance. The first condition holds by the definition of $C_2$. For small $h$ the exponentials in $C_1$ are $I + O(h)$, which gives the second.]

Without the shift $2 Γ$ the matrix $e^(-s M)$ would grow with the damping and overflow in a long step. The matrix $C(h)$ solves $C' = L C + C L^* + σ σ^*$ with $C(0)=0$. The library sums the power series of this solution, $C(t) = sum_(k⩾0) t^(k+1)\/((k+1)!) thin A_k$ with $A_0 = σ σ^*$ and $A_(k+1) = L A_k + A_k L^*$, for a time $t = h\/2^m$ so short that $t norm(L)_∞ ⩽ 1\/4$, and doubles the time with $C(2 t) = C(t) + e^(t L) C(t) e^(t L^*)$, a sum of two covariances, in which no mean square loses digits. The integral in $C_1$ is computed in the same way with $-M$ in place of $L$. Two independent normal numbers $ξ_1$ and $ξ_2$ with mean square one, complex and of uniform phase for complex fields, then give the increment
$ (sqrt(C_(1 1)) ξ_1, quad C_(2 1)/sqrt(C_(1 1)) ξ_1 + sqrt(C_(2 2) - abs(C_(2 1))^2/C_(1 1)) ξ_2), $
where the indices number the entries of $C_1$ or of $C_2$. If $C_(1 1) = 0$, then $C_(2 1) = 0$ as well, and the increment is $(0, sqrt(C_(2 2)) ξ_2)$. A radicand that rounding makes negative counts as zero.

*Earlier work.* The exact covariance in one step is used by #cite(<Jentzen2009>, supplement: [p. 653]), and #cite(<Leimkuhler2015>, supplement: [method PNHL-S, p. 16 of the preprint arXiv:1405.4839]) place a single random kick in the middle of a step. On how much the order of such pieces matters they refer to Leimkuhler and Matthews.

== How are the functions of the linear part computed? <functions>

The formulas $φ_1 = (e^z-1)\/z$, $φ_2 = (φ_1-1)\/z$ and $φ_3 = (φ_2-1\/2)\/z$ of @phi-lemma (defined in #cite(<Hochbruck2010>, supplement: [Eqs. (2.10) and (2.11)])) lose all digits for small $z$, where they subtract equal numbers and divide by a small one. This cancellation was cured by #cite(<Kassam2005>, supplement: [Eqs. (2.6) and (2.7), p. 1220]) with integrals along a contour around $z$. The library uses the series and the recurrence, each where it is good.

*Small arguments.* For $abs(z) ⩽ 11\/8$ the series $φ_3 (z) = sum_(k⩾0) z^k\/(k+3)!$ is summed for methods of orders two and four, and $φ_4 (z) = sum_(k⩾0) z^k\/(k+4)!$ for the fifth-order exponential pairs, with 12 terms in single and 18 terms in double precision, and in other precisions until a term no longer changes the sum. After $n$ terms the remainder of $φ_m$ is at most
$ abs(z)^n/((n+m)!) 1/(1 - abs(z)\/(n+m+1)), $
which is below $4 times 10^(-11)$ and $7 times 10^(-18)$ for $φ_3$, and below $3 times 10^(-12)$ and $3 times 10^(-19)$ for $φ_4$. The recurrence then runs downwards, $φ_3 = z φ_4 + 1\/6$ (when needed), $φ_2 = z φ_3 + 1\/2$ and $φ_1 = z φ_2 + 1$, multiplying errors by numbers that are not large. The combination $W(z) = 3 φ_3 (z) - φ_2 (z)$ of #name("ETDRK54") vanishes at zero and is evaluated inside the radius $11\/8$ through the exact identity $W(z) = z (3 φ_4 (z) - φ_3 (z))$, avoiding small-argument cancellation, and directly as $3 φ_3 (z) - φ_2 (z)$ outside.

*Large arguments.* Beyond this radius the recurrence runs upwards and divides by $z$. One subtraction remains delicate. Near a multiple of $2 π i$ the number $e^z$ is close to one. For $abs(e^z-1) < 1\/4$ the library therefore uses another formula. From $abs(e^z)^2 = e^(2 "Re" z)$ follows
$ "Re" e^z - 1 = (e^(2 "Re" z) - 1 - ("Im" e^z)^2)/(1 + "Re" e^z), $
and every language has a function of its own for $e^(2 "Re" z) - 1$. Both terms above are at most $9\/4 thin abs(e^z-1)$ for $abs(e^z-1) ⩽ 1\/4$, since $e^(2 "Re" z) - 1 = 2 "Re"(e^z-1) + abs(e^z-1)^2$. Their rounding errors are therefore small compared with $abs(e^z-1)$, the size of the number wanted.

The function #name("phi") computes a single $φ_j$ for you. It sums the series for $abs(z) ⩽ j$, until a term no longer changes the sum, and takes the recurrence from the exponential upwards beyond.

*Pairs of fields.* A matrix with the rows $(a,b)$ and $(c,d)$ is $x I + W$ with $x = (a+d)\/2$ and a matrix $W$ of trace zero, for which $W^2 = y I$ with $y = (a-d)^2\/4 + b c$. Every power of it, and thus every function given by a power series, has the form $E I + O W$. With $r = sqrt(y)$ the eigenvalues are $x plus.minus r$, and
$ E = (f(x+r) + f(x-r))/2, quad O = (f(x+r) - f(x-r))/(2 r), $ <pair-function>
with $O = f'(x)$ when $r=0$.
This serves for eigenvalues that are far enough apart, $4 abs(r) ⩾ max(1, abs(x)\/2)$. The smaller of them is the determinant $D = a d - b c = x^2-y$ divided by the larger one, since a subtraction would lose digits. When the two eigenvalues are close to each other, @pair-function subtracts nearly equal numbers. The recurrence then works on the pair of numbers $(E,O)$ itself. The inverse of $x I + W$ is $(x I - W)\/D$, so that $φ_(m+1) = (φ_m - I\/m!) (x I + W)^(-1)$ has the coefficients
$ E_(m+1) = (x (E_m - 1\/m!) - y O_m)/D, quad O_(m+1) = (x O_m - (E_m - 1\/m!))/D . $
For close eigenvalues of modulus at most $11\/8$ the series, with the powers $(x I + W)^k = p_k I + q_k W$, $p_(k+1) = x p_k + y q_k$ and $q_(k+1) = p_k + x q_k$, and the downward recurrence $E_m = x E_(m+1) + y O_(m+1) + 1\/m!$, $O_m = E_(m+1) + x O_(m+1)$ serve as before. The exponential itself has $E = e^x cosh r$ and $O = e^x sinh(r)\/r$, or $e^x cos ω$ and $e^x sin(ω)\/ω$ with $ω = sqrt(-y)$ when $y<0$. A change of the length of the step asks for all these functions again, for every wave. This is why the default law keeps a length as long as it can.

== What is the state between two steps? <between>

A time wanted by `saveat`, or by #name("interpolate!") after a step, rarely falls on the end of a step. No interpolation is used. The library repeats the last step from its start with the shorter length that ends at this time, by the same formula and, for the methods of @parts, with the same polynomial of the time. The state has the order of the method, and the run goes on unchanged. It costs the calls of one equal step, and one more for #name("LawsonBS32"), #name("LawsonDP54") and #name("LawsonTsit54"). With a relaxation the step is repeated until it ends at this time. With #name("LawsonAdamsBashforth") the shorter step is taken by #name("LawsonRK4"). With a random force the state between two steps is not known, because it would need a part of an increment already drawn. Take steps that end at the times wanted.
