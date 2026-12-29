// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#let source = cite.with(form: "normal")
#let step(title) = [_#title._]

= What a step has to follow <split>

The shortest waves of a grid usually turn fastest. In the breather of @first the last mode turns through the angle $h k^2\/2$ in a step of length $h$, although it carries almost nothing. A classical explicit method amplifies a free wave that turns by more than a fixed angle in one step. The waves that matter least then dictate the step, and such equations are called stiff. The remedy of #cite(<Lawson1967>, supplement: [p. 374]), the integrating factor, starts from a simple remark. The free motion of each wave is known exactly, and what is known need not be computed. Write the equations, once they are discretised in space, as
$ (dif u)/(dif t) = L u + N(u,t). $ <equation>
The linear part $L$ moves each wave by itself. In the breather #name("DiagonalLinear") multiplies the coefficient of wavenumber $k$ by $λ_k = -i k^2\/2$. The remainder $N$ couples the waves and acts on each of them as a force. The constructor #name("SemilinearProblem") takes the function that evaluates $N$ and the operator $L$.

Once the free motion is out of the way, what does a step still have to follow? The answer of this chapter fits in one sentence: the phase between a wave and the force that acts on it. Every method of the library is a way to sample this phase. From this idea we derive which method suits which wave, a number that tells it for a wave of your own, why a finer grid makes some computations expensive and leaves others untouched, and when the error estimate can be trusted. Most sections end with a rule, drawn from the propositions and from measured costs.

== What remains when the free waves are known?

Let $s$ denote the fraction of the step already made, from $0$ to $1$. In the bounds we take $h>0$.

#proposition[Let $L$ be a constant matrix, let $u$ solve @equation, and let $N$ be continuous. For every step $h$,
$ u(t+h) = e^(h L) u(t) + h integral_0^1 e^((1-s)h L) N(u(t+s h),t+s h) dif s . $ <step>
] <identity>

#proof[Remove the free motion from the solution and put $v(s) = e^(-s h L) u(t+s h)$. The matrix $L$ commutes with its exponential. The product rule and @equation give
$ v'(s) = -h L e^(-s h L) u(t+s h) + h e^(-s h L) (L u + N)(t+s h) = h e^(-s h L) N(u(t+s h),t+s h). $
Integrate from $0$ to $1$ and multiply by $e^(h L)$. The left side becomes $e^(h L) (v(1)-v(0)) = u(t+h) - e^(h L) u(t)$.]

The first term of @step is the free motion, which the methods of the next sections compute exactly for a step of any length. All their errors come from the integral, hence from the force. One wave under one force shows what matters. Take
$ u' = -i ω u + e^(-i ν t) $ <forced>
with real frequencies. The wave alone turns like $e^(-i ω t)$ and the force like $e^(-i ν t)$. From the time zero, @step becomes
$ u(h) = e^(-i ω h) (u(0) + h integral_0^1 e^(i θ s) dif s), quad θ = (ω-ν) h. $ <phase>
In one step the wave turns by $ω h$ and the force by $ν h$. Their phase changes by the difference $θ$, and only this angle remains in the integral. If the strength of the force changes as well, the integral contains this change beside the angle. A wave can be easy to follow in two ways. It is _free_ when the difference $θ$ is small, and _bound_ when the turn $ν h$ of the force is small.

*Free waves.* In a sea the force on a wave comes from the other waves, and the lasting exchanges are resonant. For four waves with $k_1+k_2=k_3+k$ and $ω_1+ω_2=ω_3+ω$, each moving freely, the force $ψ_1 ψ_2 overline(ψ)_3$ on the wave $k$ turns with the frequency $ω_1+ω_2-ω_3=ω$. It turns with the wave, so that $θ=0$ however large $ω h$ may be.

*Bound waves.* A train that travels at the speed $V$ without change of shape carries its harmonic $k$ along at the frequency $V k$, whatever the frequency $ω(k)$ of this wave alone. The turn $ν h = V k h$ can be small while $ω h$ is large. A strongly damped mode under a slow force is bound in the same sense.

#drawing("phases",width:85%,caption:[Error of one step for @forced, divided by $h$. Light colours mark small errors. The method of Lawson is accurate on the diagonal, where the force turns with the wave, and the exponential method on the horizontal axis, where the force is slow. The circles are harmonics of a travelling train, the squares sketch the free waves of a sea. On the faint curve in the right panel the error changes sign.]) <fig-phases>

The library contains two families of methods. @fig-phases shows that one is at ease with free waves and the other with bound ones. The next two sections explain why.

== What does a method of Lawson see? <lawson-methods>

Let the computation travel with the wave. The variable $v$ of the last proof no longer contains the free motion. Lawson applies a classical Runge–Kutta method to its equation $v' = h e^(-s h L) N(e^(s h L) v, t+s h)$. Let $c_j$ be the nodes of the method, $a_(j l)$ its coefficients and $b_j$ its weights. In the original variable, the stages and the result of one step from $u_0$ are
$ U_j &= e^(c_j h L) u_0 + h sum_l a_(j l) e^((c_j-c_l) h L) N_l, quad N_j = N(U_j,t+c_j h), \
  u_1 &= e^(h L) u_0 + h sum_j b_j e^((1-c_j) h L) N_j. $ <lawson>
The force found at the fraction $c_j$ of the step travels with the wave to the time where it acts.

#proposition[Let the nodes lie in $[0,1]$, and let $sum_j b_j c_j^m = 1\/(m+1)$ for $m=0,...,p-1$, as in every method of order $p$. For @forced, one step from the exact value at time zero has the error
$ e^(-i ω h) h (sum_j b_j e^(i θ c_j) - integral_0^1 e^(i θ s) dif s), $ <lawson-defect>
of modulus at most $C h abs(θ)^p$ with $C = (1\/(p+1) + sum_j abs(b_j) c_j^p)\/p!$.
] <lawson-error>

#proof[Here $N_j = e^(-i ν c_j h)$, and $e^(-i ω (1-c_j) h) e^(-i ν c_j h) = e^(-i ω h) e^(i θ c_j)$. The result of the step is therefore $e^(-i ω h) (u(0) + h sum_j b_j e^(i θ c_j))$. Subtract @phase to obtain @lawson-defect. For the bound, write $e^(i ξ) = sum_(m<p) (i ξ)^m\/m! + r_p (ξ)$, where $abs(r_p (ξ)) ⩽ abs(ξ)^p\/p!$ for real $ξ$ by Taylor's formula. The conditions on the weights say that the sum and the integral agree on each power $s^m$ with $m<p$. There remains $sum_j b_j r_p (θ c_j) - integral_0^1 r_p (θ s) dif s$, whose modulus is at most $(abs(θ)^p\/p!) (sum_j abs(b_j) c_j^p + 1\/(p+1))$.]

Only the difference of the two frequencies remains in the size of the error. For #name("LawsonRK4") the sum is $e^(i θ\/2) (2+cos(θ\/2))\/3$ and the integral is $e^(i θ\/2) sin(θ\/2)\/(θ\/2)$. With the last quotient equal to one at $θ=0$, the modulus of the error is
$ h abs((2+cos(θ\/2))/3 - sin(θ\/2)/(θ\/2)) = (h θ^4)/2880 + O(h θ^6). $

A second property concerns the frame. A wave train may ride on a uniform current, or be described in a moving frame. The answer should not depend on it.

#proposition[Let the matrix $M$ commute with $L$, and let $e^(τ M) N(u,t) = N(e^(τ M) u,t)$ for all $τ$, $u$ and $t$. From the same state $u_0$, a step of an explicit Lawson method for the linear part $L+M$ is $e^(h M)$ times the step for $L$, with the same remainder $N$.
] <observer>

#proof[Mark by a tilde the quantities computed with $L+M$. We show $tilde(U)_j = e^(c_j h M) U_j$ by induction on the stages. Suppose it holds for all $l<j$. Then $tilde(N)_l = N(e^(c_l h M) U_l, t+c_l h) = e^(c_l h M) N_l$. Since the exponentials commute, $e^((c_j-c_l)h(L+M)) tilde(N)_l = e^(c_j h M) e^((c_j-c_l) h L) N_l$. The first line of @lawson, a sum over $l<j$ for an explicit method, gives $tilde(U)_j = e^(c_j h M) U_j$. This includes the first stage, where the sum is empty. The second line, with $1$ in the place of $c_j$, gives $tilde(u)_1 = e^(h M) u_1$.]

For $M = -V ∂_x$ the exponential $e^(τ M)$ translates a wave by $V τ$, which is the effect of a uniform current $V$. A remainder made of products and derivatives of the wave, without $x$ itself, commutes with translations, provided that the products are computed without aliasing. With the same steps, a computation at rest and one that moves with the current then give the same waves with the same errors. The property is lost when the current stays in $N$. The force on the wave $k$ then turns against it by the further angle $k V h$ in each step.

#figure(kind:table,numbers-table("current"),caption:[Calls to $N$ for a steep front of $u_t + u u_x = u_(x x)\/20$ on #number("borePoints") points to time #number("boreTime"), without a current and with a current of speed one. The tolerance is lowered in small steps until the error falls below #number("target"). Error and absolute tolerance are measured against the front without its mean, so that the current changes neither.]) <current>

In @current the current costs `LawsonDP54()` nothing once it stands in $L$, as @observer says. For the exponential method of the last line it is expensive in both places. The front broadens slowly without being carried along when we look at it from the frame of the current. Seen from the ground, the force on the wave $k$ turns with the frequency $k V$, and the next section shows that an exponential method has to follow this turn.

*Rule.* Remove a uniform current by a change of frame when the forcing allows it. Where the current has to stay, put it into the linear part.

== What does an exponential method see? <exponential-methods>

The second family keeps the exponential under the integral in @step and replaces the force by a polynomial in time. The integrals that result are the functions
$ φ_m (z) = integral_0^1 e^((1-s)z) s^(m-1)/(m-1)! dif s quad (m⩾1), quad φ_0(z) = e^z. $ <phi>

#lemma[For $m⩾0$, $φ_m (0) = 1\/m!$ and $z φ_(m+1)(z) = φ_m (z) - 1\/m!$. If $"Re" z ⩽ 0$ and $m⩾1$, then $abs(φ_m (z)) ⩽ 1\/m!$ and $abs(z φ_m (z)) ⩽ 2\/#box[$(m-1)!$]$.
] <phi-lemma>

#proof[The first claim is $integral_0^1 s^(m-1)\/#box[$(m-1)!$] dif s = 1\/m!$ for $m⩾1$, and $φ_0 (0)=1$. For the second with $m⩾1$, integrate by parts:
$ z φ_(m+1)(z) = [-e^((1-s)z) s^m/m!]_0^1 + integral_0^1 e^((1-s)z) s^(m-1)/(m-1)! dif s = -1/m! + φ_m (z). $
For $m=0$ the integral of $z e^((1-s)z)$ is $e^z-1$. When $"Re" z ⩽ 0$, the exponential in @phi has modulus at most one, which bounds $φ_m$ by $1\/m!$. The second claim then gives $abs(z φ_m (z)) ⩽ abs(φ_(m-1)(z)) + 1\/#box[$(m-1)!$] ⩽ 2\/#box[$(m-1)!$]$, since $abs(φ_0 (z)) ⩽ 1$ as well.]

By @phi a polynomial $P(s) = sum_(m=0)^q P_m s^m\/m!$ contributes exactly
$ integral_0^1 e^((1-s)z) P(s) dif s = sum_(m=0)^q P_m φ_(m+1)(z). $ <weights>
The method #name("ETDRK4") of #cite(<Cox2002>, supplement: [Eqs. (26) to (29), p. 436]) computes, with $φ_1$ taken at $h L\/2$, the stages
$ U_1 &= u_0, quad & U_2 &= e^(h L\/2) u_0 + h/2 φ_1 N_1, \
  U_3 &= e^(h L\/2) u_0 + h/2 φ_1 N_2, quad & U_4 &= e^(h L\/2) U_2 + h/2 φ_1 (2 N_3 - N_1) $
at the fractions $0$, $1/2$, $1/2$ and $1$ of the step, and then
$ u_1 = e^(h L) u_0 + h integral_0^1 e^((1-s) h L) P(s) dif s, $ <parabola>
where $P$ is the parabola with the values $N_1$ at $0$, $(N_2+N_3)\/2$ at $1/2$ and $N_4$ at $1$. The methods #name("Krogstad4") and #name("HochbruckOstermann4") compute other stages, and end with the same parabola. In the latter the value in the middle comes from a fifth stage.

#proposition[Let $u' = λ u + f(t)$ with $"Re" λ ⩽ 0$ and a complex force $f$ with three continuous derivatives. A step of these three methods from the exact value has an error of modulus at most $h^4 max abs(f''')\/192$. For @forced, with real frequencies, the bound is $h abs(ν h)^3\/192$, whatever $ω$ may be.
] <etd-error>

#proof[The stages give the force at its own times, so $P$ interpolates $g(s) = f(t+s h)$ at $0$, $1/2$ and $1$. By @step and @parabola the error is $h integral_0^1 e^((1-s)h λ) (P(s)-g(s)) dif s$, of modulus at most $h integral_0^1 abs(g-P) dif s$. Put $Q(s) = s(s-1/2)(s-1)$ and fix $s$ different from the three nodes. Choose $ζ$ with $abs(ζ)=1$ and $ζ (g(s)-P(s)) = abs(g(s)-P(s))$. The real function
$ Δ(τ) = "Re"(ζ (g(τ)-P(τ))) - abs(g(s)-P(s)) Q(τ)/Q(s) $
vanishes at the four points $0$, $1/2$, $1$ and $s$. By Rolle's theorem, applied three times, $Δ'''$ vanishes at some $τ$ in $(0,1)$. Since $P'''=0$ and $Q'''=6$, this gives $6 abs(g(s)-P(s)) = Q(s) "Re"(ζ g'''(τ))$, hence $abs(g(s)-P(s)) ⩽ abs(Q(s)) max abs(g''')\/6$. The integral of $abs(Q)$ is
$ 2 integral_0^(1\/2) (s/2 - (3 s^2)/2 + s^3) dif s = 2 (1/16 - 1/16 + 1/64) = 1/32. $
With $g''' = h^3 f'''$ the error is at most $h dot h^3 max abs(f''')\/(6 dot 32)$. For @forced, $abs(f''') = abs(ν)^3$.]

The bound is of order $h^4$, one order less than one expects in a step of a method of order four. For one fixed $λ$ and a force whose third derivative is Lipschitz continuous the error is indeed $O(h^5)$, because the integral of $Q$ vanishes. The merit of the bound is that it holds for all $λ$ at once, however fast a wave turns or decays within the step.

A force that does not change at all leaves no error. This has a consequence for waves that stand still.

#proposition[Let $L u_0 + N(u_0) = 0$, where $N$ does not depend on time. One step of these three methods from $u_0$ returns $u_0$, for every $h$.
] <steady>

#proof[The first stage is $u_0$. Suppose that all forces found so far are equal to $N(u_0) = -L u_0$. In these methods the forces enter the stage at the fraction $c$ of the step with weights whose sum is $c h φ_1(c h L)$, the exact effect of a constant force. The stage is therefore
$ e^(c h L) u_0 - c h φ_1(c h L) L u_0 = e^(c h L) u_0 - (e^(c h L) - I) u_0 = u_0, $
because $z φ_1(z) = e^z - 1$ by @phi-lemma. Its force is again $N(u_0)$. The result of the step is given by @parabola with a constant parabola, which is the same expression with $c=1$.]

@lawson-error explains the left panel of @fig-phases, and @etd-error the right one. A strongly damped mode under a constant unit force is bound as well. From rest, its exact value after one step is $h φ_1(h λ)$, close to $-1\/λ$, and an exponential method returns it exactly. The method #name("LawsonRK4") returns nearly $h\/6$, its last weight, when $h λ$ tends to $-infinity$. This is the large error on the right of @fig-balance.

== Which of the two angles is smaller on a whole wave? <angles>

A whole wave feels many forces at once, which turn with many frequencies. One number can still compare the two angles, and it takes no more than two evaluations of $N$. Let $N' = ∂_t N + (∂_u N) (L u + N)$ be the rate at which the force changes along the motion. For @forced it is $N' = -i ν N$, while $N' - L N = i (ω-ν) N$. The quotient of the two moduli is the quotient of the two angles $θ$ and $ν h$. For any state we therefore define
$ R = abs(N' - L N)/abs(N'), $ <ratio>
and call it the _phase ratio_. Its numerator is the rate at which the force changes for an observer who turns with the free waves, its denominator the rate in the frame of the computation. When the denominator alone vanishes, the force stands still and $R$ is infinite. When both vanish, as for a wave without a force, we put $R=0$.

#proposition[Let $L$ be diagonal with the entries $-i ω_k$, $ω_k$ real, and let the force on each wave be a finite sum of turning parts, $N_k (t) = sum_j f_(k j) e^(-i ν_(k j) t)$, with different real frequencies $ν_(k j)$ for each $k$. The means over long times satisfy
$ ⟨abs(N'-L N)^2⟩ = sum_(k,j) (ω_k-ν_(k j))^2 abs(f_(k j))^2, quad ⟨abs(N')^2⟩ = sum_(k,j) ν_(k j)^2 abs(f_(k j))^2. $
] <many-forces>

#proof[Here $N'_k = -i sum_j ν_(k j) f_(k j) e^(-i ν_(k j) t)$ and $(L N)_k = -i ω_k sum_j f_(k j) e^(-i ν_(k j) t)$, so that $(N'-L N)_k = i sum_j (ω_k - ν_(k j)) f_(k j) e^(-i ν_(k j) t)$. The squared modulus of such a sum is a double sum over $j$ and $l$, in which each term carries the factor $e^(-i (ν_(k j) - ν_(k l)) t)$. The mean of this factor over the times from $0$ to $T$ is one for $j=l$. For $j≠l$ its modulus is at most $2\/(T abs(ν_(k j)-ν_(k l)))$, which tends to zero. Only the squares $j=l$ remain, and the sum over $k$ gives both claims.]

Over long times each turning part thus counts with its strength. The first mean vanishes when every force turns with its wave, the second when every force stands still. A single state can give another number than the means. A wave with $ω=1$ under the force $e^(-i t) + e^(-2 i t)$ has the quotient $1\/sqrt(5) ≈ 0.45$ of the root mean squares, but $R = 1\/3$ at time zero and $R = 1$ at time $π$. For each wave of this book we therefore give the median of $R$ over the midpoints of ten equal parts of the run.

Like the cost of an exponential method, the phase ratio belongs to the frame of the computation. The function #name("phase_ratio") estimates $N'$ from two evaluations of $N$. It measures each field in units of its own force, and a coupled pair by the action of its waves, so that the units of the fields do not matter.

Do the costs follow this number? We measured how many calls to $N$ a final relative error of #number("target") takes (@costs-measured). The first wave is a sea of many waves with random phases in the model of #cite(<Majda1997>, supplement: [Eq. (2.1), p. 11]),
$ i ψ_t = abs(∂_x)^(1\/2) ψ + abs(∂_x)^(-1\/4) (abs(Ψ)^2 Ψ), quad Ψ = abs(∂_x)^(-1\/4) ψ, $ <mmt>
where $abs(∂_x)^a$ multiplies the wave $k$ by $abs(k)^a$, and the mean by zero when $a<0$. Its phase ratio is #number("ratioSea"), and its waves are more free than bound. It takes #number("seaDP") calls with `LawsonDP54()` and #number("seaETD") with `ETDRK43()`. The second wave is a periodic train of the equation of #cite(<Korteweg1895>, supplement: [Eqs. (12) and (20), pp. 428 and 430]),
$ u_t + 6 u u_x + u_(x x x) = 0, $ <kdv>
the cnoidal wave $u = 1\/6 + "cn"^2 (x-t)$. The elliptic function cn, here with the parameter $1\/2$, is periodic like a cosine. The train travels without change of shape, so that all its harmonics are bound. Its phase ratio is #number("ratioTrain"). It takes #number("trainDP") calls with the first method and #number("trainETD") with the second. A mean level lower by $1\/6$ brings this train to rest. The phase ratio is then infinite up to rounding, and `ETDRK43()` needs only #number("steadyETD") calls, as @steady suggests. The Lawson method has to follow two large terms that cancel, and still needs #number("steadyDP").

Weak waves in resonance are the extreme case. The force on each of them turns with it, and acts for a long time. Three such waves are followed by #cite(<Yang2021c>, supplement: [Eqs. (27) and (35)]) with a fixed step $h$ while the coupling tends to zero. Every explicit Lawson method then gives the exact slow exchange. An exponential method with the weights $b_j$ keeps of the force on a wave of frequency $ω$ only the share
$ sum_j b_j (z) e^((c_j-1)z), quad z = -i ω h, $ <resonant-share>
which tends to one when $ω h$ tends to zero. In their sea on 8192 points the fastest waves have $ω = 64$. A Lawson method of order three with $h = 0.01$ gives the logarithm of the spectrum within about one per cent, and they estimate that the exponential method of the same order would need steps a hundred times shorter (pp. 16 and 17).

The phase ratio tells which method has the easier force to follow. Two other things enter the cost. One is the accuracy, because the errors of the two methods fall with different powers of the step. The other is stability. A Lawson method may have to shorten its steps for the sake of waves that carry nothing, as the next section shows.

*Rule.* When the phase ratio is below one, take a Lawson method. Above one the ratio alone does not decide, and @calls-section asks a second question.

== Why does a finer grid cost more on a travelling train? <growth>

The harmonics of the travelling train of @kdv decay so fast that most modes of a fine grid are empty up to rounding. The step chosen for the train should therefore serve on every finer grid. With `LawsonDP54()` the opposite happens. On #number("trainGrids") points the train takes #number("trainDP"), #number("trainMid") and #number("trainFine") calls, about four times more on each grid. The breather behaves as expected and takes the same #number("breatherDP") calls on #number("trainPoints") to #number("breatherFine") points. The reason lies in the growth of small disturbances.

#drawing("growth",width:100%,caption:[Growth of disturbances of a Korteweg–de Vries train, against the angle of the last harmonic. (a) The lines show the rate that @growth-law predicts, the marks the largest rate computed from the matrix of one step on three grids. The dotted line marks the rate $1\/5$, one factor $e$ up to time 5. (b) Calls up to time 5, predicted from this rate and measured at an error of #number("target").]) <fig-growth>

Near a train, in the frame that travels with it, a small disturbance $y$ obeys a linear equation with constant coefficients,
$ y' = -i (Ω + H) y, $ <disturbance>
where the real diagonal matrix $Ω$ contains the frequencies of the free waves and the matrix $H$ their coupling through the train. Let $H$ be Hermitian. The exact solution then keeps the norm of $y$ forever. A Lawson method takes $-i Ω$ for the linear part and $-i H y$ for the remainder. It samples a coupling that turns.

Why should the samples make a disturbance grow? Put $⟨u,w⟩ = sum_k overline(u)_k w_k$ and $‖u‖^2 = ⟨u,u⟩$. For a Hermitian $H$ the force $-i H y$ does no work, $"Re"⟨y,-i H y⟩ = 0$, and this keeps the norm of the exact solution. A Runge–Kutta method finds no work in any of its stages either. But its result combines the forces of several stages, and between two stages each force has turned against the wave. The norm therefore changes a little. For a mode of the step, each squared coupling enters the leading change with a factor that depends on its angle and on the method alone. The next theorem computes it.

#theorem[Let the method have real coefficients with $sum_l a_(j l) = c_j$, $sum_j b_j = 1$ and $sum_j b_j c_j = 1/2$. Fix $h>0$ and $Ω$ with $e^(-i h Ω_(k')) ≠ e^(-i h Ω_k)$ for every $k'≠k$. When $H$ is small, the matrix of one step for @disturbance has exactly one eigenvalue $Λ_k$ near $e^(-i h Ω_k)$, and
$ abs(Λ_k)^2 = 1 + h^2 sum_(k'≠k) abs(H_(k k'))^2 D(h (Ω_k-Ω_(k'))) + O(abs(H)^3), $ <growth-law>
$ D(θ) = sum_(j,l) m_(j l) cos((c_j-c_l) θ), quad m_(j l) = b_j b_l - b_j a_(j l) - b_l a_(l j). $ <growth-function>
] <growth-theorem>

#proof[#step[The balance of the norm] Remove the free motion. The vector $v(s) = e^(i s h Ω) y(t+s h)$ satisfies $v' = -i h K(s) v$, where $K(s)$ has the entries $H_(k k') e^(i s θ_(k k'))$ with $θ_(k k') = h (Ω_k-Ω_(k'))$ and is Hermitian. This angle is again the turn of a wave, here $k$, against the force that acts on it, here from $k'$. One step has the stages $Y_j = v_0 + h sum_l a_(j l) F_l$ with the forces $F_j = -i K(c_j) Y_j$, and the result $v_1 = v_0 + h sum_j b_j F_j$. Hence
$ ‖v_1‖^2 - ‖v_0‖^2 = 2 h sum_j b_j "Re"⟨v_0,F_j⟩ + h^2 sum_(j,l) b_j b_l ⟨F_j,F_l⟩. $
Insert $v_0 = Y_j - h sum_l a_(j l) F_l$ in the first sum. Because $"Re"⟨Y_j,F_j⟩ = 0$, this sum is equal to
$ -2 h^2 sum_(j,l) b_j a_(j l) "Re"⟨F_l,F_j⟩. $
The number $"Re"⟨F_l,F_j⟩$ does not change when $j$ and $l$ change places, so that we may replace $2 b_j a_(j l)$ by $b_j a_(j l) + b_l a_(l j)$. This gives
$ ‖v_1‖^2 - ‖v_0‖^2 = h^2 sum_(j,l) m_(j l) ⟨F_j,F_l⟩. $ <balance-norm>

#step[The eigenvector] The step for $y$ itself has the matrix $e^(-i h Ω) (I + O(abs(H)))$. It depends smoothly on the entries of $H$ near $H=0$, where the equations of the stages can always be solved. For $H=0$ its eigenvalue $e^(-i h Ω_k)$ is simple. For small $H$ there is therefore exactly one eigenvalue $Λ_k$ near it, with an eigenvector $E$ of norm one that differs by $O(abs(H))$ from the unit vector of the wave $k$. Take $v_0 = E$. Then $e^(-i h Ω) v_1 = Λ_k E$, and since $e^(-i h Ω)$ keeps the norm, $‖v_1‖ = abs(Λ_k)$. All stages are equal to $E$ up to $O(abs(H))$. The force $F_j$ thus has the components $-i H_(k' k) e^(i c_j θ_(k' k)) + O(abs(H)^2)$, and @balance-norm becomes
$ abs(Λ_k)^2 - 1 = h^2 sum_(k') abs(H_(k' k))^2 sum_(j,l) m_(j l) e^(i (c_l-c_j) θ_(k' k)) + O(abs(H)^3). $
Because $m_(j l) = m_(l j)$, the inner sum is $D(θ_(k' k)) = D(θ_(k k'))$. Moreover $abs(H_(k' k)) = abs(H_(k k'))$.

#step[The wave itself] The term $k'=k$ contains $D(0) = sum_(j,l) m_(j l) = (sum_j b_j)^2 - 2 sum_j b_j c_j = 0$ and vanishes. What remains is @growth-law.]

The disturbance thus changes at the rate $log abs(Λ_k)\/h = (h/2) sum_(k'≠k) abs(H_(k k'))^2 D(θ_(k k')) + O(abs(H)^3)$. Let the coupling be $H = ε B$ with a fixed matrix $B$. If the sum is positive, the disturbance grows for every sufficiently small $ε>0$. How small depends on the distance between the free multipliers $e^(-i h Ω_k)$. For #name("LawsonRK4") the sum in @growth-function is
$ D(θ) = 1/36 (6 - 8 cos(θ\/2) + 2 cos θ) = (1-cos(θ\/2))^2/9 = 4/9 sin^4 (θ\/4). $ <growth-classical>
To this order the method never damps a disturbance. It feeds one most when the phase turns nearly once in a step, close to the resonance that the theorem leaves out. An explicit method with distinct nodes feeds two weakly coupled waves at some angles. Indeed, in the mean of $D$ over all angles only the terms $j=l$ remain, where $a_(j j) = 0$, and this mean is $sum_j b_j^2 > 0$. When nodes coincide, as the two in the middle of the classical method do, their terms remain together. The mean is then $1\/6$ for this method.

*The train.* @kdv has periodic trains that travel at a speed $V$. Let $κ$ be the wavenumber of one of them and $hat(u)_k$ its Fourier coefficients. In our figures $V=1$, $κ≈#number("trainKappa")$ and $abs(hat(u)_κ)≈#number("trainAmplitude")$. In the frame of the train, the Fourier coefficients $w_k$ of a small disturbance without mean satisfy
$ w'_k = i (k^3+V k) w_k - 6 i k sum_(k') hat(u)_(k-k') w_(k'), $
and by @observer a Lawson method makes the same steps in this frame as at rest. Two simplifications lead to a simple law. First, a high harmonic $k$ is coupled with a negative wavenumber $k'$ by the tiny coefficient $hat(u)_(k+abs(k'))$, which we drop. For the positive wavenumbers put $w_k = sqrt(k) y_k$. This gives @disturbance with $Ω_k = -(k^3+V k)$ and the Hermitian matrix $H_(k k') = 6 sqrt(k k') hat(u)_(k-k')$. Second, the coefficients of the train decay fast, and we keep the two neighbours $k' = k ± κ$ alone, with $abs(H_(k k')) ≈ 6 k abs(hat(u)_κ)$ and with the angles $abs(θ_(k k')) ≈ 3 h κ k^2$. The disturbance then grows like $e^(Γ t)$ with
$ Γ ≈ h/2 dot 2 dot 36 k^2 abs(hat(u)_κ)^2 D(θ_k) = (12 abs(hat(u)_κ)^2)/κ θ_k D(θ_k), quad θ_k = 3 h κ k^2. $ <rate>

This is an estimate and no theorem. It keeps at most two couplings of each harmonic and drops the others, and it has no bound for the remainder that holds uniformly as the grid is refined. The grid enters @rate only through the angle of the last harmonic. We linearise a step of fixed length at the exact train, in the frame that travels with it. A run follows the exact train up to its errors only, but we take the same matrix in every step. In a run of duration $T$ we allow each mode of this matrix to grow by a factor $e$ at most, that is, $Γ ⩽ 1\/T$. The first angle that breaks this rule fixes the step, which is then proportional to $1\/k_"max"^2$. A grid twice as fine should need steps four times shorter. For the numbers of @fig-growth we compute the sum of @growth-law itself, over the neighbours $k ± κ$ that each grid holds, and count six calls in a step. The predictions contain no fitted constant, and exceed the measured costs by #number("trainGap") per cent. In long runs with equal steps the growth itself can be followed, and its rate agrees within one per cent (@doomed). On a wave packet of @nls the couplings are the Fourier coefficients of $2 abs(ψ)^2$ and $ψ^2$. They do not grow with $k$, in agreement with the constant cost of the breather.

An exponential method treats the coupling in another way, which @growth-theorem does not cover. We computed its growth rates from the matrix of a step, on #number("growthGrids") points and at #number("growthAngles") angles up to $θ=#number("growthLimit")$. Those of #name("ETDRK4") stay below #number("etdGrowth"), while those of `LawsonDP54()` reach about #number("dpGrowth"). At a rate below #number("etdGrowth") a mode grows by less than a factor $e$ up to time #number("trainTime"), and the cost of `ETDRK43()` is indeed the same on the three grids. Over thousands of periods even this rate matters (@slow-growth).

*Earlier work.* We have not found the growth law of @growth-theorem in the works that we consulted. Its ingredients are known. The balance of the norm in @balance-norm is a special case of an identity in the theory of energy stability #source(<Ranocha2020b>, supplement: [Eq. (7) of the preprint arXiv:1909.13215]). The same paper proves that no explicit method in which one stage alone uses some node of the quadrature keeps the energy from growing for every operator that varies in time (Theorem 3.2). For a rotation of the plane with a small angular velocity $λ(t)$ the proof of its Theorem 3.10, which repeats one of Burrage and Butcher, as the authors say, gives the change of the squared norm in one step, $h^2 sum_(j l) m_(j l) λ(c_j h) λ(c_l h) abs(u_0)^2$ to leading order. This is the nearest relative of @growth-law that we know. In the frame that turns with the free waves the couplings vary in time as well, with the complex factors $e^(i c_j θ)$ at the stages, and these produce the cosines of $D(θ)$. Together with the signs of the weights the numbers $m_(j l)$ decide whether an implicit method is algebraically stable, as Burrage and Butcher and Crouzeix found in 1979 #source(<Hairer1996>, supplement: [p. 182]). When they all vanish, a method conserves every quadratic invariant, a theorem of Cooper from 1987 #source(<Hairer2002>, supplement: [Theorem 2.2, p. 101]). The corresponding Lawson method then keeps the norm of a wave whenever the equation and its free motion do #source(<Celledoni2008>, supplement: [Proposition 3.1 of the preprint Numerics 3/2006, Trondheim]), for instance that of a Schrödinger wave in a potential #source(<Besse2017>, supplement: [Theorem 10 of the preprint arXiv:1507.00550]). The theorem evaluates the balance for each eigenvector to leading order.

At the angles excluded in the theorem two waves return in phase after each step. Around a uniform wave, #cite(<Weideman1986>, supplement: [p. 497]) found the instabilities that result for the split-step method, #cite(<Lakoba2013>, supplement: [p. 3262]) for a uniform wave that moves, and #cite(<Yang2010>, supplement: [pp. 355--356]) for the method #name("LawsonRK4"). For Lawson methods of two stages, #cite(<Cano2016>, supplement: [Theorem 3.2]) give the sidebands that grow for small steps. A warning that the integrating factor loses its advantage on a travelling wave stands in #cite(<Boyd2001>, supplement: [p. 269]). On solitons of @kdv #cite(<Whalen2015>, supplement: [p. 588]) saw the power of the high modes grow with a Lawson pair of order four, and not with an exponential pair of the same order.

*Rule.* With a method of Lawson, do not refine the grid of such a wave beyond its need. @calls-section says when to use one at all.

== Can the error estimate be deceived? <estimate>

A run with a tolerance computes each step by a main formula and by a companion, and takes their difference for the error (@tolerance). An error common to both escapes it. The price of a step lies in the values of the force, so that both formulas should use the same ones. The four values of #name("ETDRK4") do not suffice. For $L=0$ its stages are those of the classical method, and a companion of order three has to satisfy four conditions there. They leave the classical weights as the only choice, and the difference is zero. This explains why #cite(<Hochbruck2009>, supplement:[p. 798]) find no such control for the method of Krogstad. A fifth value of the force lifts the obstacle. Where in the step should it be taken?

*At the end, for nothing.* The result $u_1$ can serve as a fifth stage. Its force $N_5 = N(u_1,t+h)$ is also the first force of the next step, so that the estimate costs no call. This is the choice of #cite(<Whalen2015>, supplement:[p. 584]) for the method of Krogstad, and of #cite(<Ding2017a>, supplement:[p. 8]) for that of Cox and Matthews as well. In the companion $N_5$ takes the place of $N_4$, and the estimate is $h (4 φ_3 - φ_2) (N_4 - N_5)$, with both functions at $h L$. The method #name("DingKang43") works in this way and saves one call in five on the pairs below, once a run with a tolerance is under way. But both forces belong to the same time, and they can agree although the step is wrong. A force that depends on time alone is the plainest case. In the first trial of a run with a tolerance the library therefore compares $N(u_0,t)$ with $N(u_0,t+h)$, at the price of one call, and refuses this pair when they differ.

#proposition[Let $L$ be diagonal. (a) If $N$ depends only on time and on components of the state on which no force acts, this estimate is zero. (b) For $u' = -i ω u + μ u$ with a damping rate $μ<0$, the term $μ u$ in the remainder and a fixed real $ω h$, the estimate is $O((h μ)^2)$. When $ω h = 4 π$, the result $u_1$ misses the change $h μ u_0$ of the wave, which is of first order.
] <blind-end>

#proof[(a) In a component without force every $N_j$ is zero. By the formulas of the method $U_4$ and $u_1$ both hold its free motion $e^(h L) u_0$. They belong to the same time $t+h$ as well. The force depends on nothing else, and $N_4 = N_5$. (b) Every stage at the fraction $c$ of the step is $e^(-i ω c h) u_0 + O(h μ)$, and so are $U_4$ and $u_1$ with $c=1$. Therefore $N_4 - N_5 = μ (U_4 - u_1) = μ O(h μ)$. When $ω h = 4 π$, the exponential is one for $c = 0$, $1\/2$ and $1$. All forces are then $μ u_0 + O(h μ^2)$, and @parabola gives $u_1 = u_0 + h φ_1 (-4 π i) μ u_0 + O((h μ)^2)$. Here $φ_1 (-4 π i) = 0$ by @phi-lemma, while the exact solution changes by $h μ u_0$ to first order.]

The first case is more than a force imposed from outside. In a weak wave the first harmonic moves almost freely and drives the second. Two modes of @kdv show the limit, $a' = i a$ and $b' = 8 i b - 6 i a^2$. From $a = b = 1$ they move like $a = e^(i t)$ and $b = e^(2 i t)$. With the tolerance $10^(-9)$ the method `DingKang43()` reaches the time five in #number("drivenSteps") steps, repeats none and ends with a relative error of #number("drivenEnd") per cent. The error of the default is #number("drivenInside"). The second case can hide in any wave with a weak damping. We follow a wave with $ω = 200$ and $μ = -0.01$ to time 20 with the tolerance #number("localTolerance"). The final error of `DingKang43()` is #number("blindEnd") per cent, the whole of the damping. That of the default is #number("blindInside") per cent.

The danger is known as a question of order. A pair, also from Ding and Kang, that lengthens its step without bound is shown by #cite(<Zoto2023>, supplement:[p. 14]), because on their problem the companion has the order of the method. They call a pair robust when its companion never gains this order, trivial forces apart (p. 10), and construct such pairs. The waves above show the danger at a finite step as well, where the order says nothing.

*Inside the step, for one more call.* The pairs #name("ETDRK43") and #name("Krogstad43") take the fifth force at a fraction $c_5 < 1$ of the step, from the stage
$ U_5 = e^(c_5 h L) u_0 + h φ_1(c_5 h L) (N_2 - (1-c_5) N_1). $ <fifth>
In their companion result $u_1^star$ the parabola $P^star$ through $N_1$, $N_2$ and $N_5$ at $0$, $1/2$ and $c_5$ replaces $P$ in @parabola. For a force of time alone the two parabolas now differ, unless its value at $c_5$ happens to lie on $P$. Which node $c_5$ in $(1/2,1)$ should one take? Accuracy gives a first answer.

#proposition[Let $1/2 < c_5 < 1$ in @fifth, let $N$ be smooth and $L$ fixed. The error of the companion in one step is $O(h^4)$ for every such equation if and only if $4 c_5^2 - 2 c_5 - 1 = 0$, that is, $c_5 = (1+sqrt(5))\/4$, half the golden ratio.
] <golden>

#proof[Write $c$ for $c_5$, let $g(s)$ be the exact force $N$ along the solution, $dot(g)$ its derivative in time at the start, so that $g(s) - g(0) = s h dot(g) + O(h^2)$, and $J$ the derivative of $N$ with respect to $u$ there. The parabola through $g(0)$, $g(1/2)$ and $g(c)$ differs from $g$ by $O(h^3)$, which changes the result by $O(h^4)$. The other errors come from the stages. The stage $U_2$ takes the force constant, so that
$ U_2 - u(t+h/2) = -h integral_0^(1\/2) e^((1\/2-s) h L) (g(s)-g(0)) dif s = -h^2/8 dot(g) + O(h^3). $
In the same way, $N_2 - (1-c) N_1 = c N_1 + (N_2-N_1)$ and $N_2 - N_1 = h dot(g)\/2 + O(h^2)$ give
$ U_5 - u(t+c h) = h/2 h dot(g) - h integral_0^c s h dot(g) dif s + O(h^3) = (1-c^2)/2 h^2 dot(g) + O(h^3). $
Let $b_2^star$ and $b_5^star$ be the weights of $N_2$ and $N_5$ for $h L = 0$. They integrate $s$ and $s^2$ exactly, $b_2^star\/2 + b_5^star c = 1/2$ and $b_2^star\/4 + b_5^star c^2 = 1/3$, so that $b_5^star = 1\/(12 c (c-1/2))$ and $b_2^star = 1 - 2 c b_5^star$. The error of the step is therefore
$ h^3 J dot(g) ((1-c^2)/2 b_5^star - 1/8 b_2^star) + O(h^4). $
The bracket vanishes if and only if $b_5^star (4 - 4 c^2 + 2 c) = 1$, that is, $4 - 4 c^2 + 2 c = 12 c^2 - 6 c$, or $4 c^2 - 2 c - 1 = 0$. Its positive root is $(1+sqrt(5))\/4$. For any other node an equation with $J dot(g) ≠ 0$ has an error of order $h^3$.]

The second answer concerns waves that hide. A force that turns with its wave is an ordinary thing. The resonant forces of a sea do it, and so does the weak damping $μ u$ of @blind-end. Suppose that the wave makes one or more whole turns from each stage to the next. The force then looks constant to all of them. The effect of a constant force on such a wave vanishes over the step, so that both results miss a force which in truth changes the wave, for the damping by $h μ u_0$ to first order. With the simplest choice $c_5 = 3\/4$, the middle of the second half, this happens to a wave that turns four times in a step (@fig-estimate).

#drawing("estimate",width:85%,caption:[Share of the error of one step that the estimate sees, in the limit of weak damping, against the number of turns of the wave. High is good. With the node $3\/4$ the share is often larger, but vanishes at four, eight and twelve turns. With half the golden ratio it never vanishes. In the shaded region an adaptive run looks for the trace of a turning force, as the end of this section describes.]) <fig-estimate>

#theorem[Let $u' = -i ω u + μ u$ with $μ u$ in the remainder and $ω h ≠ 0$ real. Put $z = -i ω h$, let $cal(E)$ be the parabola through the values $e^(z s)$ at $s = 0, 1/2, 1$, and let $c_5$ be the node of @golden. For fixed $z$, one step of either pair gives
$ u_1^star - u_1 = 4 h μ u_0 (e^(c_5 z) - cal(E)(c_5)) χ(z) + O((h μ)^2), quad χ = 2 φ_3 - 1/2 φ_2. $ <difference>
For real $ω h ≠ 0$ the factors $e^(c_5 z) - cal(E)(c_5)$ and $χ(z)$ never vanish.
] <hidden>

#proof[Write $c$ for $c_5$ again, and let $G = 2 c$ be the golden ratio. From $G^2 = G+1$ follow $1\/G + 1\/G^2 = 1$ and $2\/G^2 + 1\/G^3 = 1$.

#step[The difference] The stages are $U_j = e^(c_j z) u_0 + O(h μ)$, so the forces are $μ u_0 e^(c_j z)$ to first order. The parabola $P^star-P$ of these values vanishes at $0$ and $1/2$ and equals $μ u_0 (e^(c z) - cal(E)(c))$ at $c$. By @golden #box[$c (c-1/2) = 1/4$], so it is $4 μ u_0 (e^(c z) - cal(E)(c)) (s^2 - s\/2)$. By @phi, $integral_0^1 e^((1-s)z) (s^2-s\/2) dif s = 2 φ_3(z) - φ_2(z)\/2$.

#step[The factor $χ$] By @phi-lemma, $z^3 χ(z) = (2 - z\/2) e^z - 2 - 3 z\/2 - z^2\/2$. A zero would require equal moduli of $(2 + i ω h\/2) e^(-i ω h)$ and $2 - 3 i ω h\/2 - (ω h)^2\/2$. Their squares are $4 + (ω h)^2\/4$ and $(2-(ω h)^2\/2)^2 + 9 (ω h)^2\/4 = 4 + (ω h)^2\/4 + (ω h)^4\/4$, which differ.

#step[The first factor] The three basis parabolas of the nodes $0$, $1/2$ and $1$ take the values $(1-c)(1-2c) = 1\/2 - 1\/G$, $4 c (1-c) = 1\/G$ and $c(2c-1) = 1\/2$ at $c$. With $X = cos(ω h\/2)$,
$ e^(-z\/2) cal(E)(c) = (1/2 - 1/G) e^(-z\/2) + 1/G + 1/2 e^(z\/2) = 1/G + X/G^2 - i/G sin(ω h\/2), $
$ abs(cal(E)(c))^2 = 1/G^2 ((1+X/G)^2 + 1 - X^2) = 1/G^2 (2 + (2 X - X^2)/G) = 1 - (1-X)^2/G^3. $
If $e^(c z) = cal(E)(c)$, this modulus is one, hence $X = 1$ and $ω h = 4 π r$ with an integer $r≠0$. Then $cal(E)=1$ identically, and $e^(c z) = 1$ requires that $2 r c = r G$ is an integer, which is impossible because $G$ is irrational.]

Whatever the fixed angle $ω h ≠ 0$, the difference thus contains the damping to first order, and no weakly damped wave hides completely. Where a wave makes $2 r$ whole turns in a step, the result contains nothing of the damping to first order, but the difference shows more than $1\/(4 r^2)$ of what was missed (@share). Fast waves still hide well. The next statement shows that this is the fate of a whole class of methods.

#proposition[Let a method take finitely many forces $N_j$ at real fractions $c_j$ of the step, with weights that are finite sums $sum_m β_(j m) φ_m (z)$, $m⩾1$, with constant numbers $β_(j m)$. Of a force $f_0 e^(z s)$, $f_0≠0$, that turns with the wave, $z = -i ω h$ with real $ω h ≠ 0$, it sees at most the share $(2\/abs(ω h)) sum_(j,m) abs(β_(j m))\/#box[$(m-1)!$]$.
] <fade>

#proof[The exact contribution $h integral_0^1 e^((1-s)z) f_0 e^(z s) dif s = h f_0 e^z$ has the modulus $h abs(f_0)$. The method adds $h sum_j sum_m β_(j m) φ_m (z) f_0 e^(c_j z)$, where $abs(e^(c_j z)) = 1$ and $abs(φ_m (z)) ⩽ 2\/(#box[$(m-1)!$] abs(z))$ by @phi-lemma.]

When the wave turns fast, both results of a pair miss most of such a force, and their difference fades with it. The five values of the force know more. A slow force places $N_5$ close to the parabola $P$ through $N_1$, $(N_2+N_3)\/2$ and $N_4$. If the stages sample a force that is the sum of a parabola in time and of a turning part $f_0 e^(z s)$, then
$ f_0 = (N_5 - P(c_5))/(e^(c_5 z) - cal(E)(c_5)) $ <trace>
in the notation of @hidden, where the denominator never vanishes. The turning part contributes $h f_0 e^z$ to the step, and for a fast wave little of it reaches the result.

The pairs compute this number in selected steps of an adaptive run, for the waves that turn more than once in a step. When a credible estimate exceeds twenty tolerances, #name("evolve!") warns once (@warning). The search is a help and no proof. A force that also turns against the wave can blur its trace or imitate one, and equal steps give no warning at all.

*Earlier work.* An estimate that vanishes is an old danger. The pair of Fehlberg of orders 7 and 8 estimates zero for every pure integral $u'=f(t)$, and Verner constructed the first pairs of high order without this fault #source(<Hairer1993a>, supplement: [p. 180]). For the method of Hochbruck and Ostermann a companion can use the values in the middle of the step #source(<Ding2017a>, supplement: [Table 6]). For the methods of Cox and Matthews and of Krogstad we have not found the additional stage of @fifth, nor @golden and @hidden, in the works that we consulted.

*Rule.* Write a linear damping into the linear part. For another force that turns with its wave, as in a random sea, use `LawsonDP54()`, for which this is the easy case (@lawson-error).

== What can the past teach? <past>

A Lawson method pays for a slow force, which it sees turning. If the force were known in advance, its effect could be integrated exactly and taken out. Let the polynomial $P(s) = sum_(m=0)^q P_m s^m\/m!$ predict the force in the coming step, and let
$ Π(s) = h integral_0^s e^((s-ξ) h L) P(ξ) dif ξ = h sum_(m=0)^q s^(m+1) φ_(m+1)(s h L) P_m $ <foretold>
be its effect. The last equality follows from @phi when $ξ$ is replaced by $s ξ$. The method now travels with $v(s) = e^(-s h L) (u(t+s h) - Π(s))$.

#proposition[(a) The new variable satisfies $v' = h e^(-s h L) (N(u(t+s h),t+s h) - P(s))$. Let $N$ be smooth, let $L$ and the degree $q$ be fixed, and let $P_m = O(h^m)$ for each $m$. A classical method of order $p$ then makes an error $O(h^(p+1))$ in one step. (b) For $u' = λ u + f(t)$ with $"Re" λ ⩽ 0$, let $abs(f(t+s h) - P(s)) ⩽ ε$ on the step, and let the nodes lie in $[0,1]$. One step from the exact value has an error of at most $h (1+sum_j abs(b_j)) ε$, whatever the rate $λ$.
] <past-error>

#proof[(a) By @foretold, $Π' = h L Π + h P$. Hence $v' = e^(-s h L) (-h L (u-Π) + h L u + h N - h L Π - h P) = h e^(-s h L) (N-P)$. In the time $τ = s h$ since the start of the step this equation reads
$ (dif v)/(dif τ) = e^(-τ L) (N(e^(τ L) v + sum_(m=0)^q τ^(m+1) φ_(m+1)(τ L) P_m/h^m, t+τ) - sum_(m=0)^q P_m/h^m τ^m/m!). $
The numbers $P_m\/h^m$ are bounded. The derivatives of the right side are thus bounded independently of $h$, and one step of a method of order $p$ has an error $O(h^(p+1))$. (b) The step gives $v_1 = u_0 + h sum_j b_j e^(-c_j h λ) (f(t+c_j h)-P(c_j))$, and $u_1 = e^(h λ) v_1 + Π(1)$. The exact solution is $e^(h λ) u_0 + Π(1) + h integral_0^1 e^((1-s) h λ) (f(t+s h)-P(s)) dif s$ by @step and @foretold. In the difference all exponentials have modulus at most one, which leaves at most $h sum_j abs(b_j) ε + h ε$.]

This is the modified integrating factor of #cite(<Eichwald2013>, supplement: [pp. 61--65]), who takes $P$ from the derivatives of the force at the start of the step, estimated from the step before, and the generalized one of #cite(<Krogstad2005>, supplement: [p. 81]), who takes it from the past. In both, $P_m$ estimates $h^m$ times the derivative of order $m$ of the force, and $P_m\/h^m$ stays bounded along a smooth solution. They are the methods #name("ModifiedLawson") and #name("GeneralizedLawson"). They serve bound waves with the ease of an exponential method. For a free wave, whose force turns, the polynomial predicts badly, and its integral can even feed the wave. Three tests decide this for each wave in each step, and a wave that fails takes no polynomial (@limit). On a sea of free waves no wave uses the past, and the generalized method costs as much as the plain one.

*Rule.* The method `GeneralizedLawson(LawsonDP54(), 1)` serves a problem in which some waves are free and others bound. The number 1 is the degree $q$. Where the force changes slowly, the degree 2 can save more. @calls-section says when to try this method.

== Which exact properties survive? <exact-properties>

*A rotation.* The uniform wave of @nls turns as a whole, and this rotation too can be removed. The product $⟨u,w⟩$ is that of @growth.

#proposition[For real $α$, @equation does not change when $L$ becomes $L + i α$ and $N$ becomes $N - i α u$. For $u≠0$ the remainder is smallest, $abs(N - i α u)^2 = abs(N)^2 - α^2 abs(u)^2$, for $α = "Im"⟨u,N⟩\/⟨u,u⟩$.
] <rotation>

#proof[The two changes cancel. Expand $abs(N - i α u)^2 = abs(N)^2 + α^2 abs(u)^2 - 2 "Re"⟨i α u,N⟩$, where $⟨i α u,N⟩ = -i α ⟨u,N⟩$ has the real part $α "Im"⟨u,N⟩$. The quadratic $abs(N)^2 - 2 α "Im"⟨u,N⟩ + α^2 abs(u)^2$ is least for the given $α$, with the given value.]

This is the choice of #cite(<Lovisetto2022>, supplement: [p. 331]) for a Schrödinger equation with a potential, made in each step by #name("OptimizedLawson"). For the uniform wave the remainder vanishes: every step is exact.

*An energy.* Few methods conserve the energy $cal(H)$ of a wave. A small change of the step restores it.

#proposition[Let $u' = F(u)$, with a smooth $F$, conserve a smooth function $cal(H)$. Let $u_1$ be the result of one step from $u_0$ with a method of order $p⩾2$, and let the second derivative $cal(H)''(u_0)(F,F)$ be different from zero. For small $h>0$ there is exactly one $γ$ between $3\/4$ and $5\/4$ with $cal(H)(u_0+γ(u_1-u_0)) = cal(H)(u_0)$. It satisfies $γ = 1 + O(h^(p-1))$, and $u_0 + γ (u_1-u_0)$ is the solution at time $t + γ h$ up to $O(h^(p+1))$.
] <relaxed>

#proof[Put $w = u_1-u_0 = h F + O(h^2)$ and $ρ(γ) = cal(H)(u_0+γ w) - cal(H)(u_0)$. By Taylor's formula
$ ρ'(γ) = cal(H)'(u_0+γ w) w = cal(H)'(u_0) w + γ cal(H)''(u_0)(w,w) + O(h^3). $
The exact solution keeps $cal(H)$, so $ρ(1) = O(h^(p+1))$, which is $O(h^3)$. Also $ρ(1) = cal(H)'(u_0) w + cal(H)''(u_0)(w,w)\/2 + O(h^3)$. This gives $cal(H)'(u_0) w = -cal(H)''(u_0)(w,w)\/2 + O(h^3)$, and therefore
$ ρ'(γ) = (γ-1/2) h^2 cal(H)''(u_0)(F,F) + O(h^3). $
For $3\/4 ⩽ γ ⩽ 5\/4$ and small $h$ this derivative keeps one sign, and its modulus is at least a fixed multiple of $h^2$. Since $ρ(1) = O(h^(p+1))$, there is exactly one root in the interval, at a distance $O(h^(p-1))$ from $1$. Finally $u_0 + γ w = u_1 + (γ-1) w$, while $u(t+γ h) = u(t+h) + (γ-1) h F(u_0) + O(h^(p+1))$, because $(γ-1) h^2 = O(h^(p+1))$. The difference is $u_1 - u(t+h) + (γ-1)(w-h F) + O(h^(p+1)) = O(h^(p+1))$.]

This is the relaxation of #cite(<Ketcheson2019>, supplement: [p. 2853]) for quadratic energies and of #cite(<Ranocha2020>, supplement: [pp. A614 and A615]) for convex ones, who trace the idea to Dekker and Verwer. A theorem for every method of order $p ⩾ 2$ and every smooth function, under a condition of the same kind, stands in #cite(<Ranocha2020a>, supplement: [Theorem 2.14, p. 884]). The method #name("Relaxation") applies it to the one-step methods of this library, for waves without damping or noise. On a steady wave $F$ vanishes, and relaxation has nothing to offer.

*A random force.* Let $W$ be a complex Brownian motion whose real and imaginary parts are independent and equally strong, scaled so that the mean square of $W(t)$ is $t$.

#proposition[Let $u(0)$ be independent of $W$, with a finite mean square. Between two steps the solution of $dif u = λ u dif t + σ dif W$, $σ≠0$, satisfies $u(t+h) = e^(h λ) u(t) + Z$, where $Z$ is independent of the past, complex Gaussian with uniform phase, zero mean and mean square $abs(σ)^2 h φ_1(2 h "Re" λ)$. If $"Re" λ < 0$, a computation with these increments tends to the exact mean square $abs(σ)^2\/(2 abs("Re" λ))$ of $u$ for steps of any fixed length.
] <random>

#proof[As in @identity, $u(t+h) = e^(h λ) u(t) + integral_t^(t+h) e^((t+h-τ) λ) σ dif W(τ)$. The integral of a deterministic function against $W$ is Gaussian with the stated symmetry, and its mean square is $abs(σ)^2 integral_0^h e^(2 (h-τ) "Re" λ) dif τ = abs(σ)^2 h φ_1(2 h "Re" λ)$. For the last claim, one step multiplies the mean square of $u$ by $e^(2 h "Re" λ)$ and adds $abs(σ)^2 h φ_1(2 h "Re" λ) = (1 - e^(2 h "Re" λ)) abs(σ)^2\/(2 abs("Re" λ))$. The distance of the mean square from $abs(σ)^2\/(2 abs("Re" λ))$ is thus multiplied by $e^(2 h "Re" λ) < 1$ in each step.]

This exact transition is classical for one real mode #source(<Gardiner2004>, supplement: [pp. 106 and 107]) and serves the modes of a damped field in #cite(<Jentzen2009>, supplement: [p. 653]). When $N≠0$, a step can receive its increment before the motion, after it, or in two parts. This choice decides the accuracy of every mean value. Count a complex state as a real vector of twice the length, let $L^*$ be the transpose of the matrix $L$, and let $σ σ^*$ be the covariance that the noise adds per unit time. The motion $Φ$ of a step is computed from explicit stages,
$ U_j = e^(c_j h L) u + h sum_(l<j) a_(j l)(h L) N(U_l), quad Φ(u) = e^(h L) u + h sum_j b_j (h L) N(U_j), $ <motion>
where $a_(j l)$ and $b_j$ are smooth functions of a matrix. The methods of @lawson and those that end with @parabola have this form.

#proposition[Let $N(u)$ be smooth with bounded derivatives of every order, and let the method of @motion have order two or more. In each step let an independent Gaussian increment of zero mean and covariance $C_1$ come before the motion $Φ$, and another of covariance $C_2$ after it. Suppose that
$ e^(h L) C_1 e^(h L^*) + C_2 = integral_0^h e^(τ L) σ σ^* e^(τ L^*) dif τ, quad C_1 = h/2 σ σ^* + O(h^2). $ <halves>
Let the start be independent of all increments and have finite moments of every order, as a given start has. If $g$ is smooth and its derivatives grow at most like powers of $abs(u)$, the mean value of $g(u)$ at a fixed time is computed with an error $O(h^2)$. If the whole increment comes after the motion, with $C_1=0$, the error is in general of order $h$.
] <kicks>

#proof[#step[The remainders] In this proof $O(h^m)$ stands for a term of modulus at most $C h^m (1+abs(u)^r)$ for $0<h⩽1$, with numbers $C$ and $r$ that do not depend on $u$ and $h$. The remainders of all expansions below are of this kind. Indeed, $N$ grows at most linearly, because its first derivative is bounded. By @motion the derivatives of a stage with respect to $h$ and $u$ are sums of products of bounded factors, of values and bounded derivatives of $N$, and of derivatives of earlier stages. By induction on $j$ they grow at most like powers of $abs(u)$, and so do those of $Φ$. The derivatives of the exact motion have the same property by @equation, and those of $g$ by assumption. Taylor's formula in $h$ then bounds the remainders. A Gaussian increment of covariance $O(h)$ keeps the form of such a bound in the mean.

#step[One step] For a smooth function $g$ put $cal(L) g = g'(u) L u$, $cal(N) g = g'(u) N(u)$ and $cal(S) g = "tr"(σ σ^* g''(u))/2$. By Itô's formula, the chain rule for functions of a random motion, the exact solution from the state $u$ has after a time $h$ the mean value
$ g + h (cal(L)+cal(N)+cal(S)) g + h^2/2 (cal(L)+cal(N)+cal(S))^2 g + O(h^3). $
The computed motion alone turns $g$ into $g + h (cal(L)+cal(N)) g + (h^2\/2)(cal(L)+cal(N))^2 g + O(h^3)$. An increment of covariance $C_1$ turns it, in the mean, into $g + cal(S)_1 g + cal(S)_1^2 g\/2 + O(h^3)$ with $cal(S)_1 g = "tr"(C_1 g'')/2$, by Taylor's formula and the moments of a Gaussian vector. The same holds for $C_2$. One step of the computation thus gives the mean value
$ (1 + cal(S)_1 + 1/2 cal(S)_1^2) (1 + h (cal(L)+cal(N)) + h^2/2 (cal(L)+cal(N))^2) (1 + cal(S)_2 + 1/2 cal(S)_2^2) g + O(h^3). $
For $N=0$ the exact and the computed state are both $e^(h L) u$ plus a Gaussian vector, whose covariances agree by the first condition. The terms without $cal(N)$ are therefore the same. The terms with $cal(N)$ are
$ h cal(N) + h^2/2 (cal(L) cal(N) + cal(N) cal(L) + cal(N)^2) + h^2/2 (cal(S) cal(N) + cal(N) cal(S)) $
in the exact mean value. In the computed one the last bracket is replaced by $h (cal(S)_1 cal(N) + cal(N) cal(S)_2)$. The conditions give $cal(S)_1 = h cal(S)\/2 + O(h^2)$ and $cal(S)_2 = h cal(S)\/2 + O(h^2)$, and the two mean values agree up to $O(h^3)$. With $C_1=0$ one has $cal(S)_1=0$ and $cal(S)_2 = h cal(S) + O(h^2)$. The difference is then $h^2 (cal(N) cal(S) - cal(S) cal(N)) g\/2$ to leading order.

#step[All steps] Let $g_j$ be the exact mean value of $g$ after the time that remains when $j$ steps are done, as a function of the state. The error at time $T$ is the sum over the $T\/h$ steps of the mean, over the computed states, of the error that one step makes for $g_j$. The derivatives of the $g_j$ grow at most like powers of $abs(u)$, uniformly up to time $T$ #source(<Talay1990>, supplement: [Lemma 2, p. 486]). It remains to bound the moments of the computed states. By @motion $Φ(u) = u + h Ψ(u)$ with $abs(Ψ(u)) ⩽ C (1+abs(u))$, because $(e^(h L)-I)\/h$ is bounded and $N$ grows at most linearly. The two increments have zero means and covariances $O(h)$. One step therefore multiplies the mean of $(1+abs(u)^2)^r$ by at most $1+C_r h$, and $T\/h$ steps multiply it by at most $e^(C_r T)$, for every $r$. At the start it is finite by assumption. The sum of $T\/h$ errors $O(h^3)$ is thus $O(h^2)$, and that of $T\/h$ errors $O(h^2)$ is $O(h)$.

#step[Order one is reached] Let $C_1=0$ and take a real mode with $L=0$, $N=-u$, $u(0)=0$, $g=u^2$ and the motion $Φ(u) = r u$, $r = 1-h+h^2\/2$, of order two. The mean square after $n=T\/h$ steps is a geometric sum,
$ h σ^2 sum_(j=0)^(n-1) r^(2 j) = h σ^2 (1-r^(2 n))/(1-r^2) = σ^2/2 (1-e^(-2 T)) (1+h) + O(h^2), $
because $1-r^2 = 2 h (1-h) + O(h^3)$ and $r^n = e^(-T) + O(h^2)$. The exact mean square is $σ^2 (1-e^(-2 T))\/2$, and the error is of order $h$.]

The forcing #name("WhiteNoise") works in this way, without any further call to $N$. For one mode its two increments have the mean square $abs(σ)^2 tanh(h "Re" λ)\/(2 "Re" λ)$, which is $abs(σ)^2 h\/2$ when $"Re" λ = 0$. For the mean values of long runs symmetric splittings are known to gain an order in this way #source(<Leimkuhler2015>, supplement: [p. 17 of the preprint arXiv:1405.4839, after Leimkuhler, Matthews and Stoltz]).

The proposition concerns a fixed time and a force with bounded derivatives. For a cubic force and long times we rely on a measurement. For $dif u = -(u+u^3) dif t + dif W$ the equilibrium density is proportional to $e^(-u^2-u^4\/2)$. We start from it and compute the density after 12 time units on a fine grid of states. Halving the step divides the error of the mean square by four with two increments, and by two with one (@fig-noise).
