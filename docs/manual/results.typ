// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= What the measurements show <results>

The theory of @split and @methods explains, and measurements decide. This chapter holds the results on which the advice of @choice rests, with the way each of them was measured, so that you can repeat it. @findings gathers them, together with those of the other chapters. Then we test the orders of the methods and compare the final error with the tolerance. We ask what a method charges for, why the library leads with its default, and what grows in very long runs. Two sections define the forty waves behind the rules, and the last one counts the memory of a run.

#figure(kind:table,placement:none,{
  set text(size:9pt)
  set par(justify:false)
  table(columns:(0.8fr,1.5fr,auto),align:left,inset:(x:4pt,y:4.5pt),
    table.header(strong[Question],strong[Answer],strong[Place]),
    [Do the methods have their orders?],[Eleven methods show orders two to nine on smooth problems.],[@fig-orders],
    [Does strong damping cost accuracy?],[Between two fixed ends the slopes are #number("wallCM") for `ETDRK4()`, #number("wallKrogstad") for `Krogstad4()` and #number("wallLawson") for `LawsonRK4()`. On a smooth periodic wave all three are close to four.],[@fig-damped],
    [What does a tolerance give?],[In @faith the final error was #number("faithRange") times the tolerance, for two methods. With the default the quotient varies by less than a factor of #number("faithVary") on every wave measured.],[@faith],
    [Which family is cheaper?],[For $R<1$ a Lawson method, in all our tests by factors between about #number("ratioLowLeast") and #number("ratioLowMost"). With $R⩾1$ the kind of equation, the accuracy and the grid decide.],[@fig-ratio, @others],
    [What does a finer grid cost?],[On the disturbed train the default needs the same number of calls on every grid. With `LawsonDP54()` twice the points cost about four times the calls.],[@fig-pays],
    [Which method is safest?],[For the error #number("target") on sixteen waves the default needs at most about #number("etdRisk") times the calls of the cheapest method. A Lawson method can need thousands of times as many.],[@scores, @waves],
    [How long can a run last?],[With the default a travelling train keeps its shape over #number("weeksPeriods") periods, and nearly all of its error is a shift in space.],[@long],
    [Does the estimate see a weak damping?],[In this test the default ends with #number("blindInside") per cent of error. The pair `DingKang43()` can miss the whole damping.],[@blind-end, @fig-estimate],
    [Can a run keep an energy?],[Relaxation of `LawsonRK4()` lowers the largest change for a pendulum from #number("drift") to #number("relaxed").],[@fig-energy],
    [What does noise cost?],[In the test of @weak the error of a mean falls like $h^2$ with two increments, and like $h$ with one.],[@weak],
  )
},caption:[The results of this book in one table.]) <findings>

== Does the error fall at the promised rate? <accuracy>

A method of order $p$ makes a prediction. Once the steps are short, halving the step divides the error by $2^p$. We test this for eleven methods on problems with a known solution, in 256 bits of precision, so that rounding does not hide the errors of the most accurate ones.

#drawing("orders",placement:bottom,width:100%,caption:[Absolute error at time two for $u'=-u+e^(t\/3)$ with the generalized method, named "Generalized (1)", and for $u'=3i u + u^2 cos t$ with the other ten, both from $u(0)=1$. The numbers in the legend are $log_2(E(2h)\/E(h))$ at the shortest step, where $E(h)$ is the error at the end.]) <fig-orders>

Ten methods solve $u'=3i u+u^2 cos t$ from $u(0)=1$. The inverse $w=1\/u$ satisfies the linear equation $w'=-3i w-cos t$, so that
$ w(t) = (1-3i\/8) e^(-3i t) + (3i cos t + sin t)/8. $
The method `GeneralizedLawson(LawsonDP54(), 1)` needs a problem of its own. It uses the past of a slow force only (@limit), and for a turning force it mostly acts like plain #name("LawsonDP54"). It solves $u'=-u+e^(t\/3)$ from $u(0)=1$, where the force is slow. The solution is $u(t) = (3 e^(t\/3) + e^(-t))\/4$.

Every slope in @fig-orders is close to the promised order, from two for #name("ETDHeun21") to nine for `LawsonVerner(9)`. The default has order four, #name("ETDRK54") achieves order five alongside #name("LawsonDP54"), and the generalized method keeps the order five of #name("LawsonDP54"). These slopes belong to a smooth problem and short steps. A run often works outside this range, with steps longer than the period of some waves or with strong damping, and its errors then fall more slowly (@stiff).

== How close does the error come to the tolerance? <tolerance-and-error>

A tolerance limits the estimated error of one step. What becomes of this error by the end of the run depends on the wave. @faith divides the final error by the tolerance on the sixteen waves of @waves.

#figure(kind:table,numbers-table("faith"),caption:[Final relative error divided by the tolerance, over tolerances from #number("faithLoose") to #number("faithTight"). A dash means that no run was made in this range, because the default had reached rounding errors with a larger tolerance.]) <faith>

The final error is #number("faithRange") times the tolerance. For four other pairs #cite(<Whalen2015>, supplement: [p. 590]) met the same disorder, and found the error of a run rarely below its tolerance. With the default, however, the quotient varies by less than a factor of #number("faithVary") on every wave measured. A tolerance ten times smaller divided its error by a factor between #number("tightLeast") and #number("tightMost") where both runs exist. By the triangle inequality the difference between two such runs therefore gives the error of the first to within #number("tightWithin") per cent of this difference. With `LawsonDP54()` the quotient can vary by a factor of #number("faithFactor") on one wave.

== What does a method charge for? <pays>

An exponential method charges for accuracy, a Lawson method for the grid. A travelling train of @kdv, the KdV equation, shows both as soon as it carries free waves. We disturb its first harmonic by a tenth of its size, and each of the next four by half as much as the one before.

#drawing("pays",width:92%,caption:[Final error of the disturbed train at time #number("trainTime") against the calls to $N$, on #number("trainGrids") points. The three exponential curves coincide. Those of the Lawson method are nearly vertical and move to the right as the grid becomes finer.]) <fig-pays>

In @fig-pays each further digit costs the default about $10^(1\/4) ≈ #number("oneDigitFourth")$ times more calls, the price of order four, on every grid. The method `LawsonDP54()` gives further digits almost for nothing. But each time the number of harmonics doubles, it needs about four times as many calls, the law $k_"max"^2$ of @growth. @long follows this train further and gives the error below which the Lawson method is the cheaper one.

Does this second charge buy anything? The harmonics beyond the fourteenth carry next to nothing. To set them to zero, in the start and in every rate, changes the final state by #number("cutChange"). In @cut the Lawson method then needs nearly the same calls on both grids, fewer than half of those of the default. A weak damping does not have this effect.

#figure(kind:table,numbers-table("cut"),caption:[Calls to $N$ for the disturbed train with the tolerance #number("localTolerance") on two grids, with all harmonics, with the first fourteen alone, and with the damping $0.001 k^2$ in $L$.]) <cut>

*Rule.* Before you run a Lawson method on a wave of KdV type, make the grid as coarse as the wave allows, or set the empty harmonics to zero.

Where the short waves are weakly coupled or damped, the extra calls can disappear. The breather costs the same on the three grids of @growth. The carried front of @waves, whose short waves viscosity removes, costs `LawsonDP54()` #number("boreDP") calls on #number("borePoints") points and #number("fineDP") on #number("boreFine").

An undisturbed train is the best case of an exponential method, and an exceptional one. @frames compares it with a train whose disturbance is a hundred times weaker than the one above.

#figure(kind:table,numbers-table("frames"),caption:[Calls to $N$ for a final relative error of #number("target") on the travelling train at time #number("trainTime"), in the laboratory and in the frame that travels with it. The disturbance changes the first harmonic by a thousandth of its size and the next four by half as much each.]) <frames>

In its own frame the exact train stands still, and by @steady the default passes it with very long steps. The disturbance of a thousandth ends this. It consists of free waves of different speeds, and no single frame can hold them all at rest.

== Why this default? <default>

When you name no method, the library cannot know your wave. It should then avoid the worst. For each of sixteen waves we divide the calls of a method by those of the cheapest method that we found for this wave. The default is to be the method with a tolerance whose worst ratio is least at the error #number("target"). Two worst ratios that differ by less than #number("margin") count as equal, and a long run then decides by the calls at equal tolerance.

#figure(kind:table,numbers-table("scores"),caption:[The calls to $N$ of six methods with a tolerance, divided by those of the cheapest method, for three final errors. The three columns of errors give geometric means over sixteen waves, with the same weight for each family of waves (@costs-measured). The column "Worst" gives the largest ratio at #number("target"), and "Time" the mean of the quotients of the computing times at the same error.]) <scores>

On average the exponential pairs lead at $10^(-3)$ and the generalized Lawson methods at $10^(-9)$. The worst case separates them. When a train stands still, each Lawson method of the table needs hundreds or thousands of times more calls than the cheapest method. The three exponential pairs of order four stay below five on every wave at the error #number("target").

The cheapest of the three, `DingKang43()`, cannot be the default, because its estimate can be blind to a wrong step (@blind-end). It saves between #number("savedLeast") and #number("savedMost") per cent of the calls of the default at this error. Compare its result with that of another method before you rely on it. The other two have the worst ratios #number("etdRisk") and #number("krogstadRisk") and count as equal. Both worst cases occur on the disturbed train, where `LawsonRK4()` in equal steps is the cheapest method. The long run that decides follows the undisturbed train up to time #number("pairTime"), about #number("pairPeriods") periods.

#figure(kind:table,numbers-table("pairs",compact:true),caption:[The three exponential pairs on the travelling train up to time #number("pairTime"), with three tolerances. The error is that of the final state.]) <pairs>

At the same tolerance `Krogstad43()` needs #number("pairRange") times as many calls as `ETDRK43()`. This is why `ETDRK43()` is the default. @slow-growth shows how the difference arises.

The choice has its price. At equal tolerance `Krogstad43()` ends closer to the exact train in each line of @pairs. At $10^(-5)$ the two errors, 0.005105 and 0.005124, differ in the third digit only. And one wave has decided, so that the tie could fall the other way on another. The default also needs more memory than a Lawson method. With one diagonal `ComplexF64` field it keeps the equivalent of #number("etdArrays") copies of the state, against #number("dpArrays") for `LawsonDP54()` (@memory).

== How were the costs measured? <costs-measured>

Each method follows each wave many times, with ever smaller tolerances, or with ever smaller equal steps if it gives no error estimate. A run yields one point of @fig-work, its number of calls to $N$ and its final error. The error is the Euclidean norm of the difference from a reference, divided by the norm of the reference. When the state has two fields, the larger of the two errors counts. The reference is a much finer computation on the same grid, confirmed by a second method, so that the error of the grid stays out of the comparison.

#drawing("work",width:100%,caption:[Final error against calls to $N$ for five waves. Each curve joins the runs of one method. The dotted line marks the error #number("target"), at which the costs of @waves are read. On the KdV train the curves of the Lawson methods are vertical, since stability and not accuracy sets their steps. The classical method is missing there. Its runs break down until the steps are so short that they need more than #number("budget") calls.]) <fig-work>

The cost of an error is read where the curve passes it for good. At least two runs must meet the target after the last miss, and every finer run must meet it too. We interpolate in the logarithms of calls and error between the last miss and the first of these runs. A breakdown counts as a miss. It leaves no error to interpolate, and an error zero has no logarithm. In these two cases, and also when no coarser run missed or when the calls do not increase, the calls of the first hit count in full. A run that would need more than #number("budget") calls, or #number("largeBudget") for the disturbed train, is stopped and left out.

On one core of our desktop computer the fastest runs of the default that meet the final error #number("target") take between #number("timeLeast") and #number("timeMost") milliseconds, apart from the train at rest.

The means of @scores are geometric. They are taken first within five families, the Schrödinger waves, the seas, the Korteweg–de Vries waves, the waves of Serre, and the two fronts with the film, and then over the families. A family with many members thus counts no more than the others.

The last column of @waves belongs to the classical method of Runge and Kutta. It is cheaper than the default on one wave, the focusing sea on its coarse grid. On the other waves where it can be compared it needs from about #number("classicalMin") to more than a hundred times the calls of the default.

== What grows in a long run? <slow-growth>

@growth follows a disturbance of a travelling train through one step. Over thousands of periods the same growth decides how long a computation lasts and what it costs. We look at three runs on #number("trainPoints") points, the exact train with equal steps, the exact train with a tolerance, and the disturbed train.

*Equal steps.* @growth-theorem does not cover the exponential methods, but a computer finds the eigenvalues of the matrix of one step. The largest modulus gives a rate of growth. Two runs that start $10^(-11)$ from each other show the rate at which they part. The two rates agree in @slow. Around a uniform wave of the Schrödinger equation #cite(<Lakoba2016>, supplement: [p. 26]) found that #name("ETDRK4") becomes unstable at the same step as the split-step method. The growth is about ten times slower, and still destroys a long run.

#figure(kind:table,numbers-table("slow",compact:true),caption:[Slow growth of a disturbance of the exact train with exponential methods, from the matrix of one step and from two runs. In the row to time #number("slowEarly") the runs are compared from time #number("slowFrom") on. The last column gives the time at which the train has lost one per cent of its shape. The runs with a tolerance end at time #number("weeksAdaptiveTime").]) <slow>

*A tolerance.* The default soon settles on one constant step. The estimated error is largest in the fourth harmonic, relative to its tolerance, and it hardly changes from step to step. As long as this lasts, a disturbance grows at the rate that belongs to this step. @fig-weeks follows the harmonics 6 to #number("trainLast") for #number("weeksPeriods") periods. With the tolerances $10^(-6)$ and $10^(-4)$, always in this order, the constant step lasts until the times #number("weeksKept"), to within a window of #number("weeksWindow") time units. In the last 2048 time units before these times the harmonics grow at the rates #number("weeksGrowth"), where the matrix gives #number("weeksMatrix").

#drawing("weeks",width:100%,caption:[The exact train with the default and two tolerances. Left, the largest change of the modulus of the harmonics 6 to #number("trainLast"). The thin lines have the slope that belongs to the constant step. Right, the calls to $N$ in windows of #number("weeksWindow") time units, divided by those of the first window. Where the curves leave the value one, the steps begin to vary, and the growth all but ends.]) <fig-weeks>

Then the steps begin to vary, probably because the disturbance has become large enough to enter the estimate, and the calls rise by about #number("weeksMore") per cent. Until the end of the runs the largest change of these harmonics rises by another #number("weeksAfter") per cent only. At the earlier rates it would have grown by factors of about #number("weeksWould"). With the tolerance $10^(-5)$ the same happens early, after time #number("slowKept"), because the disturbance grows ten times faster. The eighth harmonic then sets most of the steps. Equal steps of their mean length #number("slowMean") would still let a disturbance grow at the rate #number("slowMeanRate"). The variation of the step thus seems to end the growth, but we know no theorem that promises this.

*Another pair.* The pair `Krogstad43()` pays more for the same growth. With the tolerances of @fig-control the default keeps one step throughout, apart from the first and the last ones. With `Krogstad43()` the harmonics #number("controlHigh"), which carry almost nothing in the exact train, grow and take over the estimate one after the other. Their fast turns ask for much shorter steps. The mean step over 64 time units falls at times by the factors #number("controlFall") for the tolerances $10^(-6)$ and $10^(-4)$.

#drawing("control",width:100%,caption:[Steps on the exact train with two tolerances. Left, the mean step over 64 time units. Right, the harmonic whose estimated error is largest, relative to its tolerance, and thus sets the step. The two lines of `ETDRK43()` coincide there.]) <fig-control>

What a growing disturbance costs depends on the last digits of the start. We changed each harmonic by $10^(-15)$ in #number("startCount") ways. With the tolerance $10^(-6)$ and up to the time #number("pairTime") `Krogstad43()` then took between #number("startTight") million calls, and `ETDRK43()` the same number each time. The cost of the first can therefore differ on another computer.

*The disturbed train.* In @fig-disturbed the error of `LawsonDP54()` with the tolerance $10^(-8)$ rises late in the run. The harmonics 20 and 21 of this error grow at the rates #number("riseMeasured") between the times 128 and 384. The train changes, so that @growth-theorem does not strictly apply. We evaluate its leading term for the mean step of the run, and average the squares of the couplings over the changing train. This gives the rates #number("riseTheorem"). For half the step they would be below 0.002, and a smaller tolerance therefore helps. The same growth lifts the error of `LawsonDP54()` on the exact train in @fig-long.

== The sixteen waves of the comparison <sixteen-waves>

@definitions defines the waves of @waves. Each of them is periodic and starts at time zero, on an odd number $n=2K+1$ of equidistant points $x_0, ..., x_(n-1)$. The grids of the seas and of the film begin at $x_0=0$, and the others lie symmetrically about $x=0$. The Fourier coefficients are counted from the first point,
$ hat(u)_k = 1/n sum_(j=0)^(n-1) u(x_j) e^(-2 π i k j\/n), quad k = -K, ..., K . $
The linear terms stand in $L$, and in the seas the damping and the forcing as well. Both are zero for the mean. A product of $p$ factors is computed on more than $(p+1) K$ points and cut back to its harmonics up to $K$, which are then exact.

#let group(body) = table.cell(colspan:5,inset:(x:4pt,y:5pt),body)
#figure(kind:table,{
  set text(size:9pt)
  set par(justify:false)
  table(columns:(auto,1fr,auto,auto,auto),align:(left,left,right,right,right),inset:(x:4pt,y:4pt),
    table.header(strong[Wave],strong[Start],strong[Period],strong[Points],strong[Time]),
    group[*Schrödinger waves,* $i ψ_t + ψ_(x x)/2 + abs(ψ)^2 ψ = 0$],
    [NLS soliton],[$sech(x) thin e^(i x\/2)$],[$24 π$],number("solitonPoints"),number("solitonTime"),
    [NLS bound state],[$2 sech(x)$],[64],number("bound_statePoints"),[$π\/2$],
    [NLS breather],[$cos(sqrt(2) x)\/(sqrt(2) - cos(sqrt(2) x))$],[$sqrt(2) π$],number("breatherPoints"),number("breatherTime"),
    group[*Free seas,* the model of @mmt],
    [Undamped sea],[$abs(hat(ψ)_k) = 0.35 abs(k)^(-4\/5)$ for $0 < abs(k) < 340$, with fixed random phases],[$2 π$],number("turbulencePoints"),number("turbulenceTime"),
    [Damped sea],[The same, with the damping $1\/(20 abs(k)) + (k\/340)^8$ for $k ≠ 0$ in $L$],[$2 π$],number("damped_turbulencePoints"),number("damped_turbulenceTime"),
    group[*Developed seas,* $i ψ_t = abs(∂_x)^(1\/2) ψ ∓ abs(ψ)^2 ψ - i γ ψ$ with zero mean #cite(<Zakharov2001>, supplement:[pp. 591 and 592], form:"normal")],
    [Focusing sea],[Upper sign, the state after a long run with the forcing and the damping $γ$],[$2 π$],number("focusing_seaPoints"),number("focusing_seaTime"),
    [Defocusing sea],[Lower sign, the same],[$2 π$],number("defocusing_seaPoints"),number("defocusing_seaTime"),
    group[*Korteweg–de Vries waves,* $u_t + 6 u u_x + u_(x x x) = 0$ #cite(<Korteweg1895>, supplement:[Eqs. (12) and (20)], form:"normal")],
    [KdV train],[$1\/6 + "cn"^2(x)$],[$2 cal(K)$],number("cnoidalPoints"),number("cnoidalTime"),
    [Steady KdV train],[$"cn"^2(x)$],[$2 cal(K)$],number("steady_trainPoints"),number("steady_trainTime"),
    [Disturbed KdV train],[The KdV train with $0.1 abs(hat(u)_1) 2^(1-j) e^(i θ_j)$ added to $hat(u)_j$ for $j=1,...,5$, and the conjugate to $hat(u)_(-j)$, with $θ_j = j^2 + π j (1\/n - 1\/65)$],[$2 cal(K)$],number("disturbed_trainPoints"),number("disturbed_trainTime"),
    [Overtaking KdV waves],[$2 (log τ)_(x x)$ with $τ = 1 + 3 e^(x+2) + 3 e^(2x+16) + e^(3x+18)$],[80],number("overtakingPoints"),number("overtakingTime"),
    group[*Waves of Serre,* $η_t + (H u)_x = 0$, $G_t + (u G + H^2\/2 - 2 H^3 u_x^2\/3)_x = 0$],
    [Serre solitary wave],[$η = sech^2(κ x\/2)\/4$, $κ^2=3\/5$],[96],number("serre_solitaryPoints"),number("serre_solitaryTime"),
    [Serre train],[$η = ("cn"^2(κ x) - m)\/8$, $κ^2 = 3\/(16 V^2)$],[$2 cal(K)\/κ$],number("serre_cnoidalPoints"),number("serre_cnoidalTime"),
    group[*Fronts,* $u_t + u u_x = u_(x x)\/20$],
    [Viscous front],[$0.099 sin(x)\/(1 + 0.99 cos(x))$],[$2 π$],number("viscous_borePoints"),number("viscous_boreTime"),
    [Carried front],[The same plus one],[$2 π$],number("carried_borePoints"),number("carried_boreTime"),
    group[*Film,* $u_t + u u_x + u_(x x) + u_(x x x x) = 0$],
    [Falling film],[$cos(x\/16) (1 + sin(x\/16))$],[$32 π$],number("falling_filmPoints"),number("falling_filmTime"),
  )
},caption:[The sixteen waves of the comparison. The function cn has the elliptic parameter $1\/2$, and its square has the period $2 cal(K) = #number("cnPeriod")$.]) <definitions>

*The seas.* For $k ≠ 0$ the damping of the developed seas is $γ_k = 196.61 abs(k)^(-8) + E (k\/255)^16 - F_k$. The forcing $F_k$ is 0.2 for $6 ⩽ abs(k) ⩽ 9$ and zero elsewhere. The sink has $E = 2.1 times 10^(-47) times 1024^16 = #number("sinkFocusing")$ in the focusing sea and $E = 5.39 times 10^(-48) times 1024^16 = #number("sinkDefocusing")$ in the defocusing one. The mean is taken out of $ψ$ and of the product.

*The waves of Serre.* The depth at rest and gravity are one, and the state holds $η$ and $G = H u - (H^3 u_x)_x\/3$ with $H = 1+η$. Both waves travel without change at a speed $V$, so that $u = V (1-1\/H)$ and
$ G = V η - V/3 (η_x^2 + H η_(x x)). $
The solitary wave has $V^2 = 5\/4$. For the train $m = π\/(2 cal(K)^2)$, with the $cal(K)$ of @definitions, is the mean of $"cn"^2$, and $V^2 = b (b+1\/8) (b+1\/4)$ with $b = (7-m)\/8$. The linear terms in $L$ are those of still water, $η_t = -v_x$ and $G_t = -η_x$, where the velocity $v$ of small waves solves $v - v_(x x)\/3 = G$. The equations were derived by #cite(<Serre1953a>, supplement:[Eq. (22), p. 860]) and rediscovered by #cite(<Su1969>, supplement:[p. 536]). This form of them is due to #cite(<LeMetayer2010>, supplement:[Eqs. (10) to (12), p. 2038]), and both waves stand in #cite(<Carter2011>, supplement:[pp. 260 and 261]).

*The film.* The equation bears the names of Kuramoto and Sivashinsky, and #cite(<Oron1997>, supplement:[Eq. (6.7), p. 971]) credit Nepomnyashchy with it as well. The start is that of #cite(<Kassam2005>, supplement:[Eq. (3.3), p. 1222]).

The library WaterWaveBenchmarks holds these waves, with the phases of the free seas and the states of the developed ones that a page cannot carry. It also holds the exact or computed solutions and every run behind the tables. Its function `wave_names` lists the waves, `compare` follows one of them with the methods that you name, yours included, and `cost_at` reads the calls for a given error.

== The other twenty-four waves <other-waves>

A rule found on sixteen waves needs a test on others. We took twelve waves of nine more equations (@other-definitions) and twelve travelling trains of the KdV equation. The linear terms stand in $L$, except $ψ\/5$ in the equation of Ginzburg and Landau and $u$ in that of Allen and Cahn, which we left in $N$.

#figure(kind:table,{
  set text(size:9pt)
  set par(justify:false)
  table(columns:(auto,1fr,auto,auto),align:(left,left,right,right),inset:(x:4pt,y:4pt),
    table.header(strong[Wave],strong[Start],strong[Points],strong[Time]),
    [#link(<model-mkdv>)[Modified KdV]],[$0.41 + 0.01 cos x$],[33],[5],
    [#link(<model-bo>)[Benjamin–Ono]],[$0.51 + 0.04 cos x$],[33],[5],
    [#link(<model-kawahara>)[Kawahara]],[$0.17 + 0.01 cos x$],[21],[3],
    [#link(<model-rlw>)[Regularised long waves]],[$0.33 cos x + 0.15 sin 2 x$],[65],[6],
    [#link(<model-derivative>)[Derivative NLS]],[$(0.26 + 0.07 cos x) e^(4 i x)$],[49],[3],
    [#link(<model-quintic>)[Quintic NLS]],[$(0.46 + 0.11 cos x) e^(4 i x)$],[49],[5],
    [#link(<model-quintic>)[Quintic NLS with a short wave]],[The same plus $10^(-5) e^(29 i x)$],[65],[5],
    [#link(<model-cgl>)[Ginzburg–Landau]],[$(0.35 + 0.1 cos x) e^(3 i x)$],[49],[6],
    [#link(<model-allen>)[Allen–Cahn]],[$0.18 sin x$],[97],[8, 12],
    [#link(<model-kg>)[Klein–Gordon, from rest]],[$φ = 0.45 cos x + 0.15 sin 2 x$, $φ_t = 0$],[49],[5],
    [#link(<model-kg>)[Klein–Gordon, moving]],[The same $φ$, $φ_t = 0.17 sin x$],[49],[5],
  )
},caption:[Twelve further waves with the period $2 π$ on their coarser grid, which begins at $x=0$. The two runs of the equation of Allen and Cahn count as two waves. The names link to the equations in @models.]) <other-definitions>

Products are cut back as in @sixteen-waves. The state of the equation of Klein and Gordon is the pair $(φ_t, φ)$.

The trains have the height one from trough to crest and the period $2 π\/κ$. For the speed $V$ and the nome $q$, a number between zero and one that is small for a nearly sinusoidal train, they are
$ u(x,t) = m + 2 sum_(j=1)^∞ a_j cos(j κ (x - V t)), quad a_j = 2 κ^2 (j q^j)/(1-q^(2j)), quad 1/κ^2 = 8 sum_(j "odd") (j q^j)/(1-q^(2j)). $
The first harmonic of the KdV equation gives their mean,
$ m = (V+κ^2)/6 - 1/a_1 sum_(j=1)^∞ a_j a_(j+1). $
We took the speeds 16, 4, 1 and $1\/4$ with the nomes 0.5, 0.15 and 0.04. The coarser grid carries the harmonics up to the least $K$ with $2 sum_(j>K) a_j < 10^(-12)$. The runs last five time units, and each may use six million calls to $N$.

#figure(kind:table,numbers-table("others",compact:true),caption:[Calls to $N$ of `GeneralizedLawson(LawsonDP54(), 1)` divided by those of the default for three final errors, on a coarse grid (columns three to five) and on one twice as fine (last three columns). The waves stand in the order of their phase ratio $R$.]) <others>

Below $R=1$ every quotient of @others is below one, and the finer grid leaves it nearly as it was. The method `LawsonDP54()` needs the same number of calls there to within #number("plainWithin") per cent. Above $R=1$ the quotients of the equations of Klein and Gordon and of Allen and Cahn are below one as well, on both grids. The remaining waves above $R=1$ are of KdV type. Their quotients fall with the error. On the finer grid they are larger or the same to within one per cent, and most of them rise with $R$.

== How much memory does a run need? <storage>

A method keeps the state, the rates of its stages and functions of $h L$. @memory counts all of this for one field of complex numbers of 16 bytes each and a diagonal linear part in an adaptive run; in equal steps `ETDRK54FSAL()` keeps one array less because its restart holds no cached endpoint rate. Each state that you save adds one more array.

#figure(kind:table,placement:none,numbers-table("memory"),caption:[Storage of a run for each Fourier mode, the state included.]) <memory>
