// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Choosing a method <choice>

When you name no method, the library takes #raw(number("shortDefault")) for a problem with a linear part, even if all its rates are zero, and #raw(number("plainDefault")) for a problem without one. This is a safe start and, with a linear part, seldom the cheapest choice. This chapter leads from a periodic semilinear wave to a better call (@advice), and then guides you to the four companion families (@stiff-imex through @high-order) whenever your problem calls for non-diagonal stiff operators, symplectic or energy-stable invariants, matrix Lie groups, Stiefel frames, arbitrary-precision Taylor series or parallel-in-time sweeps. It then turns to long runs, pairs of fields, strong damping, random forces and a few special tasks. The formulas of all Lawson and exponential methods stand in @methods, and the measurements behind the semilinear advice in @results.

== From the wave to the call <calls-section>

A method has to follow the phase between each wave and the force $N$ that acts on it (@split). On free waves, as in a sea, the force turns with the wave, and a Lawson method #cite(<Lawson1967>, form: "normal") has little to follow. On bound waves, such as the harmonics of a travelling train, the force itself is slow, and an exponential method #cite(<Hochbruck2010>, form: "normal") is at ease. Two questions therefore lead from a wave to a method.

*Does the force turn with the waves?* The phase ratio $R$ of @ratio answers. It divides the turn of the force against its wave by the turn of the force itself, so that $R<1$ means that the waves are more free than bound. The next program computes it for a sea of waves with random phases, the model of @mmt #cite(<Majda1997>, form: "normal"). The state `u` holds the coefficients of $ψ$. The program follows the sea with two methods and prints for each the ratio at the end and the calls to $N$. It also watches the energy $sum_k abs(k)^(1\/2) abs(u_k)^2 + ⟨abs(Ψ)^4⟩\/2$, where pointed brackets mean the average over the grid. The force is computed on the grid of the sea itself. A few products of short waves then land on wrong wavenumbers, but the energy of the equations on this grid stays exact.

#example("sea")

Take a typical state of the run, and give its time as a third argument when $N$ depends on time. A start can mislead. A wave released from rest has a force that hardly changes at first, and its ratio is then far too large. Work in double precision, because in single precision the rounding errors of the short waves can decide the number.

*Can short waves spoil the step?* By @growth a Lawson method may have to shorten its steps when three things meet. The force contains a derivative, so that the coupling grows with the wavenumber. The frequency grows at least like $k^2$. No strong damping acts on the short waves, that is, none that removes them within a step. We call such waves _of KdV type_, after @Korteweg1895.

*Rule.* If $R<1$, take `LawsonDP54()` #cite(<Dormand1980>, form: "normal"). If $R⩾1$ and the wave is not of KdV type, try `GeneralizedLawson(LawsonDP54(), 1)` #cite(<Krogstad2005>, form: "normal"). The number 1 is the degree of the polynomial that stands for the past of the force (@past). When the force changes slowly, try the degree 2 as well. When $R$ crosses one during the run, try both methods.

*Rule for waves of KdV type* with $R⩾1$. Keep the default for a train nearly at rest on the grid. For any other wave of this type, also for a train that travels, compare the default with `LawsonDP54()` at a small tolerance, such as $10^(-8)$, on a grid as coarse as the wave allows. Keep the one that reaches the same final error with fewer calls.

#figure(kind:table,{
  set text(size:9.5pt)
  set par(justify:false)
  table(columns:(1fr,1.35fr,auto),align:left,inset:(x:5pt,y:4.5pt),
    table.header(strong[Your wave or wish],strong[What to write],strong[Reason]),
    [$R<1$],[`method = LawsonDP54()`],[@lawson-methods],
    [$R⩾1$, not of KdV type],[`method = GeneralizedLawson(LawsonDP54(), 1)`, and for a slow force also the degree 2],[@past],
    [$R⩾1$, of KdV type, a train nearly at rest on the grid],[Nothing, the default serves],[@steady, @growth],
    [$R⩾1$, of KdV type, any other wave],[Compare the default with `method = LawsonDP54()` and `rtol = 1e-8`, on a grid as coarse as the wave allows],[@pays, @long],
    [Tight accuracy ($10^(-6)$ or below) on a bound or stiff wave],[`method = ETDRK54()`],[@exponential-fifth],
    [No linear part],[Nothing, the default is `LawsonDP54()`],[@tolerance],
    [A uniform current],[The current into $L$, or a change of frame],[@lawson-methods],
    [Linear damping],[The damping into $L$],[@estimate, @stiff],
    [A force with a period of its own],[`max_step` well below this period],[@tolerance],
    [A random force],[`step = h` with the default, and a second run with `h/2`],[@stochastic],
    [An energy that must not drift],[`method = Relaxation(m)` with a one-step method `m`],[@conservation],
    [A long run],[A tolerance, and `observe` to watch a conserved quantity and the shortest waves],[@long],
    [A method of your own],[`method = LawsonRungeKutta(nodes = ..., ...)`],[@own-method],
    [A result that matters],[A second run with `rtol` ten times smaller, and a third on a finer grid],[@tolerance, @check],
  )
},caption:[The advice of this book in one table.]) <advice>

#drawing("ratio",width:100%,caption:[Calls to $N$ of `GeneralizedLawson(LawsonDP54(), 1)` divided by those of the default, against the phase ratio, for three final errors. Below the dotted line the Lawson method is cheaper. Each mark is one wave. A vertical line leads to the result on a grid twice as fine, where it was measured and differs by more than 5 per cent. The train at rest is left out. Its phase ratio is infinite, and the Lawson method makes about #number("ratioRest") times as many calls as the default.]) <fig-ratio>

@advice gathers these rules and the advice of the other sections. @fig-ratio shows what they rest on. We compared `GeneralizedLawson(LawsonDP54(), 1)` with the default on forty waves, the sixteen of @waves and those of @other-waves. Below $R=1$ it was always cheaper, by factors between about #number("ratioLowLeast") and #number("ratioLowMost"), and so was the simpler `LawsonDP54()`. This holds even for a Schrödinger wave with a derivative in the force, and on a grid twice as fine the same method won. Above $R=1$ the two kinds of waves part. On waves that are not of KdV type the generalized method won every time for the errors $10^(-6)$ and $10^(-9)$, whatever the ratio. For $10^(-3)$ the two methods are close.

On waves of KdV type with $R⩾1$ the accuracy and the grid decide. For $10^(-3)$ the default always won. For $10^(-6)$ the Lawson method was cheaper on #number("ratioKdvCoarse") waves, but only on #number("ratioKdvFine") when the grid was twice as fine. For $10^(-9)$ it won on nearly all of them. This is why such a wave calls for a trial, unless it is a train nearly at rest on the grid. Such a train has a large ratio, and the default follows it with long steps.

#figure(kind:table,numbers-table("sixteen",compact:true),caption:[Calls to $N$ for a final relative error of #number("target") on sixteen waves, in the order of their phase ratio $R$, the median over ten moments of the run. The method in the last column treats $L$ like any other term. A dash means that it did not arrive.]) <waves>

Of these sixteen waves the four of the Korteweg–de Vries equation are of KdV type. The phase ratio also tells two kinds of seas apart. It is about 0.4 in the undamped and the damped sea, which start from random phases. In the two developed seas, whose phases are irregular as well, strong long waves drive the short ones, and the median of $R$ exceeds one. For the defocusing sea it falls from #number("ratioFirst") to #number("ratioLast") within the run, and then only a trial decides. The strong waves weigh most in $R$. When you compute the weak end of a spectrum, compare the spectra that a Lawson and an exponential method give (@angles).

*Is your wave missing?* Compute its ratio. Then repeat a short part of the run with the methods that the rule names, and compare their calls at the same error rather than at the same tolerance. The next program does this for a wave of KdV type that changes its shape, a tall solitary wave that overtakes a low one. A run with a very small tolerance serves as the exact solution.

#example("trial")

At equal tolerances the two methods make similar errors here. The default needs fewer calls with the tolerance $10^(-4)$, the Lawson method with the two smaller ones. Now set `n = 257`. The calls of the default hardly change, and the Lawson method loses its advantage. It pays for the empty short waves of the finer grid (@pays).

== Equal steps or a tolerance? <tolerance-or-steps>

Prefer a tolerance for a deterministic run when the method has an estimate. The steps then shorten before a crest and lengthen after it, the exponential pairs can warn of hidden damping (@estimate), and a long train stays alive (@long).

A tolerance limits the estimated error of one step and not the error of the result #cite(<Hairer1993a>, supplement: [pp. 167--168], form: "normal") #cite(<Soderlind2006>, form: "normal"). With the default the final error usually stays below #number("faithMost") times the tolerance on our short runs (compare #cite(<Whalen2015>, supplement: [p. 590])). On the disturbed train it reaches #number("faithTrainMost") times the tolerance (@faith), and it grows with the length of the run (@long). The breather of @tolerance gave a larger number than in @faith, since there the largest error at any time counted. One run with a smaller tolerance therefore tells much about the error of a run with the default. It tells less about a Lawson method, whose quotient can vary by a factor of #number("faithFactor") on one wave.

Equal steps, chosen with `step = h`, have three uses. A random force requires them (@stochastic). Two runs that shall differ in one respect only, such as the initial wave, should take the same steps, because their errors then nearly cancel in the difference. And a method without an error estimate, such as `LawsonRK4()` or `ETDRK4()`, knows no other steps. Repeat such a run with half the step. For a method of order $p$ the result then changes by about $1 - 2^(-p)$ times the error of the first run, and each further halving divides the change by about $2^p$ (@accuracy). @options gathers what a call can say.

#figure(kind:table,{set par(justify:false); table(columns:(auto,1fr,34%),align:left,
  table.header(strong[Option],strong[Meaning],strong[Without it]),
  [`method`],[The method],[#raw(number("shortDefault")), or #raw(number("plainDefault")) without a linear part],
  [`rtol`, `atol`],[The tolerances of @accept, `atol` as one number or one for each field],[@tolerance],
  [`step`],[Longest length of the equal steps that divide the interval],[A tolerance],
  [`first_step`, `max_step`],[The first trial, and a bound for every trial],[Automatic, no bound],
  [`saveat`],[Times at which copies of the state are kept],[No copies],
  [`observe`],[A function called as `observe(u, t)` at the start and after each accepted step],[None],
  [`stop_after`],[Pause after this many accepted steps],[No pause],
  [`controller`],[The law that proposes the next step],[`SteadyController()`, or `PIController()` without a linear part],
)},caption:[The most useful options of `evolve!`. The help text `?evolve!` lists all of them.]) <options>

== How long can a run last? <long>

A long run can fail in two ways. The wave can arrive a little early or late, although its shape remains right. Or a tiny disturbance grows from step to step until the wave breaks up. The first failure shows at once in the error. The second stays hidden for a long time.

#drawing("long",width:100%,caption:[Travelling train on #number("trainPoints") points. Left, its error over #number("longPeriods") periods with the default and with its relaxed form, over #number("longDPPeriods") periods with `LawsonDP54()`, and until the breakdown with `LawsonRK4()` in steps of #number("failureStep"). The first three use the tolerance #number("localTolerance"). Right, the largest of the harmonics 16 to #number("trainLast") for four equal steps of `LawsonRK4()`. The marks are measured. The lines have the slope that @growth-law predicts, and their height alone is fitted.]) <fig-long>

*Equal steps.* With `LawsonRK4()` and the step #number("failureStep") the error at time #number("trainTime") is #number("failureError"), and all seems well. At time #number("failureTime"), after about #number("failurePeriods") periods, the computation breaks down. @growth-theorem predicts the growth that leads there, and @doomed confirms its rate for four steps. In these runs a shorter step delayed the end and did not prevent it.

#figure(kind:table,numbers-table("doomed"),caption:[Growth of a disturbance of the train per unit time with equal steps of `LawsonRK4()`, from @growth-theorem and measured, the error at time #number("trainTime"), and the time at which the computation breaks down.]) <doomed>

A small error over a few periods can therefore hide slow growth. The matrix of one step reveals it, and so do two runs that start very close to each other and take the same steps. Exponential methods are not immune. With equal steps of `ETDRK4()` the disturbances grow more slowly, and the train is lost later (@slow-growth).

*A tolerance.* The default has kept the train alive for about #number("weeksPeriods") periods, up to the time #number("weeksTime"). Nearly all of its error is then an error of position. With the tolerance $10^(-6)$ the error is #number("weeksFineError"), and only #number("weeksFineShifted") after the best shift of the exact train. With $10^(-4)$ the two numbers are #number("weeksLooseError") and #number("weeksLooseShifted"). This is a measurement and no proof. Tiny disturbances grow in these runs too, for thousands of time units, until they begin to change the steps. Then their growth all but ends, as @slow-growth shows.

*A train that changes.* No wave suits an exponential method as well as a steady train. We also followed the disturbed train of @pays. In @fig-disturbed the error of the default grows in proportion to time with both tolerances. That of `LawsonDP54()` was at most #number("lateNear") times its tolerance at times 1, 2, 4, and so on up to #number("lateTime"), after about #number("latePeriods") periods, on both grids. Down to the tolerance $10^(-8)$ its cost hardly depends on anything but the grid.

#drawing("disturbed",width:100%,caption:[The disturbed train of @fig-pays over a long time. Left, the error on #number("trainPoints") points for the tolerances $10^(-6)$ and $10^(-8)$. Right, the error at time #number("lateTime") against the calls to $N$, for five tolerances from $10^(-5)$ to $10^(-9)$ with the default and from $10^(-4)$ to $10^(-10)$ with `LawsonDP54()`. The default makes the same calls on both grids.]) <fig-disturbed>

Which of the two is cheaper depends on the error that you allow. Up to the time #number("lateTime") the Lawson method needs about #number("lateDPCalls") million calls on 65 points, and four times as many on 129. We read from the right panel what the default achieves with as many calls. Its error is #number("evenCoarse") in the first case and #number("evenFine") in the second. Below these errors the Lawson method is the better choice, above them the default. The finer grid moves the border down by a factor of nearly $4^4$, because four times as many calls divide the error of a method of order four by this number.

With a Lawson method choose a small tolerance on such waves, for instance $10^(-8)$. It costs hardly more, and it pays later. After #number("lastPeriods") periods the tolerance $10^(-8)$ leaves the error #number("lastDP") for #number("lastDPCalls") million calls, and $10^(-10)$ leaves about #number("lastFine") for #number("lastFineCalls") million. The default leaves #number("lastETD") with the tolerance $10^(-8)$, for #number("lastETDCalls") million calls. A hundredth of the tolerance thus divided the error of the Lawson method by a thousand. Shorter steps also avoid most of the slow growth of disturbances that adds to it in such a run (@slow-growth).

*The error of position.* The error of the default in @fig-long is nearly all an error of position as well. It grows almost like $t^2$ late in the run. A likely cause is a small loss or gain of energy in each step, which accumulates and alters the height of the train, and thereby its speed (secular drift of non-conservative methods is analysed in @Hairer2002). The method #name("Relaxation") keeps an energy that you name in every step (@conservation; #cite(<Ketcheson2019>, form: "normal"); #cite(<Ranocha2020>, form: "normal")), here $sum_k abs(hat(u)_k)^2$. With it the error grows like $t$, and after #number("longPeriods") periods it is #number("longRelaxed") instead of #number("longError").

*A sea.* The undamped sea of @mmt conserves its action $sum_k abs(hat(ψ)_k)^2$ and the energy of @calls-section. @sea shows both over #number("weeksSeaTime") time units. With a tolerance of #number("localTolerance") they change by less than two millionths, and `LawsonDP54()` needs little more than a third of the calls of the default.

#figure(kind:table,numbers-table("sea"),caption:[Relative change of the conserved action and energy of an undamped sea on #number("seaPoints") points at the time #number("weeksSeaTime"). The first two methods use the tolerance #number("localTolerance"), the last one equal steps of #number("seaStep").]) <sea>

*Rule.* Set a tolerance for a long deterministic run, and watch a conserved quantity and the shortest waves with `observe`. For a wave of KdV type the rule of @calls-section says which methods to compare.

== How do I follow two fields? <two-fields>

Waves on water need two real fields, the elevation $η$ of the surface and the potential $ψ$ of the velocity there #cite(<Zakharov1968>, form: "normal") #cite(<Craig1993>, form: "normal"). In deep water, with gravity equal to one, their linear equations are $η_t = abs(k) ψ$ and $ψ_t = -η$. Neither field moves freely by itself, so the linear part is a matrix with two rows and two columns for each wave. The function #name("PairLinear") takes its four entries row by row, and the state is a pair of arrays. The program follows a standing wave over half a period, with the interaction in second order. The two functions `modes` and `field` lead from the grid to the coefficients and back.

#example("standing")

At this moment the crest stands where the trough was. It rises higher than the trough is deep. The theory of second order gives $a + a^2\/2 = 0.105$ and $-a + a^2\/2 = -0.095$ for the amplitude $a = 0.1$, and the rest is of third order. The program sums the Fourier series at the crest itself, which lies between two points of the grid. On water of the constant depth $d$ change one line, `G = k .* tanh.(k .* d)`. To second order the interaction keeps its form.

Keep the grid of this model coarse. In second order the short waves can grow, the faster the shorter they are, and computations suggest that the problem is ill-posed without viscosity #cite(<Ambrose2014>, supplement:[p. 12], form:"normal"). With `n = 257` this program breaks down. No method in time can cure that.

== What changes with strong damping? <stiff>

Damping is strong when a wave decays within a single step. Under a slow force such a wave soon balances the two. Consider
$ u' = -1000(u-cos t)-sin t, quad u(0)=1. $
The solution $u(t)=cos t$ varies slowly, although the decay takes a thousandth of a time unit. Written with $λ=-1000$ and $N = 1000 cos t - sin t$, the equation asks a method to subtract two large terms that nearly cancel.

#drawing("balance",width:92%,caption:[Error at time one for $u' = -1000(u-cos t)-sin t$ with equal steps. At large steps the plain Lawson method fails, and the other two do not. Where a mark is missing at the smallest steps, the error is zero in double precision.]) <fig-balance>

The method #name("LawsonRK4") samples an exponential that changes too fast for its few stages (@exponential-methods). An exponential method integrates it exactly, and #name("GeneralizedLawson") learns the slow force from its past.

Damping has a second effect. The order of an exponential method can fall when the damping is strong and the force varies. For parabolic equations whose force is smooth along the solution, the order of the method of @Cox2002, our `ETDRK4()`, falls in the worst case from four to two, and that of `Krogstad4()` #cite(<Krogstad2005>, form: "normal") to three. The method `HochbruckOstermann4()` was built to keep order four #cite(<Hochbruck2005>, supplement:[pp. 1086 and 1087], form:"normal"). @strong-damping shows the reason and an exact example. @stiff-rise tells what remains of this in practice. Three more digits cost a method of order four $10^(3\/4) ≈ #number("threeDigitsFourth")$ times as many calls, and a method of order five about #number("threeDigitsFifth") times as many.

#figure(kind:table,numbers-table("stiff",compact:true),caption:[By how much the calls to $N$ rise from a final error of #number("target") to #number("tight") on four damped waves.]) <stiff-rise>

*Rule.* Put linear damping in $L$. Fronts and films are not of KdV type, and with $R⩾1$ the rule of @calls-section leads to the generalized method. If you keep an exponential method and the force is rough in space, try `Krogstad43()`.

== Can a run keep an energy? <conservation>

A pendulum that loses energy swings lower and faster. The method #name("Relaxation") prevents this. After each step it moves the new state along the line from the old one until the energy has its former value, and it corrects the clock accordingly #cite(<Ketcheson2019>, supplement:[p. 2853], form:"normal") #cite(<Ranocha2020>, supplement:[pp. A614 and A615], form:"normal") #cite(<Ranocha2020a>, supplement:[p. 884], form:"normal"). Use a one-step method, and a problem without linear growth, damping or noise. The equations on your grid must conserve the energy. In the program the block between `do` and `end` is the function that writes the rate, another way to give it in Julia.

#example("pendulum")

#drawing("energy",width:86%,caption:[Change of the energy $u_2^2\/2-cos u_1$ of the pendulum up to time #number("energyTime"), with equal steps of #number("energyStep") (left) and with relaxation (right). The two scales differ by twelve powers of ten.]) <fig-energy>

The largest change falls from #number("drift") to #number("relaxed"). A right energy does not make a right phase, so compare the state as well. The steps are no longer quite equal, and #name("current_time") gives the true clock.

When a problem has canonical Hamiltonian, multi-symplectic or gradient-flow structure, the library also offers dedicated structure-preserving integrators that need no chord search. Separable Hamiltonians use the symplectic splittings of @symplectic-splittings (#name("StormerVerlet"), #name("Yoshida4"), #name("Yoshida6"), #name("BlanesMoan4"), #name("BlanesMoan6") and #name("SymmetricComposition")), non-separable Hamiltonians use #name("GaussLegendreRK") (@gauss-legendre-rk) or #name("ImplicitMidpoint") (@implicit-midpoint), one-dimensional Hamiltonian field equations use #name("PreissmannBox") (@multisymplectic-box), and dissipative or conservative energy-structured flows use #name("SAVCN"), #name("SAVBDF2"), #name("RelaxedSAV"), #name("IEQCN"), #name("IEQBDF2") and #name("AverageVectorField") (@energy-stable). Equations on matrix Lie groups and Stiefel or Lagrangian frames use the manifold integrators of @lie-group.

== What does a random force need? <stochastic>

A random force adds energy to a wave, and damping removes it. Take a wave with $λ=-1\/2-2i$ that starts from rest under white noise of unit strength. Its mean stays zero. Its mean square changes at the rate $1 - ⟨abs(u)^2⟩$, the gain from the noise less the loss, so that $⟨abs(u)^2⟩ = 1 - e^(-t)$, whatever the frequency.

#example("noise")

#drawing("noise",width:100%,caption:[Left, the mean squared modulus of #number("ensemble") independent waves and the exact curve, and below it their difference divided by the standard error. Right, the relative error of the mean square for the cubic equation of @weak with two independent increments ("Split") and with one increment at the end ("After").]) <fig-noise>

Use equal forward steps with a one-step method, without relaxation, and save the state at the ends of steps only. The library adds two independent random increments in each step, one before the motion and one after. For $N=0$ the statistics are exact if the method integrates $L$ exactly #cite(<Gardiner2004>, supplement:[pp. 106--107], form:"normal") #cite(<Jentzen2009>, supplement:[p. 653], form:"normal"). For a force with bounded derivatives the error of a smooth mean at a fixed time is of order $h^2$ (@kicks; #cite(<Talay1990>, form:"normal"); #cite(<Leimkuhler2015>, form:"normal")). The cubic force of @weak is not of this kind, and the measured error still falls like $h^2$.

#figure(kind:table,numbers-table("weak"),caption:[Relative error of the mean square #number("weakExact") at equilibrium for $dif u = -(u+u^3) dif t + dif W$, for one increment after the step and for two. We computed the probability density itself on 401 points between $-4$ and 4 for twelve time units, so that no sampling error enters.]) <weak>

A sample of $n$ waves adds its own scatter, here the standard error $⟨abs(u)^2⟩\/sqrt(n)$. Give `rng` a generator with a seed to repeat a run, and another seed to see the scatter. A seed can give other numbers in another version of Julia. In a random sea give the mean no noise when nothing damps it.

*A forced sea.* No tolerance chooses the step of a random run, and for the means after a long time we have no theorem. But two of them can test the step. The first is an exact balance. The interaction in the model of @mmt conserves the action $sum_k abs(u_k)^2$. White noise of strength $σ_k$ feeds this sum at the rate $sum_k σ_k^2$, and a damping $γ_k$ in $L$ drains it at the rate $2 sum_k γ_k ⟨abs(u_k)^2⟩$. In a steady state the loss equals the gain, whatever the interaction does. The second mean depends on the interaction. It is the part of the loss outside the band of waves that the noise feeds. The program follows 64 independent seas side by side. It skips the first hundred time units, ten decay times of the longest waves, and divides both losses by the gain. The number after the sign ± is the standard error of the mean over the 64 seas.

#example("forced")

The balance holds with all three steps, to within two standard errors. The loss outside the band is too small with the step $1\/4$, although the balance does not show it. With the step $3\/8$ the computation even breaks down, because a cubic force can run away when noise makes one wave very large. Halve the step until the balance holds and no mean that matters to you changes any more.

#figure(kind:table,numbers-table("forced",compact:true),caption:[Loss divided by gain, in all and outside the forced band, with the standard error over 64 runs. The sea is that of the program, averaged over #number("forcedSeaSpan") time units, with #number("forcedSea") calls to $N$ in each unit. The viscous wave of the text is averaged over #number("forcedWaveSpan") time units with #number("forcedWave") calls in each. The last line has steps eight times shorter. A dash means that the run broke down.]) <forced-means>

Which method should follow a random force? The two increments make the same error of order $h^2$ in all of them. Few calls in a step then pay, because they allow shorter steps. @forced-means compares five methods at the same number of calls, on two problems. The first is this sea, with a phase ratio of about #number("forcedSeaRatio"). The second is a viscous wave with about #number("forcedWaveRatio"). It obeys
$ u_t + u u_x + u_(x x x) = 1/5 u_(x x) $
on its harmonics 1 to 10, with noise of strength 0.3 on the first two. The default, which is `ETDRK4()` when the steps are equal, did as well as the best of them on both. A Lawson method showed no clear advantage, not even on the sea, and #name("GeneralizedLawson") cannot use the past, since each increment changes the force.

*Rule.* For a random force keep the default and give `step`. Repeat the run with half the step.

== How do I get more digits? <digits>

The state sets the precision. Build it, and all coefficients, from numbers of the wanted type.

#example("precision")

The exact result is $1\/2$. More digits reduce rounding and leave the error of the steps as it is.

== Can I stop a run and go on? <pause>

A run pauses after `stop_after` accepted steps and gives back a `restart`, which holds the state, the method, the clock, the settings, the random generator of a noisy run, and the times that remain to be saved. The first session writes it to a file.

#example("pause")

The second session builds the same problem again, reads the file, copies the state and goes on.

#example("resume")

With unchanged settings and the same end the two parts agree bit for bit with the unbroken run. The restart holds neither the equation nor the function `observe`, so give both again. An `until` that extends a completed run can change the sequence of steps.

== Can I write the loop myself? <loop>

The functions #name("TimeStepper") and #name("step!") take one step at a time, for instance to change the state between steps. Start a new stepper if the equation changes. This wave follows $cos t$.

#example("loop")

For steps with a tolerance use #name("adaptive_step!"). Its result names the length of the step taken and, in the field `next`, the length to try next. Read the clock with #name("current_time").

== Can I bring a method of my own? <own-method>

The formulas of the library are a choice among many. An explicit Runge–Kutta method that you know from elsewhere, or have made for your waves, becomes a method of Lawson by #name("LawsonRungeKutta"). Give its nodes $c_j$, the rows of its coefficients $a_(j l)$ with $l<j$, its weights $b_j$, and, if it has one, the weights of the companion that estimates the error. The program turns the classical method of Heun into a pair, with the method of Euler for the companion. The wave $u' = -2 i u + i abs(u)^2 u$ with $u(0)=1$ has the solution $e^(-i t)$.

#example("own")

The library finds the orders of both formulas from the numbers alone, by the conditions of Butcher #cite(<Hairer1993a>, supplement:[Theorem 2.13, p. 153], form:"normal"). It refuses a table with a misprint that spoils the first order, and names the row or the sum that is wrong. The new method then takes equal steps or steps with a tolerance like any other, also inside #name("ModifiedLawson"), #name("GeneralizedLawson") and #name("Relaxation").

== What lies outside? <outside>

The library leaves the spatial grid, the boundary conditions and the products of Fourier or finite-element fields to you. Its state is an array with any number of dimensions, a matrix of nodal fields or frames, or a tuple of arrays, and semilinear array states may lie on a graphics card. Beyond diagonal and two-field Fourier operators, constant dense matrices (#name("MatrixLinear")) and matrix-free shifted solves (#name("OperatorLinear")) work across the implicit, implicit–explicit, deferred-correction, Laguerre and energy-stable methods (@stiff-imex, @symplectic-energy and @high-order), while #name("SplitProblem") and #name("PartitionedProblem") provide exact subflow splitting and canonical Hamiltonian composition, #name("LieGroupProblem"), #name("LinearNonautonomousProblem") and #name("StiefelProblem") handle matrix Lie groups and orthogonal or symplectic frames (@lie-group), and #name("Parareal") together with #name("ParaExp") split time horizons across multiple Julia threads (@parallel-time).

What remains outside the library is the spatial discretisation itself, general differential–algebraic systems with algebraic constraints that cannot be eliminated into a manifold or a shifted linear solve, and time-dependent nonlinear operators that require an automatic spatial Jacobian generator rather than a user-supplied callback or matrix-free action.
