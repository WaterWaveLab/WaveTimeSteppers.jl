// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form:"prose")
#let part(title) = [#v(4mm)#text(size:14pt,fill:navy,title)#parbreak()]
#show: manual.with(subtitle:"Time integration of waves",opening:[
  On a fine grid a wave is a sum of many modes whose shortest harmonics turn fastest and carry almost nothing. The exponential and integrating-factor methods of WaveTimeSteppers move every free Fourier mode exactly, spending their steps on nonlinear coupling. Four companion chapters cover equations beyond diagonal Fourier modes: SSP, implicit midpoint and IMEX schemes; symplectic, multi-symplectic, SAV, IEQ and Average Vector Field integrators; Lie-group, Magnus and Stiefel-frame methods; and spectral deferred correction, arbitrary-precision Taylor, Parareal, ParaExp and Laguerre steppers. This book teaches how to run a wave (also under random forcing), choose a method, and check every proof and conservation law.

  One idea carries the semilinear chapters: a method must follow the phase between a wave and its force. Lawson methods excel when the force turns with the wave, exponential methods when it is slow, and forty waves test the resulting two-question rule.

  Four results proved here extend or correct the published literature: the weak-coupling growth rate of a Lawson step, a golden-ratio error estimate that prevents weakly damped modes from hiding (including fifth-order pairs), the third-order Laguerre A-stability correction of Theorem 6(3) in @Causley2016 (with L-stability proved through order six), and two published misprints in @Blanes2009 alongside the exact two-level energy dissipation of BDF2-SAV on oscillators.
  #v(2mm)
  #drawing("breather",placement:none,width:66%,caption:[An Akhmediev breather grows from an almost uniform train and recedes. The ring marks the largest computed modulus, #number("peak"), at the origin. Space and time are dimensionless.]) <fig-breather>
],guide:[
  #pagebreak()
  #part[Where to begin]
  If you have a periodic semilinear wave to compute, read @first and then @choice. The first runs a wave and shows what a tolerance promises. The other leads by two questions from a wave to a call and gathers all advice of the book in one table (@advice). It goes on to long runs, coupled fields, conserved energies, random forces and interrupted runs.

  If you want to know why, read @split. It says what a step has to follow, when a finer grid costs more, and when an error estimate can be deceived. @methods writes out every Lawson and exponential method with its coefficients, the proof of its order, its estimate and its author. Four dedicated chapters then develop the broader time-integration families in full: @stiff-imex covers dense and matrix-free linear operators, strong-stability-preserving Runge–Kutta, implicit midpoint and implicit–explicit schemes; @symplectic-energy covers symplectic splittings, Gauss–Legendre collocation, multi-symplectic box schemes and unconditionally energy-stable SAV, IEQ and Average Vector Field integrators; @lie-group covers matrix Lie-group, Magnus, commutator-free and Stiefel or Lagrangian-frame methods; and @high-order covers spectral deferred correction, arbitrary-precision Taylor integration, parallel-in-time Parareal and ParaExp, and Laguerre time stepping. @results holds what was measured on the forty periodic waves, first in one table (@findings). If these methods are new to you, read the first pages of @split before @choice, and the opening of @angles, which defines the number that the choice begins with. The proofs can wait.

  To run a different equation, try the nine checks in @models, or walk through the seven progressive hands-on studies in @tutorials. The reference at the end lists every public name, and @long-tables the long tables of coefficients. The web pages hold the same examples and numbers.

  #part[What this book proves and what it measures]
  A proposition, a lemma or a theorem is proved where it stands. Those on the order of a method hold for every smooth equation, in the limit of short steps. Most of the others treat one wave under one force, which isolates one effect. A result is called _computed_ when it follows from the equations of a step without a run, and _measured_ when a run was compared with an exact solution or with a much finer computation. No theorem here covers a nonlinear wave followed with steps of varying length. The advice on methods therefore rests on measurements, and the theorems explain them.

  #block(breakable:false)[
    #part[Notation]
    The letter U stands for the unit of a field. The variables of the examples are dimensionless.

    #notation()
  ]
])

= How high does the crest grow? <first>

A train of waves of almost equal height does not stay so. A slight modulation can grow until one wave rises far above the others, and then the train returns to its former shape. The envelope $ψ$ of such a train obeys the focusing Schrödinger equation
$ i ψ_t + 1/2 ψ_(x x) + abs(ψ)^2 ψ = 0, $ <nls>
in units in which the undisturbed envelope has modulus one. Among all ripples on this background the one with the wavenumber $sqrt(2)$ grows fastest, like $e^t$. The breather of @Akhmediev1986 follows this ripple to the end. Its crest reaches $1+sqrt(2)$ at time zero (@fig-breather). Can a computation that starts from the small ripple find this height?

== Why not simply take short steps? <why>

On the #number("classicalPoints") points of our first grid the shortest wave turns with the frequency $k^2\/2 = #number("classicalFrequency")$, although it carries almost nothing. The classical method of Runge and Kutta #cite(<Hairer1993a>, supplement:[p. 138], form:"normal") amplifies a free wave that turns by more than $2 sqrt(2)$ in a step. To follow the breather from $t=-5$ to $t=5$ it therefore needs at least #number("classicalLeast") steps. With #number("classicalFew") steps the computation breaks up, and with #number("classicalEnough") its largest error is #number("classicalError"). On a grid twice as fine all these numbers of steps are four times larger. The breather itself does not ask for them.

A remark of @Lawson1967 removes this burden. Write the equation as
$ u' = L u + N(u), $
where $L$ turns each mode by itself and $N$ holds the rest, which acts on the modes as a _force_. Without the force a step of length $h$ multiplies $u$ by $e^(h L)$. This is exact, however fast the modes turn. The simplest method of this kind adds the effect of the force at the start of the step,
$ u(t+h) ≈ e^(h L) (u(t) + h N(u(t))). $ <simplest>
On the breather the fast empty modes no longer limit the step. The change of the force does, and with it the accuracy that you want.

The methods of the library evaluate the force several times in a step and are far more accurate. They form two families. The _methods of Lawson_ let the whole computation turn with the free modes, as @simplest does. The _exponential methods_ #cite(<Hochbruck2010>, form:"normal") replace the force by a polynomial in time and integrate its effect exactly. The letters ETD in some of their names stand for exponential time differencing. Which family serves your wave better is the subject of @choice.

== Run a first wave <install>

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add(["WaveTimeSteppers", "FFTW"])
```

From then on start Julia with `julia --project=@WaterWaveLab` in any folder. The first program follows the breather from $t=-8$, when the ripple is still smaller than a thousandth, to its highest crest.

#example("first")

The state `u` holds the Fourier coefficients `fft(ψ)/n` of the envelope on `n` points. The library advances these numbers in time and leaves the rest to you: the grid, the boundaries, and the products of fields. The function `breather` is the exact wave of @check, which serves here for the start. The linear part $L$ multiplies the mode of wavenumber $k$ by $-i k^2\/2$. The function `cubic!` writes the force, the term $i abs(ψ)^2 ψ$, into `rate`. The call of #name("evolve!") replaces `u` by the state at the end of the interval, and its option `saveat` keeps copies at the times that you name. In Julia `im` is the imaginary unit, `cis(t)` is $e^(i t)$, `abs2(ψ)` is $abs(ψ)^2$, and dots or `@.` apply an operation to every entry.

*A wave of your own.* Change `n`, `period` and the two terms. With these coefficients a derivative in $x$ multiplies each mode by $i k$. The equation $u_t + 6 u u_x + u_(x x x) = 0$ of @Korteweg1895 (KdV), for example, has a real field $u$, of which half of the modes suffice. Use `rfft(v) ./ n` for the coefficients of a field `v` and `(2π / period) .* rfftfreq(n, n)` for the wavenumbers. The linear part is then `DiagonalLinear(im .* k .^ 3)`, and the rate squares the field on the grid before it transforms:

```julia
rate .= (-3im / n) .* k .* rfft(irfft(n .* u, n) .^ 2)
```

A start to try is the solitary wave $a sech^2 (x sqrt(a\/2))$, which travels at the speed $2 a$. Put a localised wave in the middle of the period. On an even number of points the highest mode has no derivative of odd order. Take an odd number, as for the trains of this book, or set the multipliers of this mode to zero.

== What does a tolerance promise? <tolerance>

The program names no time step, only the tolerance `rtol`. The method computes each step twice from the same evaluations of `cubic!`, by a _main formula_ and by a _companion_ of lower order. It takes the difference of the two results for the error. Let $u$ and $u^+$ be the values of an entry of the state before and after the step. The number
$ "err" = max abs("difference")/("atol" + "rtol" dot max(abs(u),abs(u^+))), $ <accept>
the largest over all entries, decides. The step counts if $"err"⩽1$. Otherwise it is repeated with a smaller length. Unless you say otherwise, `rtol` is #number("localTolerance"), and `atol` is one hundredth of `rtol` times the largest modulus among the coefficients at the start (@pair-scale adds what two coupled fields need). Coefficients smaller than `atol` may be wrong by their whole size. Give `atol` yourself when the field starts from zero.

The same number sets the length of the next step. For a method of order $p$ the length
$ h^* = 0.9 thin h thin "err"^(-1\/p) $ <next-length>
should just meet the tolerance. A new length has a price, because the exponentials of the linear part must be computed again. The library therefore keeps the length $h$ while $h^*$ is at most 5 per cent shorter and at most 20 per cent longer. For the same reason #cite(<Whalen2015>, supplement: [p. 583]) keep it while $h^*$ is at most 25 per cent longer, and never shorten it by less than 15 per cent.

All this limits the difference of two formulas in one step. The error of a run is another matter, and the next program measures it. It follows the breather from $t=-5$ to $t=5$ with three tolerances and two methods, the default `ETDRK43()`, an exponential method, and a method of Lawson. The option `observe` names a function that looks at each step. Here it compares the field with the exact wave and keeps the largest error. The result of a run tells the number of its calls to the force, `evaluations`. Nearly all the work of a large computation lies in these calls, so that their number is the price of a run in this book.

#example("breather")

The largest error follows the tolerance without being equal to it. With the default, on the left, it is eight to nine times the tolerance, and with the second method about once or less.

The price grows as the tolerance shrinks. In a name such as `ETDRK43` or `LawsonDP54` the digits are the orders of the two formulas. The difference of a pair of orders four and three shrinks like $h^4$ with the step $h$, so that a tolerance a hundred times smaller needs steps $100^(1\/4) ≈ 3.2$ times shorter. The first column of calls confirms it. For orders five and four the factor would be $100^(1\/5) ≈ 2.5$, but the second column grows only about twofold. The second method predicts a slow force from its earlier values, and does so for the modes that turn little within a step (@past). As the steps shrink, more modes join them.

On this wave the second method is more accurate and costs two to six times less. The classical method, with its #number("classicalCalls") calls for the error #number("classicalError"), is dearer than the second one as well. It is cheaper than the default at so small an error, but only on this coarse grid. On twice as many points it needs four times the calls, while the numbers above stay the same. The default is seldom the cheapest method. @choice shows how to find a better one, and why the library keeps this default.

When no exact solution is at hand, repeat the run with a tolerance ten times smaller, and then once more. If the changes of the result shrink with the tolerance, the first change estimates the error of the first run. One danger remains. A force that oscillates by itself can take the same value at every evaluation, and then both formulas agree on a wrong answer. If your force has a period of its own, keep the steps well below it with the option `max_step`.

== Check the entire field <check>

The height of the crest is a weak test. A crest of the right height can stand at the wrong place, and a wrong phase leaves every height unchanged. The second program therefore compares the complex fields. With $c=cos(sqrt(2) x)\/sqrt(2)$ the exact wave is
$ ψ(x,t) = e^(i t) (c+i sinh t)/(c-cosh t). $ <exact>
It is Equation (11) of #cite(<Akhmediev1986>, supplement:[p. 1090]) with $x_0=0$, multiplied by $i$ and by the factor $e^(i t)$ that their page 1089 splits off. At the origin $c=1\/sqrt(2)$ and $abs(ψ) = 1\/(sqrt(2)-1) = 1+sqrt(2)$. Long before and long after this moment the modulus tends to one everywhere.

The grid adds an error of its own. On $n$ points the waves of index $j$ and $j-n$ take the same values, so that the grid cannot tell them apart. Let $j_"max"$ be the largest index in the field. The cubic term multiplies three waves and creates indices up to $3 j_"max"$. The largest of them appears as $3 j_"max" - n$, a false contribution called aliasing, unless this number lies beyond $-j_"max"$, that is, unless $n > 4 j_"max"$. The breather is forgiving. At its crest the last coefficients on 64 points are about $10^(-12)$, and on 128 points the program prints the same errors up to the last digit. They come from the steps and not from the grid. When the last coefficients of your own wave are not small, double $n$, or compute the products on more than twice as many points and drop the additional modes.

#pagebreak()
#include "theory.typ"
#pagebreak()
#include "methods.typ"
#pagebreak()
#include "stiff_imex.typ"
#pagebreak()
#include "symplectic_energy.typ"
#pagebreak()
#include "lie_group.typ"
#pagebreak()
#include "high_order.typ"
#pagebreak()
#include "choice.typ"
#pagebreak()
#include "results.typ"
#pagebreak()
#include "models.typ"
#pagebreak()
#include "coefficients.typ"
#pagebreak()
#include "tutorials.typ"
#pagebreak()
= Function reference <reference>

The names below link the examples and discussion to Julia help. Type `?evolve!` at the Julia prompt after `using WaveTimeSteppers` for a complete example.
In method names such as `LawsonDP54` the final two digits give the orders of the main formula and its companion. In the laws of the step control $"err"_n$ denotes the number of @accept in step $n$, and $p$ the power of @step-control, which for the pairs of the library is the order of the method.

#reference()

// These author and year citations already appear in the Julia help summaries.
#for key in (<Lawson1967>, <Bogacki1989>, <Dormand1980>, <Tsitouras2011>,
             <Cash1990>, <Verner1978>, <Eichwald2013>, <Krogstad2005>,
             <Lovisetto2022>, <Cox2002>, <Ding2017a>, <Hochbruck2005>,
             <Hochbruck2010>, <Kassam2005>, <Ketcheson2019>, <Ranocha2020>,
             <Ranocha2020a>, <Gustafsson1988>, <Hairer1993a>, <Hairer1996>,
             <Whalen2015>, <Soderlind2002>, <Soderlind2003>, <Soderlind2006>,
             <Balac2013a>, <Jentzen2009>, <Korteweg1895>) {
  cite(key, form:none)
}

#pagebreak()
#show bibliography: set par(justify:false,leading:0.72em, spacing:1.7em)
#show link: it => box(it)
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:[Works cited])
