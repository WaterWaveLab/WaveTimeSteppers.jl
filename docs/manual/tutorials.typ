// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Guided tutorials <tutorials>

The seven tutorials in this chapter walk through complete time-integration decisions in `WaveTimeSteppers`. Each tutorial starts with a hand-checkable prediction, confronts intuition with numerical evidence, triggers a realistic failure mode so that a library guardrail or quantitative check catches it, recovers cleanly and closes with boundary checks and a production checklist. Every program matches its online page line for line and runs inside one shared Julia session.

== Tutorial 1: Choosing a method with the phase ratio <tutorial-phase>

Given a semilinear wave equation $dif u \/ dif t = L u + N(u, t)$ #cite(<Hochbruck2010>, form: "normal"), choosing between #name("LawsonDP54") #cite(<Lawson1967>, form: "normal") #cite(<Dormand1980>, form: "normal"), #name("ETDRK43") #cite(<Cox2002>, form: "normal"), #name("GeneralizedLawson")`(LawsonDP54(), 1)` #cite(<Krogstad2005>, form: "normal") and #name("ETDRK54") #cite(<Butcher1964>, form: "normal") #cite(<Celledoni2008>, form: "normal") hinges on the phase ratio $R = |N' - L N| \/ |N'|$ (@split, @angles and @ratio). Step 1 models a resonant three-wave triad with frequencies $ω = [1, 2, 3]$, following #cite(<Yang2021c>, supplement: [Eq. (27)]), predicts $R < 1$ and exact Manley–Rowe invariants $I_1 = 0.16$ and $I_2 = 0.09$, and confirms $R(10) = 0.1617$ with #name("phase_ratio") (@lawson-methods).

#example("tut_phase-1")

#drawing("triad_actions", placement:none, width:98%, caption:[The third mode gains exactly what each of the first two loses in squared amplitude. The two sums therefore stay constant even during the fastest exchange.]) <fig-triad_actions>

Step 2 confronts the resonant triad against a bound stiff-frequency mode $u' = (-100 - 100 i) u + e^(-i t) + 0.1 |u|^2 u$ whose phase ratio is $R approx 140.7 gt.eq.slant 1$. At `rtol = 1e-9`, #name("LawsonDP54") wins by more than elevenfold on the triad ($950$ against $10 thin 526$ evaluations), whereas #name("ETDRK54") wins by more than elevenfold on the bound mode ($3053$ against $34 thin 304$ evaluations; see @exponential-methods and @exponential-fifth).

#example("tut_phase-2")

#drawing("tut_phase",placement:none,width:98%,caption:[Left: final relative error against evaluations of $N$ on the bound stiff-frequency mode with phase ratio $140.7$ across tolerances from $10^(-3)$ to $10^(-10)$, showing `ETDRK54` ahead of `ETDRK43`, `GeneralizedLawson(LawsonDP54(), 1)` and `LawsonDP54`. Right: error at time one against equal step $h$ on the stiff balance equation $u' = -1000 (u - cos t) - sin t$, contrasting the breakdown of `LawsonRK4` against `ETDRK4`, `ETDRK54` and `GeneralizedLawson(LawsonDP54(), 1)`, with the dotted line marking $h = 0.05$.]) <fig-tut_phase>

Step 3 exposes two traps: on the stiff balance $u' = -1000 (u - cos t) - sin t$ (a model of the stiff regime analysed by @Hochbruck2005) at $h = 0.05$, #name("LawsonRK4") collapses to an error of $3.955$, while calling #name("phase_ratio") at $t = 0$ on a driven rest state either throws `ArgumentError` or returns $infinity$ instead of the mid-run value $R(1) = 3.363$ (@stiff and @calls-section).

#example("tut_phase-3")

Step 4 recovers the stiff balance to $4.54 × 10^(-10)$ with #name("ETDRK54") (using cancellation-free evaluation of the $φ$ functions; compare @Kassam2005) and to $8.02 × 10^(-3)$ with #name("GeneralizedLawson")`(LawsonDP54(), 1)` #cite(<Krogstad2005>, supplement: [Eqs. (58) and (59)], form: "normal"), and verifies fifth-order convergence ($p = 5.01$) on $u' = 3 i u + u^2 cos t$ (@past, @exponential-fifth and @accuracy).

#example("tut_phase-4")

Step 5 checks free-wave zero force (`phase_ratio == 0.0`) and the default method split between #name("NoLinear") and #name("DiagonalLinear")`(0)`. For production simulations, evaluate #name("phase_ratio") mid-run in `Float64`, test whether a $R gt.eq.slant 1$ wave is of Korteweg–de Vries type #cite(<Korteweg1895>, form: "normal") (@choice and @advice), place every linear damping and uniform current in $L$, and rank methods by `run.evaluations` at equal final error.

#example("tut_phase-5")

Try the same decision on the breather of @Akhmediev1986 from @first. Measure the phase ratio both as the crest grows and near its peak. Count force evaluations at equal error in the complex envelope, since taking the modulus discards the phase.

#animation("breather_focus", placement:none, width:98%, caption:[The breather grows from a small ripple, peaks at the centre and subsides. Shading measures the departure of the envelope modulus from the unit background. Matching the peak alone leaves the phase untested. (Animated on the online tutorial page.)]) <fig-breather_focus>

== Tutorial 2: Catching deceived error estimates and hidden fast damping <tutorial-hidden>

Adaptive error estimators compare only a few evaluations of $N$ per step and can turn blind to fast weak damping or resonant forcing #cite(<Lyness1983>, form: "normal") #cite(<Berntsen1991>, form: "normal") #cite(<Zoto2023>, form: "normal"). Step 1 places both frequency and damping of $u' = (200 i - 0.01) u$ inside #name("DiagonalLinear") and reaches $T = 20$ in one step to machine accuracy (@tolerance and @faith).

#example("tut_hidden-1")

#drawing("fast_turn", placement:none, width:98%, caption:[The first turn takes only about 0.0314 time units. The two components look almost undamped on this scale, yet the mode loses more than eighteen per cent of its amplitude by time twenty.]) <fig-fast_turn>

Step 2 leaves $-0.01 u$ inside $N$ and compares four exponential pairs at `rtol = 1e-6`. Endpoint-reusing #name("DingKang43") #cite(<Ding2017a>, supplement: [Table 4], form: "normal") (compare @Whalen2015) misses nearly the entire $18.13$ per cent decay ($2.21 × 10^(-1)$ error in $35$ evaluations; see @estimate and @blind-end), whereas the half-golden-ratio stage of #name("ETDRK43") #cite(<Cox2002>, form: "normal") and #name("ETDRK54") detects the damping (@golden, @hidden and @fade), with the parabola watch guarding very fast turns (@trace, @whole-turns and @warning).

#example("tut_hidden-2")

#animation("missed_decay", placement:none, width:98%, caption:[Each point ends a fresh run from the same initial state. The solid curve includes damping in the linear part. The shaded gap shows how much decay DingKang43 misses when the force carries the damping. (Animated on the online tutorial page.)]) <fig-missed_decay>

Step 3 triggers three concrete failure modes: the explicit-time `ArgumentError` guardrail on #name("DingKang43"), the autonomous driven harmonic where #name("DingKang43") finishes with $0$ rejected steps and $50$ per cent error, and the exact blind spots of #name("ETDRK54FSAL") (whose classical limit belongs to @Balac2013a) at $θ_1 approx 8.9868$ and $8 π$ on $u' = i θ u + e^(i θ t)$ (@etd5-obstruction), where #name("ETDRK54") stays alert (@etd5-clear).

#example("tut_hidden-3")

#drawing("tut_hidden",placement:none,width:98%,caption:[Left: one-step error-to-estimate ratio for $u' = i θ u + e^(i θ t)$ ($h = 1$) against linear angle $θ$, contrasting the unbounded blind-spot spikes of `ETDRK54FSAL()` at $θ_1$, $θ_2$, $θ_3$ and $8 π$ against the bounded curve ($lt.eq.slant 0.50$) of `ETDRK54()`. Right: final relative error against `rtol` on the autonomous driven harmonic $a' = i a$, $b' = 8 i b - 6 i a^2$, contrasting the blind plateau of `DingKang43()` against the linear convergence of `ETDRK43()` and `ETDRK54()`.]) <fig-tut_hidden>

Step 4 recovers all three cases cleanly: moving damping into $L$ (or choosing #name("LawsonDP54") for a rotating nonlinear force), switching from #name("DingKang43") to #name("ETDRK43") or #name("ETDRK54"), and rejecting the blind trial step with #name("ETDRK54").

#example("tut_hidden-4")

Step 5 shows that a real cosine $cos(x_0 t)$ at $x_0 approx 15.308216$ can cancel the two rotating exponentials inside a single `h = 1` step of #name("ETDRK54"), and recovers accuracy to $1.35 × 10^(-14)$ by capping `max_step = 0.2` below the forcing period. Always put linear damping in $L$, cap `max_step` below explicit forcing periods, cross-check endpoint-reusing pairs and repeat critical runs at `rtol / 10`.

#example("tut_hidden-5")

== Tutorial 3: Long, conservative and resumable runs <tutorial-longrun>

Long dispersive wave runs require mesh-independent cost, zero secular energy drift and bit-for-bit checkpoint restarts. Step 1 sets up the dealiased periodic Korteweg–de Vries equation $u_t + 6 u u_x + u_(x x x) = 0$ #cite(<Korteweg1895>, supplement: [Eq. (12), p. 428], form: "normal") on $n = 129$ points with exact three-halves padding #cite(<Shen2011>, form: "normal"), checks Parseval's energy $E(u)$ and integrates a solitary wave #cite(<Korteweg1895>, supplement: [Eq. (17), p. 429], form: "normal") to $T = 4.0$ with #name("ETDRK43") (@check).

#example("tut_longrun-1")

#drawing("soliton_modes", placement:none, width:98%, caption:[The pulse starts halfway along the periodic interval. Its Fourier coefficients decay rapidly even though the shortest waves turn fastest. Circles mark a subset of the samples.]) <fig-soliton_modes>

Step 2 confirms both theoretical predictions: refining $n = 65, 129, 257$ keeps #name("ETDRK43") ($2981$ calls) and #name("ETDRK54") ($4123$ calls) strictly flat while #name("LawsonDP54") climbs fourfold per doubling (@growth-theorem, @growth, @pays and @long; compare @Whalen2015 and @Ranocha2020b), and wrapping #name("ETDRK43") in #name("Relaxation") #cite(<Ketcheson2019>, form: "normal") #cite(<Ranocha2020>, form: "normal") #cite(<Ranocha2020a>, form: "normal") drops relative energy drift by ten orders of magnitude to roundoff while halving the secular field error #cite(<Hairer2002>, form: "normal") (@conservation, @relaxed and @relaxation-search).

#example("tut_longrun-2")

#animation("soliton_travel", placement:none, width:98%, caption:[The unrelaxed ETDRK43 solution travels twenty units by time ten. The two half crests at the ends then form a single crest across the periodic boundary. The energy comparison reveals changes too small to see here. (Animated on the online tutorial page.)]) <fig-soliton_travel>

#drawing("tut_longrun",placement:none,width:98%,caption:[Left: evaluations of $N$ on the dealiased periodic Korteweg–de Vries wave at `rtol = 1e-7` across odd grids $n = 65, 129$ and $257$, showing flat cost for `ETDRK43` and `ETDRK54` against the $n^2$ climb of `LawsonDP54`. Right: relative $L^2$ energy drift of the solitary wave over ten time units at `rtol = 1e-4` (with exact zero drifts plotted at the $10^(-16)$ logarithmic floor), where `Relaxation(ETDRK43)` lowers drift by ten orders of magnitude to double-precision roundoff.]) <fig-tut_longrun>

Step 3 triggers three deliberate guardrails: #name("Relaxation") refuses linear damping, resuming an #name("EvolutionRestart") against a mismatched `model` tag throws `ArgumentError` (@pause), and misprinted weights in #name("LawsonRungeKutta") are rejected immediately (@own-method).

#example("tut_longrun-3")

Step 4 combines an `observe` callback tracking energy drift and upper-third spectral tail amplitude with serialized #name("EvolutionRestart") resumption bit for bit and interior #name("interpolate!") evaluation (@pause and @between).

#example("tut_longrun-4")

Step 5 extends energy relaxation to a coupled two-field finite-depth water-wave pair #cite(<Zakharov1968>, form: "normal") #cite(<Craig1993>, form: "normal") via #name("PairLinear") (@two-fields) and builds a custom two-stage Heun–Euler #name("LawsonRungeKutta") pair verified by Butcher's order conditions #cite(<Hairer1993a>, supplement: [p. 153], form: "normal") (@own-method). Always pair odd grids with exact dealiasing, monitor energy and spectral tails inside `observe`, reserve #name("Relaxation") for undamped deterministic runs and tag problems with `model` before checkpointing.

#example("tut_longrun-5")

== Tutorial 4: Mastering white-noise statistics, extended precision and custom loops <tutorial-stochastic-precision>

Advanced wave studies combine white-noise forcing, precision escalation past double-precision roundoff and zero-allocation manual loops. This tutorial additionally uses the `DoubleFloats` package for quadruple-like precision (`using Pkg; Pkg.add("DoubleFloats")` in the `@WaterWaveLab` environment). Step 1 integrates $4096$ realizations of $dif u = (-0.5 - 2 i) u dif t + dif W$ at coarse step $h = 0.25$ with #name("WhiteNoise"), confirming that split half-kicks reproduce the exact linear covariance $1 - e^(-t)$ #cite(<Gardiner2004>, form: "normal") #cite(<Jentzen2009>, form: "normal") within $0.7$ standard errors while preserving second-order weak accuracy #cite(<Talay1990>, form: "normal") #cite(<Leimkuhler2015>, form: "normal") (@random, @half-kick, @stochastic, @kicks and @increments).

#example("tut_stochastic_precision-1")

#drawing("noisy_paths", placement:none, width:98%, caption:[The first three realisations start at zero and receive independent kicks. The symbols mark quarter-unit steps. A single path gives little indication of the mean square.]) <fig-noisy_paths>

Step 2 sweeps #name("ETDRK54") across `Float32`, `Float64` and `Double64` on $u' = 3 i u + u^2 cos t$ down to $h = 1\/1024$, revealing the single- and double-precision roundoff ceilings while `Double64` maintains exact fifth-order convergence to $1.14 × 10^(-17)$ (and @fig-tut_stochastic_precision continues the same sweep down to $h = 1\/16384$ past $10^(-24)$), and verifies that the factored fifth-order defect vanishes bit for bit on a constant force in `Float32` (@digits, @accuracy, @functions and @exponential-fifth; compare @Kassam2005 on small-argument cancellation).

#example("tut_stochastic_precision-2")

#drawing("tut_stochastic_precision",placement:none,width:98%,caption:[Left: absolute error of `ETDRK54()` at $t = 2$ against step size $h$ on $u' = 3 i u + u^2 cos t$ in `Float32`, `Float64` and `Double64`, showing the rounding floors near $10^(-6)$ and $10^(-15)$ while `Double64` falls at fifth order past $10^(-24)$. Right: ensemble mean square $chevron.l |u(t)|^2 chevron.r$ of $4096$ realizations under `WhiteNoise` at step $h = 0.25$ compared against the exact transition curve $1 - e^(-t)$ with $plus.minus 2$ standard-error shading.]) <fig-tut_stochastic_precision>

Step 3 triggers all four stochastic guardrails with `ArgumentError`: adaptive stepping under noise, wrapping noise in #name("Relaxation"), requesting off-grid `saveat` times and stepping backward in time (@stochastic).

#example("tut_stochastic_precision-3")

Step 4 verifies zero heap allocations per #name("step!") across #name("ETDRK43"), #name("ETDRK54") and #name("LawsonDP54") in a manual #name("TimeStepper") loop (@loop and @memory), then escalates the forced nonlinear mode to `Double64` with #name("LawsonVerner")`(9)` #cite(<Verner1978>, supplement: [p. 789], form: "normal") at `rtol = 1e-24` to reach error $2.28 × 10^(-25)$ (@digits).

#example("tut_stochastic_precision-4")

Step 5 verifies deterministic time reversal to $1.27 × 10^(-13)$ and coupled two-field stochastic forcing with #name("PairLinear") and #name("WhiteNoise")`(0, 1.0)` (@pair-kicks). In production runs, silence noise on undamped mean modes, check weak observables by halving `step`, type problem constants in the state's floating-point type and verify zero allocations before moving to a graphics card.

#example("tut_stochastic_precision-5")

#animation("ensemble_law", placement:none, width:98%, caption:[Return to the single noisy mode in Step 1. The bars use the first n realisations at time four. Circles show the exact exponential probabilities for bins of width 0.25. The last bin includes every squared amplitude of four or more. (Animated on the online tutorial page.)]) <fig-ensemble_law>

#include "tut_imex_ssp.typ"

#include "tut_geometric.typ"

#include "tut_lie_highorder.typ"
