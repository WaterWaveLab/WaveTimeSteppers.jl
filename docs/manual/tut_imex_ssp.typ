// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
== Tutorial 5: Choosing a step for a front, a stiff balance and a wave <tutorial-imex-ssp>
#import "/WaterWaveDocs/manual.typ": name, example, drawing, animation

What must a step preserve? A front should leave no negative mass behind. A rapidly damped mode must still follow a moving equilibrium. A wave should arrive with the right amplitude and phase. We shall test each property separately. All quantities are dimensionless.

*Step 1. Predict what survives a step.* Put one unit of mass in the first of eight cells on a ring. With unit speed and cell width, the upwind rate is $u'_j=u_(j-1)-u_j$. Forward Euler gives $(1-h)u_j+h u_(j-1)$. At $h=1$ the pulse moves one cell. A longer Euler step leaves a negative value behind.

A strong-stability-preserving (SSP) method combines forward Euler updates with nonnegative weights summing to one #cite(<Gottlieb2001>, form:"normal", supplement:[Lemma~2.1]). If the Euler limit is $h_"FE"$, the guarantee holds for $0 ⩽ h ⩽ C h_"FE"$ (@ssp-methods). The method #name("SSPRK33") of #cite(<Shu1988a>, supplement:[Eq.~(2.18)]) has $C=1$. The ten stages of #name("SSPRK104") give $C=6$ #cite(<Ketcheson2008>, form:"normal", supplement:[Pseudocode~3]) #cite(<Ketcheson2009>, form:"normal", supplement:[Section~6.4]). At $h=1$ even #name("ClassicalRK4") #cite(<Hairer1993a>, form:"normal", supplement:[Table~1.2]) leaves every cell nonnegative. All three methods conserve mass.

#drawing("pulse_cells", placement:none, width:98%, caption:[A unit pulse spreads to the right in one SSPRK104 step of length one. Adding the eight cell masses still gives one.]) <fig-pulse_cells>

Now let two cells exchange mass at rate $500$ in each direction. Their sum stays at one while their difference decays as $e^(-1000t)$. The shifted solve $(I-α A)u=b$ thus keeps the sum of $b$ and divides its difference by $1+1000α$. Use this formula in #name("OperatorLinear") to check #name("MatrixLinear") (@matrix-operator-linear). After eight steps of length $1\/16$ the two answers agree within $10^(-12)$ for both implicit–explicit methods, #name("IMEXARS443") of #cite(<Ascher1997>) and #name("IMEXSBDF")`(4)` of #cite(<Ascher1995>).

#block(breakable:false)[
#example("tut_imex_ssp-1")
]

#block(breakable:false)[
*Step 2. Separate rapid decay from tracking a moving equilibrium.* In the Prothero–Robinson equation $u'=-κ(u-cos t)-sin t$ with $u(0)=1$ #cite(<Hairer1996>, form:"normal", supplement:[Eq.~(15.1), p.~225]), the difference $u-cos t$ starts at zero and decays at rate $κ$. Thus $u(t)=cos t$. Put $-κ u$ in the linear part and evaluate $κ cos t-sin t$ explicitly. This force is available even beyond the step, where #name("LaguerreStep") samples it #cite(<Deeb2026Laguerre>, form:"normal") (@laguerre-methods).

Measure the absolute error $e(h)$ at $t=1$ and form the slope $log_2 (e(1\/16)\/e(1\/32))$. At $κ=1000$, #name("IMEXARS222") and `IMEXARS443()` give $1.17$ and $1.15$, while `IMEXSBDF(4)` gives $4.11$. The slope for `LaguerreStep(4)` changes from $5.07$ to $5.04$ as $κ$ rises to $10^6$. We see no loss of fourth-order accuracy here. Two step sizes cannot establish a general order of five.

Switch off the force and measure the second step to get past the starter of #name("IMEXCNAB").

#example("tut_imex_ssp-2")
]

Set $z=-1000h$. The CNAB multiplier $(1+z\/2)\/(1-z\/2)$ tends to $-1$ as the damping grows. At $h=1\/16$ it retains most of the transient with reversed sign ($-0.937984$). The L-stable ARS443 gives $-0.037557$ and tends to zero in the stiff limit (@imex-rk, @ars-decay and @imex-multistep). Strong damping alone cannot predict the error on the forced solution.

*Step 3. Catch three failures.* Increase the pulse step to $1.5$. Write $S$ for a shift by one cell. In the classical fourth-order polynomial applied to $h(S-I)$, the coefficient of $S^3$ is $h^3 (1-h)\/6$. The fourth cell therefore falls to $-0.28125$. The minimum for `SSPRK104()` is $0.000742$, and the method still preserves nonnegativity at $h=6$.

Now take a free wave $u'=i ω u$. Its exact gain is one. Let $x_1$ be the smallest zero of $L_3$. The stiff-decay choice $β^2=x_1=1\/γ$ in #cite(<Causley2016>, supplement:[Theorem~6(3), p.~1642]) gives $abs(R_3 (i\/5)) approx 1.00216173$. This gain above one rules out A-stability and hence the stated L-stability (@laguerre-correction). The internal function `laguerre_zeros` serves only to reproduce this choice.

Finally, #name("ETDRK43") needs exponential and $φ$ functions #cite(<Cox2002>, form:"normal"). A shifted matrix solve alone cannot supply them. The constructor raises `ArgumentError` and lists methods that accept the matrix.

#example("tut_imex_ssp-3")

#animation("pulse_sign", placement:none, width:98%, caption:[Each trial starts with the same unit pulse and takes one step. As the step grows past one, classical RK4 drives the fourth cell below zero while conserving total mass. All eight SSPRK104 values remain nonnegative. (Animated on the online tutorial page.)]) <fig-pulse_sign>

*Step 4. Recover stability and check the phase.* Both defaults use the second smallest zero for $1\/γ$ #cite(<Deeb2026Laguerre>, form:"normal", supplement:[Remark~5.2 for $L_3$]). At $ω h=1\/5$ the gains are $0.99995928$ for $L_3$ and $0.99999741$ for $L_4$ (@fig-tut_imex_ssp). The proof in @laguerre-filters covers every frequency.

#drawing("tut_imex_ssp", placement:none, width:98%, caption:[The left panel shows errors at time one for $κ=1000$. On the right, the smallest zero of $L_3$ amplifies the wave at $ω h=0.2$. Both defaults damp it slightly. The ticks show gain $G$ on a scale proportional to $op("asinh")((G-1)\/10^(-5))$ to magnify departures from one.]) <fig-tut_imex_ssp>

The wave $u'=i abs(u)^2 u$ keeps unit amplitude from $u(0)=1$, so $u(t)=e^(i t)$. An exact #name("ImplicitMidpoint") solve preserves $abs(u)^2$ #cite(<Hairer2002>, form:"normal", supplement:[Theorem~IV.2.1]) (@implicit-midpoint). At $m=(u^+ + u)\/2$ the change is $2h Re (overline(m) i abs(m)^2 m)=0$. The drift stays below $10^(-12)$ at every step. A phase error remains. Doubling the step count from $128$ to $256$ cuts the error at $t=8$ from $1.038 times 10^(-2)$ to $2.602 times 10^(-3)$.

#example("tut_imex_ssp-4")

#block(breakable:false)[
*Step 5. Restart one step from the finish.* Pause the stiff cosine run after $31$ of $32$ equal steps. Save the #name("EvolutionRestart") in `run.restart` and pass it back to #name("evolve!") with the same problem. The resumed solution matches the uninterrupted one bit for bit. Keeping only the state and time forces `IMEXSBDF(4)` to start again with ARS443. Even with just one step left, the error rises from #box[$5.645 times 10^(-7)$] to #box[$8.042 times 10^(-3)$].

#example("tut_imex_ssp-5")

For a front, establish the Euler limit for the full spatial rate and respect the SSP bound. For stiff forcing, halve the step and check the quantity you want to predict. Keep the step fixed and save the history within each multistep run. For waves, test gain and phase over the frequencies present. Compare the work needed to reach the same error.
]
