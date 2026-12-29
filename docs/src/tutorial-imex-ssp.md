<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Choosing a step for a front, a stiff balance and a wave

Choose a time step by testing whether it keeps cell values nonnegative, resolves a moving equilibrium and carries a wave with the right amplitude and phase.

## The decision and hand prediction

A pulse travels to the right around eight cells. Take the cell width and speed as units, put one unit of mass in the first cell and leave the others empty. The upwind rate is `u′ⱼ = uⱼ₋₁ − uⱼ` with cyclic indices. Forward Euler gives `(1 − h)uⱼ + h uⱼ₋₁`. At `h = 1` it shifts the pulse by one cell. A longer Euler step leaves a negative value behind.

Run the five blocks in order in one Julia session. From the package root, the command `julia --startup-file=no -O1 --project=. docs/examples/tut_imex_ssp.jl` runs all the checks with `WaveTimeSteppers` and the standard library `Printf`. All variables are dimensionless. The complete derivation and program appear in [tutorial-imex-ssp](@manual).

## Step 1: Predict what survives a step

A strong-stability-preserving (SSP) method builds stages from convex combinations of forward Euler updates ([Gottlieb2001](@cite), Lemma 2.1). If the Euler limit is `h_FE`, the guarantee extends to `0 ⩽ h ⩽ C h_FE`. The method [`SSPRK33`](@ref) of [Shu1988a](@cite) has `C = 1`. The ten stages of [`SSPRK104`](@ref) give `C = 6` ([Ketcheson2008](@cite), Pseudocode 3, and [Ketcheson2009](@cite), Section 6.4). At `h = 1` even [`ClassicalRK4`](@ref) ([Hairer1993a](@cite), Table 1.2) keeps every cell nonnegative. All three conserve mass. See [ssp-methods](@manual).

[A unit pulse spreads to the right in one SSPRK104 step of length one. Adding the eight cell masses still gives one.](@drawing:pulse_cells)

Now exchange mass between two cells at rate `500` in each direction. Their sum stays at one and their difference decays as `exp(−1000t)`. A shifted solve `(I − αA)u = b` keeps the sum of `b` and divides its difference by `1 + 1000α`. This gives an independent way to check [`MatrixLinear`](@ref) against [`OperatorLinear`](@ref). After eight steps of length `1/16`, both representations agree within `10⁻¹²` for the implicit–explicit (IMEX) methods [`IMEXARS443`](@ref) of [Ascher1997](@cite) and [`IMEXSBDF`](@ref)`(4)` of [Ascher1995](@cite). See [matrix-operator-linear](@manual).

[tut_imex_ssp-1](@example)

## Step 2: Separate rapid decay from tracking a moving equilibrium

Take the Prothero–Robinson test equation `u′ = −κ(u − cos t) − sin t` with `u(0) = 1` ([Hairer1996](@cite), Eq. (15.1), p. 225). The difference `u − cos t` starts at zero and decays at rate `κ`, so the exact solution is `cos t`. Put `−κu` in the linear part and evaluate `κ cos t − sin t` explicitly. This force is available even beyond the step, where [`LaguerreStep`](@ref) samples it ([Deeb2026Laguerre](@cite) and [laguerre-methods](@manual)).

Compare absolute errors `e(h)` at `t = 1` using `log₂(e(1/16) / e(1/32))`. At `κ = 1000`, [`IMEXARS222`](@ref) and `IMEXARS443()` give slopes `1.17` and `1.15`, while `IMEXSBDF(4)` gives `4.11`. The slope for `LaguerreStep(4)` changes from `5.07` to `5.04` as `κ` rises to `10⁶`. This experiment shows no loss of fourth-order accuracy for the Laguerre step. Two step sizes cannot establish a general order of five.

Switch off the force and measure the second step to get past the starter of [`IMEXCNAB`](@ref).

[tut_imex_ssp-2](@example)

Set `z = −1000h`. The CNAB multiplier `(1 + z/2)/(1 − z/2)` tends to `−1` as the damping grows. At `h = 1/16` it retains most of the transient with reversed sign (`−0.937984`). The L-stable ARS443 gives `−0.037557` and tends to zero in the stiff limit. Strong damping alone cannot predict the error on the forced solution. See [imex-rk](@manual), [ars-decay](@manual) and [imex-multistep](@manual).

## Step 3: Catch three failures

Increase the pulse step to `1.5`. Write `S` for a shift by one cell. In the classical fourth-order polynomial applied to `h(S − I)`, the coefficient of `S³` is `h³(1 − h)/6`. The fourth cell therefore falls to `−0.28125`. The minimum for `SSPRK104()` is `0.000742`, and the method still preserves nonnegativity at `h = 6`.

Next take a free wave `u′ = iωu`. Its exact gain is one. Let `x₁` be the smallest zero of `L₃`. The stiff-decay choice `β² = x₁ = 1/γ` in [Causley2016](@cite), Theorem 6(3), p. 1642, gives `|R₃(i/5)| = 1.00216173` to the digits shown. This single gain above one rules out A-stability and hence the stated L-stability. The internal helper `laguerre_zeros` serves only to reproduce this choice. See the proof in [laguerre-correction](@manual).

Finally, [`ETDRK43`](@ref) needs exponential and `φ` functions ([Cox2002](@cite)). A shifted matrix solve alone cannot supply them. The constructor raises `ArgumentError` and lists methods that accept the matrix.

[tut_imex_ssp-3](@example)

[Each trial starts with the same unit pulse and takes one step. As the step grows past one, classical RK4 drives the fourth cell below zero while conserving total mass. All eight SSPRK104 values remain nonnegative.](@animation:pulse_sign)

## Step 4: Recover stability and check the phase

Both defaults set `γ` to the reciprocal of the second smallest zero. The correction for three modes also appears in the companion manuscript of [Deeb2026Laguerre](@cite), Remark 5.2. At `ωh = 1/5` the middle zero of `L₃` gives gain `0.99995928` and the second zero of `L₄` gives `0.99999741`. The proof in [laguerre-filters](@manual) covers all frequencies.

[The left panel compares absolute errors at time one for the cosine balance with κ = 1000. The right panel shows the gain G of a free wave. The smallest zero of L₃ amplifies the wave at ωh = 0.2. Both defaults damp it slightly. The ticks give G on a scale proportional to asinh((G − 1)/10⁻⁵) to resolve small departures from the dotted unit line.](@drawing:tut_imex_ssp)

For the nonlinear wave `u′ = i|u|²u` starting at one, the squared amplitude stays at one, so `u(t) = exp(it)`. With an exact solve, [`ImplicitMidpoint`](@ref) preserves this quadratic invariant ([Hairer2002](@cite) and [implicit-midpoint](@manual)). At the midpoint `m = (u⁺ + u)/2` the change is `2h Re(conj(m) i|m|²m) = 0`. The computed drift stays below `10⁻¹²` at every step. Doubling the step count from `128` to `256` cuts the error at `t = 8` from `1.038 × 10⁻²` to `2.602 × 10⁻³`. The amplitude check alone would miss the phase error.

[tut_imex_ssp-4](@example)

## Step 5: Restart one step from the finish

Pause the stiff cosine run after `31` of `32` equal steps. Save the [`EvolutionRestart`](@ref) in `run.restart` and pass it back to [`evolve!`](@ref) with the same problem. The resumed solution matches the uninterrupted one bit for bit. Keeping only the state and time forces `IMEXSBDF(4)` to start again with ARS443. Even with just one step left, the error rises from `5.645 × 10⁻⁷` to `8.042 × 10⁻³`.

[tut_imex_ssp-5](@example)

For a front, establish the Euler limit for the full spatial rate and respect the SSP bound. For stiff forcing, halve the step and check the quantity you want to predict. Keep the step fixed and save the history within each multistep run. For waves, test gain and phase over the frequencies present. Compare the work needed to reach the same error. Download the [measurements as CSV](@data:tut_imex_ssp).
