<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Catching deceived error estimates and hidden fast damping

Test adaptive exponential pairs on fast weak damping, driven harmonics, and rotating forcing, discover where endpoint-reusing estimates turn blind, and apply reliable recovery guardrails.

## The decision and hand prediction

Adaptive time stepping promises that tightening `rtol` shrinks the final error, yet an error estimate compares only a few evaluations of `N` per step and can miss errors shared by both formulas (compare the quadrature null-rule analysis of [Lyness1983](@cite) and [Berntsen1991](@cite), and robust exponential pairs in [Zoto2023](@cite)). Before choosing the cheaper endpoint-reusing pairs [`DingKang43`](@ref) ([Cox2002](@cite); [Ding2017a](@cite); compare [Whalen2015](@cite)) or [`ETDRK54FSAL`](@ref) (whose classical limit belongs to [Balac2013a](@cite)) on a rapidly oscillating wave with weak damping or external forcing, you want to decide when their error estimates can be trusted and how to guard against silent failure.

Take the fast weakly damped mode `u′ = 200iu − 0.01u` from `u(0) = 1` to `T = 20`, whose exact solution `exp((200i − 0.01)t)` decays to amplitude `exp(−0.2) ≈ 0.818731`, losing `18.13%` of its height. Moving the linear damping `−0.01` inside [`DiagonalLinear`](@ref) leaves `N = 0` and predicts machine accuracy in a single step; leaving `−0.01u` in `N` forces an exponential pair to integrate a force rotating at frequency `200`. All five steps below use only `WaveTimeSteppers` and the standard library `Printf`, with zero external packages, and share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_hidden.jl`).

## Step 1: Hand prediction and exact linear baseline

Place both frequency and damping inside `DiagonalLinear([-0.01 + 200.0im])` and run [`evolve!`](@ref) to `T = 20`. Because every exponential method integrates the linear part exactly, the baseline reaches `t = 20` in one accepted step (`6` evaluations) with zero relative error (verified below `10⁻¹³`). See [tolerance](@manual) and [faith](@manual).

[tut_hidden-1](@example)

[The first turn takes only about 0.0314 time units. The two components look almost undamped on this scale, yet the mode loses more than eighteen per cent of its amplitude by time twenty.](@drawing:fast_turn)

## Step 2: Confront four exponential pairs on hidden fast damping

Leave `−0.01u` inside `N` while keeping `200i` in `L`, and run [`DingKang43`](@ref), [`ETDRK43`](@ref), [`ETDRK54FSAL`](@ref), and [`ETDRK54`](@ref) at `rtol = 1e-6`. Because `DingKang43()` ([Ding2017a](@cite), Table 4, p. 8) compares two forces evaluated at the same endpoint `t + h`, its error estimate is `O((hμ)²)` and misses almost the entire `18.13%` damping (`|u(20)| = 0.999861`, relative error `2.21 × 10⁻¹` in just `35` evaluations; see [estimate](@manual) and [blind-end](@manual)). Placing an interior stage at half the golden ratio `(1 + √5)/4` allows `ETDRK43()` ([Cox2002](@cite)) to see the damping (`9.18 × 10⁻⁴` error in `13,624` evaluations; see [golden](@manual) and [hidden](@manual)), while `ETDRK54FSAL()` reaches `3.98 × 10⁻³` and `ETDRK54()` reaches `4.25 × 10⁻⁷`. At still faster oscillation (`ω = 10⁴`, one step `h = 1`), any pair built solely from `φ_m(z)` fades like `O(1/|ωh|)` ([fade](@manual)), dropping `ETDRK43()` to `|est| = 8.22 × 10⁻⁷` (where the library relies on the parabola-residual watch of [trace](@manual), [whole-turns](@manual), and [warning](@manual)), whereas `ETDRK54()` remains directly sensitive at `|est| = 2.03 × 10⁻²` because its leading multiplier satisfies `H(iy) → 6` ([exponential-fifth](@manual)).

[tut_hidden-2](@example)

[Each point ends a fresh run from the same initial state. The solid curve includes damping in the linear part. The shaded gap shows how much decay DingKang43 misses when the force carries the damping.](@animation:missed_decay)

## Step 3: Controlled breakdown on three exact blind spots

Three concrete failure modes separate library guardrails from silent estimator blindness. First, passing an explicit time-dependent force `u′ = −u + cos(t)` to `DingKang43()` triggers an immediate `ArgumentError` guardrail before the first adaptive step. Second, on the autonomous driven harmonic `a′ = ia`, `b′ = 8ib − 6ia²` from `(1, 1)` to `T = 5` (exact solution `a(t) = exp(it)`, `b(t) = exp(2it)`), `N` has no explicit time argument and bypasses the check, yet `DingKang43()` finishes at `rtol = 1e-9` with `0` rejected steps, a `50%` state relative error, and `|b − b_exact| = 0.707` ([blind-end](@manual)). Third, on the rotating force `u′ = iθu + exp(iθt)` (`u(0) = 1`, exact `(1 + t) exp(iθt)`) over one step `h = 1` with [`TimeStepper`](@ref) and [`adaptive_step!`](@ref), `ETDRK54FSAL()` hits exact blind spots at the first positive root `θ₁ ≈ 8.9868` of `tan(θ/2) = θ/2` (`|est| = 9.2 × 10⁻¹⁸` against true error `0.626`) and at four whole turns `θ = 8π ≈ 25.1327` (`|est| = 2.4 × 10⁻³⁵` against true error `1.000`), confirming [etd5-obstruction](@manual). By contrast, `ETDRK54()` reports large estimates (`53.36` at `θ₁` and `9.44` at `8π`), confirming [etd5-clear](@manual).

[tut_hidden-3](@example)

[Left: one-step error-to-estimate ratio for `u′ = iθu + exp(iθt)` (`h = 1`) against linear angle `θ`, contrasting the unbounded blind-spot spikes of `ETDRK54FSAL()` at `θ₁`, `θ₂`, `θ₃`, and `8π` against the bounded curve (`⩽ 0.50`) of `ETDRK54()`. Right: final relative error against `rtol` on the autonomous driven harmonic `a′ = ia`, `b′ = 8ib − 6ia²`, contrasting the blind plateau of `DingKang43()` against the linear convergence of `ETDRK43()` and `ETDRK54()`.](@drawing:tut_hidden)

## Step 4: Principled recovery across all three failures

Each breakdown has a direct recovery verified with assertions. For weak linear damping on a fast wave, moving `−0.01` into `DiagonalLinear` recovers machine precision in `6` evaluations, and when a rotating force cannot be moved into `L`, [`LawsonDP54`](@ref) ([Lawson1967](@cite); [Dormand1980](@cite)) turns with the free wave and achieves `4.35 × 10⁻¹⁰` error in only `32` evaluations (compared with `34,362` for `ETDRK54()`). On the autonomous driven harmonic at `rtol = 1e-9`, switching from `DingKang43()` to `ETDRK43()` or `ETDRK54()` drops the error to `4.07 × 10⁻¹⁰` (`2,956` evaluations) and `1.32 × 10⁻¹³` (`2,276` evaluations). On the rotating force starting from the blind trial `first_step = 1.0` at `rtol = 1e-8`, switching from `ETDRK54FSAL()` to `ETDRK54()` rejects the bad trial immediately and finishes with error `4.26 × 10⁻¹²` at `θ₁` and `1.73 × 10⁻¹¹` at `8π`.

[tut_hidden-4](@example)

## Step 5: Boundary exercise and real-problem trust checklist

Non-vanishing on every single rotating exponential `exp(iνt)` ([etd5-clear](@manual)) does not prevent cancellation between superposed forces. For the real cosine `u′ = cos(x₀t)` (`L = 0`, `u(0) = 1`, exact `1 + sin(x₀)/x₀`) at `x₀ ≈ 15.308216` (forcing period `2π/x₀ ≈ 0.410`), the real part of `exp(ic₇x₀) − P` crosses zero: a single step `h = 1` with `ETDRK54()` suffers error `0.1021` while its estimate drops to `8.0 × 10⁻¹⁵`. Capping `max_step = 0.2`, well below the forcing period, eliminates the blind resonance and restores accuracy to `1.35 × 10⁻¹⁴` in `147` steps (`1,036` evaluations).

[tut_hidden-5](@example)

Before relying on any adaptive simulation of an oscillatory wave problem, apply four checks: first, place every linear damping and dispersion term inside `L` (or use `LawsonDP54()` when `N` itself turns with the wave); second, cap `max_step` well below the period of any explicit external forcing; third, never accept a result from `DingKang43()` or `ETDRK54FSAL()` without checking it against `ETDRK43()` or `ETDRK54()`; and fourth, repeat critical production runs at `rtol / 10` to confirm that changes shrink proportionally to the tolerance ([tolerance](@manual)). Download the measured curves behind the figure in [Estimator sweep CSV](@data:tut_hidden).
