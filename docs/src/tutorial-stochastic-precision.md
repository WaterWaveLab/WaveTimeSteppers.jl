<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Mastering white-noise statistics, extended precision and custom loops

Validate stochastic wave simulations under `WhiteNoise`, escalate smoothly across `Float32`, `Float64` and `Double64` when rounding hits a ceiling, and drive zero-allocation custom stepping loops.

## The decision and hand prediction

Production wave studies often push beyond default deterministic runs in three directions at once: adding stochastic forcing where no adaptive error tolerance exists, tightening accuracy until floating-point roundoff stalls convergence, and embedding a time stepper inside a larger simulation loop without heap allocations. You need concrete validation rules for each regime and reliable guardrails when an assumption is violated.

Three hand predictions anchor the measurements before running code. First, for the linear complex mode `du = (−0.5 − 2i) u dt + dW` starting from `u(0) = 0`, exact linear transition covariance ([Gardiner2004](@cite), pp. 106 to 107; [Jentzen2009](@cite), p. 653) gives `⟨|u(t)|²⟩ = 1 − exp(−t)` independent of the oscillation frequency `2` and exact at every fixed step `h > 0` when `N = 0` (see [random](@manual) and [half-kick](@manual)). Because `|u(t)|²` is exponentially distributed, an ensemble of `4,096` independent realizations has theoretical standard error `(1 − exp(−t)) / √4096 = (1 − exp(−t)) / 64`. Second, on the nonlinearly forced mode `u' = 3i u + u² cos(t)` from `u(0) = 1`, changing variable to `v = 1/u` yields the exact solution `u(t) = 1 / ((1 − 3i/8) exp(−3it) + (3i cos t + sin t)/8)`. With the fifth-order pair [`ETDRK54`](@ref), single precision (`Float32`, `eps ≈ 1.19 × 10⁻⁷`) must hit a rounding ceiling near `10⁻⁶`, double precision (`Float64`, `eps ≈ 2.22 × 10⁻¹⁶`) must flatten near `10⁻¹⁵` to `10⁻¹⁴` once `h ⩽ 1/256`, and `Double64` (`eps ≈ 4.93 × 10⁻³²`) must sustain slope `5` straight down past `10⁻¹⁶` (see [digits](@manual) and [exponential-fifth](@manual)). Third, a preallocated [`TimeStepper`](@ref) stores all stage buffers up front, so calling [`step!`](@ref) after one warmup step must allocate zero bytes (see [loop](@manual) and [memory](@manual)). All five steps below share one Julia session using `WaveTimeSteppers`, `DoubleFloats`, `Random` and `Printf` (start Julia as on [the first page](index.md) and run `using Pkg; Pkg.add("DoubleFloats")` once in `@WaterWaveLab` for the extended-precision steps; the complete script is `docs/examples/tut_stochastic_precision.jl`).

## Step 1: Verify exact linear white-noise statistics at a coarse step

Construct the damped oscillating mode with [`SemilinearProblem`](@ref), [`DiagonalLinear`](@ref) and [`WhiteNoise`](@ref)`(1.0)`, then advance `4,096` independent realizations to `T = 4.0` using a deliberately coarse step `h = 0.25`, `saveat = [1.0, 2.0, 4.0]` and a fixed `Xoshiro(42)` generator. Internally, the library splits each step into two independent Gaussian kicks before and after the deterministic motion so that linear transition covariances stay exact for any step length and smooth nonlinear observables keep second-order weak accuracy ([Talay1990](@cite), Lemma 2, p. 486; symmetric splittings in [Leimkuhler2015](@cite); see [stochastic](@manual), [kicks](@manual) and [increments](@manual)). Reading `run.sample_times` and `run.samples` gives sample mean squares `0.63599`, `0.85902` and `0.99220` against exact values `0.63212`, `0.86466` and `0.98168`, with standardized residuals `+0.39`, `−0.42` and `+0.69`, all well inside `3` standard errors.

[tut_stochastic_precision-1](@example)

[The first three realisations start at zero and receive independent kicks. The symbols mark quarter-unit steps. A single path gives little indication of the mean square.](@drawing:noisy_paths)

## Step 2: Confront the precision ladder and the factored defect

Define the forced mode `u' = 3i u + u² cos(t)` once using an exact integer linear rate `DiagonalLinear(3im)`, then sweep [`ETDRK54`](@ref) over `h = 1/16, 1/32, 1/64, 1/128, 1/256, 1/512, 1/1024` across `Float32`, `Float64` and `Double64` by changing only the state element type (evaluating the `φ` functions of [Hochbruck2010](@cite) without small-argument cancellation, compare [Kassam2005](@cite); see [accuracy](@manual) and [functions](@manual)). Single precision stalls immediately around `3.07 × 10⁻⁷` to `2.97 × 10⁻⁶`, double precision tracks fifth order down to `h = 1/128` (`3.70 × 10⁻¹³`) before flattening near `2.14 × 10⁻¹⁴` and `2.37 × 10⁻¹⁵`, and `Double64` sustains an exact order of `5.00` straight down to `1.14 × 10⁻¹⁷` at `h = 1/1024`. Next, run one [`adaptive_step!`](@ref) of [`ETDRK54`](@ref) on a constant complex force in `Float32` and inspect `stepper.estimate`: because the fifth-order defect is evaluated in factored difference form, the estimate vanishes bit for bit (`0.0f0`) even in single precision (see [exponential-fifth](@manual)).

[tut_stochastic_precision-2](@example)

[Left: absolute error of ETDRK54() at t = 2 against step size h on u' = 3i u + u² cos(t) in Float32, Float64 and Double64, showing the rounding floors near 10⁻⁶ and 10⁻¹⁵ while Double64 falls at fifth order past 10⁻²⁴. Right: ensemble mean square ⟨|u(t)|²⟩ of 4,096 realizations under WhiteNoise at step h = 0.25 compared against the exact transition curve 1 − exp(−t) with ±2 standard-error shading.](@drawing:tut_stochastic_precision)

## Step 3: Trigger the stochastic guardrails deliberately

Stochastic differential equations forbid four shortcuts that are routine in deterministic runs, and the library refuses each one with a clear `ArgumentError` (see [stochastic](@manual)). Requesting adaptive stepping (`rtol = 1e-4` without `step`) fails because a Brownian increment invalidates local error estimation; wrapping a noisy problem in [`Relaxation`](@ref)`(`[`ETDRK4`](@ref)`())` fails because random forcing injects energy continuously; requesting `saveat = [0.1]` at step `h = 0.25` fails because intermediate states would require splitting an already drawn Brownian increment; and asking for backward time `(1.0, 0.0)` fails because Itô forcing acts forward in time only. Catching all four `ArgumentError` diagnostics confirms that no silent misconfiguration can slip through.

[tut_stochastic_precision-3](@example)

## Step 4: Run a zero-allocation loop and escalate to `Double64`

Allocate a [`TimeStepper`](@ref) once on a 128-mode weakly damped cubic diagonal problem and advance it manually with [`step!`](@ref) and [`current_time`](@ref) (see [loop](@manual) and [memory](@manual)). After a single warmup call, [`ETDRK43`](@ref), [`ETDRK54`](@ref) and [`LawsonDP54`](@ref) each execute [`step!`](@ref) with `0` bytes allocated on the heap, and the compensated clock lands on exact `t = 1.0` after twenty steps of `0.05`. Next, escalate the exact same `SemilinearProblem` from Step 2 to `Double64` at `rtol = Double64(1e-24)` by changing only the initial vector to `Complex{Double64}[1]` and selecting [`LawsonVerner`](@ref)`(9)` ([Lawson1967](@cite); [Verner1978](@cite), Table 8, p. 789) for tight-tolerance efficiency on an undamped mode (see [digits](@manual)). The adaptive run finishes in `706` steps with final error `2.28 × 10⁻²⁵`, four orders of magnitude below the `10⁻²¹` target.

[tut_stochastic_precision-4](@example)

## Step 5: Reverse deterministic time, couple noisy fields and check production rules

Deterministic equations remain freely reversible: advancing `u' = −2i u + i|u|²u` from `u(0) = 1` over `(0.0, 2.0)` and immediately back over `(2.0, 0.0)` with [`ETDRK54`](@ref) at `rtol = 1e-11` recovers `u(0) = 1` to `1.27 × 10⁻¹³`. Returning to stochastic forcing on a two-field wave pair ([Zakharov1968](@cite); [Craig1993](@cite)), apply [`PairLinear`](@ref)`(0, 1, −1, 0)` with [`WhiteNoise`](@ref)`(0, 1.0)` so that only the potential equation receives noise; the exact split pair covariance transfers fluctuations cleanly into the elevation field, yielding `⟨|η(2)|²⟩ = 1.1928` against the exact `1 − sin(4)/4 = 1.1892` and `⟨|ψ(2)|²⟩ = 0.8240` against `1 + sin(4)/4 = 0.8108` (see [pair-kicks](@manual)).

Before launching production stochastic, extended-precision or custom-loop simulations, verify four safeguards in order: set the noise amplitude to zero on every undamped `k = 0` mode so the spatial mean does not undergo unbounded Brownian drift; check both linear action balance (`2 Σ γ_k ⟨|u_k|²⟩ = Σ σ_k²`) and nonlinear transfer observables while halving `step` until neither shifts beyond sampling error; build all problem constants and linear rates in the state's floating-point type `T` (or exact integers) so precision escalation requires changing only the state array; and verify zero heap allocations and zero scalar indexing inside `nonlinear!` before transferring state arrays to a graphics card. Download the precision-ladder and ensemble-variance datasets in [Stochastic and precision CSV](@data:tut_stochastic_precision).

[tut_stochastic_precision-5](@example)

[Return to the single noisy mode in Step 1. The bars use the first n realisations at time four. Circles show the exact exponential probabilities for bins of width 0.25. The last bin includes every squared amplitude of four or more.](@animation:ensemble_law)
