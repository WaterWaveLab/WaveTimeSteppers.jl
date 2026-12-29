<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Long, conservative and resumable runs

Keep long dispersive wave simulations grid-independent, energy-conserving and bit-for-bit resumable by combining exponential pairs, Relaxation, observe, EvolutionRestart and PairLinear.

## The decision and hand prediction

You are integrating a nonlinear dispersive wave equation over many wave periods on a refined Fourier grid and need three guarantees at once: refining the mesh must not force a step-size penalty, discrete energy must not suffer secular drift, and an interrupted job must resume bit for bit without silent mismatches. Consider the periodic Korteweg–de Vries equation `u_t + 6 u u_x + u_xxx = 0` ([Korteweg1895](@cite), Eq. (12), p. 428) on an odd grid of `n` points with half-spectrum coefficients `u = rfft(v) / n`. By Parseval's identity on odd `n`, the spatial mean square equals `E(u) = |u[1]|² + 2 Σ_{j ⩾ 2} |u[j]|²`, and exact three-halves padding (`m > 3 (n ÷ 2)`, see [Shen2011](@cite)) removes quadratic aliasing so the semi-discrete equations conserve `E(u)` identically.

Before running a solver, theory fixes two quantitative predictions. First, by [growth-theorem](@manual) and [growth](@manual) (compare the energy-stability analysis of [Ranocha2020b](@cite) and the high-mode growth reported by [Whalen2015](@cite), p. 588), doubling `n` on a Korteweg–de Vries wave doubles `k_max`, multiplies the shortest-wave angle `θ = 3 h κ k_max²` by four and drives up [`LawsonDP54`](@ref) ([Lawson1967](@cite); [Dormand1980](@cite)) evaluations roughly fourfold, whereas exponential pairs such as [`ETDRK43`](@ref) ([Cox2002](@cite)) and [`ETDRK54`](@ref) remain independent of `n` once the wave is resolved (see [pays](@manual) and [long](@manual)). Second, an unrelaxed time stepper leaks a small fraction of `E(u)` on every step, shifting a solitary wave's speed and producing a secular phase error ([Hairer2002](@cite)), whereas [`Relaxation`](@ref) ([Ketcheson2019](@cite); [Ranocha2020](@cite); [Ranocha2020a](@cite)) projects each step back onto the initial energy surface while keeping full order (see [conservation](@manual) and [relaxed](@manual)). All five steps below share one Julia session using `WaveTimeSteppers`, `FFTW`, `Serialization` and `Printf` (start Julia as on [the first page](index.md); the complete program is `docs/examples/tut_longrun.jl`).

## Step 1: Dealiased baseline and Parseval check

Build the dealiased periodic Korteweg–de Vries problem on `n = 129` points over period `P = 40.0` with [`DiagonalLinear`](@ref)`(im .* k .^ 3)` and exact `3/2`-padded quadratic products, tagging the [`SemilinearProblem`](@ref) with `model = (name = :kdv, n = 129, period = 40.0)` and the Parseval energy `E(u)`. Verify that the initial solitary wave `u(x, t) = a sech²(√(a/2) (x − 2 a t))` ([Korteweg1895](@cite), Eq. (17), p. 429) with `a = 1.0` matches its physical-space mean square `E₀ = 0.04714045` to machine precision, and integrate to `T = 4.0` with [`ETDRK43`](@ref) at `rtol = 1e-6`, confirming maximum field error `2.08 × 10⁻⁸` (well below `10⁻⁶`) and energy drift `1.34 × 10⁻⁹`. See [check](@manual) for periodic dealiasing checks.

[tut_longrun-1](@example)

[The pulse starts halfway along the periodic interval. Its Fourier coefficients decay rapidly even though the shortest waves turn fastest. Circles mark a subset of the samples.](@drawing:soliton_modes)

## Step 2: Grid scaling and energy relaxation

Confront both hand predictions quantitatively. First, advance the smooth periodic wave `u(x, 0) = 0.5 + 0.5 cos(x)` over period `2π` to `T = 1.0` at `rtol = 1e-7` across odd grids `n = 65, 129, 257`. Both [`ETDRK43`](@ref) (`2,981` calls) and [`ETDRK54`](@ref) (`4,123` calls) stay strictly grid-independent across all three meshes, whereas [`LawsonDP54`](@ref) starts cheapest on the coarse grid (`1,580` calls) and then jumps to `6,188` (`3.92×`) and `25,670` (`4.15×`) as predicted by [growth-theorem](@manual). Second, advance the solitary wave to `T = 10.0` at moderate tolerance `rtol = 1e-4` with plain [`ETDRK43`](@ref) and with [`Relaxation`](@ref)`(ETDRK43())`: energy drift drops by ten orders of magnitude from `1.11 × 10⁻⁶` down to double-precision roundoff (below `10⁻¹⁵`), while eliminating the secular amplitude–speed error cuts the final maximum field error by more than half, from `7.12 × 10⁻⁶` to `3.17 × 10⁻⁶`, at under `0.3` per cent extra force calls. See [relaxation-search](@manual) for how the chord root finder maintains `E(u)` and lands on target times.

[tut_longrun-2](@example)

[The unrelaxed ETDRK43 solution travels twenty units by time ten. The two half crests at the ends then form a single crest across the periodic boundary. The energy comparison reveals changes too small to see here.](@animation:soliton_travel)

[Left: evaluations of N on the dealiased periodic Korteweg–de Vries wave at rtol = 10⁻⁷ across odd grids n = 65, 129 and 257, showing flat cost for ETDRK43 and ETDRK54 against the n² climb of LawsonDP54. Right: relative L² energy drift of the solitary wave over ten time units at rtol = 10⁻⁴ (with exact zero drifts plotted at the 10⁻¹⁶ logarithmic floor), where Relaxation(ETDRK43) lowers drift by ten orders of magnitude to double-precision roundoff.](@drawing:tut_longrun)

## Step 3: Guardrails against damping, wrong restarts and misprinted tables

Break three realistic assumptions on purpose to confirm that the library catches each mistake before producing misleading output. Adding linear damping `−0.05 k²` into [`DiagonalLinear`](@ref) makes the equation non-conservative, so [`Relaxation`](@ref)`(ETDRK43())` immediately raises `ArgumentError`. Pausing a tagged run (`model = (name = :kdv, n = 65)`) after five steps with `stop_after = 5` and trying to resume it against a different problem (`model = (name = :kdv, n = 129)`) raises `ArgumentError`, preventing stale cached force histories from corrupting another model (see [pause](@manual)). Finally, supplying misprinted weights `(1//2, 1//3)` to [`LawsonRungeKutta`](@ref) raises `ArgumentError` naming the faulty sum `0.8333333333333333` instead of letting an inconsistent scheme run silently (see [own-method](@manual)).

[tut_longrun-3](@example)

## Step 4: Observe, checkpoint, resume bit for bit and interpolate

Combine online diagnostics with deterministic checkpointing on the solitary wave using [`ETDRK54`](@ref) (`rtol = 1e-5`, `T = 5.0`, `saveat = [2.0, 4.0]`). Attach an `observe` callback that tracks the worst relative energy drift (`7.15 × 10⁻¹¹`) and the peak upper-third spectral tail amplitude (`8.95 × 10⁻⁷`) across accepted steps. Run once uninterrupted, then repeat with `stop_after = 8`, serialize the returned [`EvolutionRestart`](@ref) to a temporary file, deserialize it and continue with [`evolve!`](@ref). Both the final Fourier state and every saved sample match the uninterrupted run bit for bit (`==`), and `observe` executes the exact same `952` times without duplicating the pause point (see [pause](@manual)). Finish by evaluating the interior midpoint of the final step with [`interpolate!`](@ref), achieving field error `2.57 × 10⁻⁹` while leaving [`current_time`](@ref) and the stepper state untouched (see [between](@manual)).

[tut_longrun-4](@example)

## Step 5: Coupled two-field energy, custom methods and checklist

Extend the conservative setup to two coupled fields `(η, ψ)` governed by finite-depth linear water waves `η_t = G ψ` and `ψ_t = −η` with `G = k tanh(k)` ([Zakharov1968](@cite); [Craig1993](@cite)) via [`PairLinear`](@ref)`(0, G, -1, 0)` and a dealiased cubic restoring force (`4 j < n`, satisfying `(p + 1) K < n` for `p = 3`, see [two-fields](@manual)). Over `T = 20.0` at `rtol = 1e-4`, plain [`LawsonDP54`](@ref) drifts by `6.90 × 10⁻⁶` in total Hamiltonian `ℋ₀ = 0.017745`, while [`Relaxation`](@ref)`(LawsonDP54())` preserves `ℋ` to `1.96 × 10⁻¹⁶`. In the same step, build a valid two-stage Heun–Euler [`LawsonRungeKutta`](@ref) pair and verify [`method_order`](@ref)` == 2` and [`has_error_estimate`](@ref)` == true` using Butcher's rooted-tree order conditions ([Hairer1993a](@cite), Theorem 2.13, p. 153; see [own-method](@manual)).

Before launching a production long-time integration, check four habits: choose an odd periodic grid with exact dealiasing (`(p + 1) K < n` or padded products) so discrete invariants match continuous ones; watch both a conserved quantity and the upper-third high-wavenumber tail through `observe` to catch aliasing or instability early; enable [`Relaxation`](@ref) only when the semi-discrete equations genuinely conserve `ℋ` with zero damping and zero stochastic noise; and attach a descriptive `model` tag to [`SemilinearProblem`](@ref) before serializing [`EvolutionRestart`](@ref) files. Download the grid-scaling and energy-drift dataset in [Long-run benchmark CSV](@data:tut_longrun).

[tut_longrun-5](@example)
