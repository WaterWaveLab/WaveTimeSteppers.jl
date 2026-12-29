<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working on WaveTimeSteppers

Start with the [breather](README.md) and type `?WaveTimeSteppers` in Julia.
The state is an array or a collection of fields owned by the caller.
A `TimeStepper` holds the equation, method, clock, working arrays and
history for one trajectory.

## Follow one step through src/

* [WaveTimeSteppers.jl](src/WaveTimeSteppers.jl) exports the public names
  and holds the table of all methods. The functions `step!`, `evolve!` and
  `energy` belong to WaterWaveBase, and `energy` is not exported here. The file
  [show.jl](src/show.jl) gives the one-line summaries.
* [problem.jl](src/problem.jl) splits `u′ = L u + N(u, t)`. The constant
  `L` acts separately on each mode by a number or a two-field matrix.
  Use `λ = −γ − iω` for damping rate `γ` and frequency `ω`. The function
  `nonlinear!(rate, u, t)` fills the whole remainder at the stage time
  without changing `u`. Field operations live in [states.jl](src/states.jl).
* [evolve.jl](src/evolve.jl) advances over the interval, records samples and
  saves or restores a run. In [stepper.jl](src/stepper.jl), `begin_step!`
  checks the state, `trial!` proposes the next state and `finish_step!`
  commits it. The laws in [controllers.jl](src/controllers.jl) propose
  the next length from the scaled error. A time is the sum of two numbers, see
  [clock.jl](src/clock.jl), so that a run ends at the time given and goes on from there.
* [linear.jl](src/linear.jl) applies functions of a scalar, a two-field block, a dense or sparse matrix (`MatrixLinear`) or a matrix-free operator (`OperatorLinear` with shifted solves via LU or GMRES).
  In [phi.jl](src/phi.jl) the four functions `φ₀,…,φ₃` (and `φ₀,…,φ₄` plus the
  cancellation-free combination `3φ₃ − φ₂` for the fifth-order exponential pairs)
  share an exponential and, near zero, a downward series recurrence. Preserve the
  limits at zero and at coincident eigenvalues. Reuse prepared coefficients for unchanged `h`.
  Gauss–Legendre and Gauss–Lobatto quadrature rules live in [quadrature.jl](src/quadrature.jl).
* Five post-opening integrator families share the same `TimeStepper`, `evolve!`, restart and multi-precision core:
  [ssp.jl](src/ssp.jl), [implicit.jl](src/implicit.jl) and [imex.jl](src/imex.jl) implement SSP-RK, implicit midpoint and IMEX-RK/SBDF;
  [symplectic.jl](src/symplectic.jl), [multisymplectic.jl](src/multisymplectic.jl) and [energy_stable.jl](src/energy_stable.jl) implement canonical splittings, Gauss–Legendre collocation, Preissmann box, SAV, IEQ and Average Vector Field;
  [lie_utils.jl](src/lie_utils.jl), [lie_group.jl](src/lie_group.jl) and [stiefel.jl](src/stiefel.jl) implement RKMK, Magnus, commutator-free and Stiefel-frame integrators; and
  [sdc.jl](src/sdc.jl), [taylor.jl](src/taylor.jl), [parallel_time.jl](src/parallel_time.jl) and [laguerre.jl](src/laguerre.jl) implement spectral deferred correction, automatic-differentiation Taylor series, Parareal, ParaExp and Laguerre stepping.
* [relaxation.jl](src/relaxation.jl) adjusts the trial and elapsed time
  to conserve the supplied energy. In a noisy run [noise.jl](src/noise.jl)
  supplies two random increments, one before the motion and one after it.
  After linear propagation of the first, their covariances sum to the exact one. These options
  exclude each other.

* The formulas of all methods, with their coefficients and proofs, stand in the chapters
  [methods.typ](docs/manual/methods.typ), [stiff_imex.typ](docs/manual/stiff_imex.typ),
  [symplectic_energy.typ](docs/manual/symplectic_energy.typ), [lie_group.typ](docs/manual/lie_group.typ)
  and [high_order.typ](docs/manual/high_order.typ) of the manual and in short on the pages
  [formulas.md](docs/src/formulas.md), [imex-ssp.md](docs/src/imex-ssp.md),
  [geometric.md](docs/src/geometric.md), [lie-group.md](docs/src/lie-group.md)
  and [high-order.md](docs/src/high-order.md). Change both together with the code.
* [ratio.jl](src/ratio.jl) estimates from two values of `N` whether the force turns
  with the free waves. The rule that leads from this number to a method stands in the
  module help, the [method table](docs/src/choose.md) and `llms.txt`.

## Why the integrating factor has two frames

For a stage at time `t + cᵢh`, the contribution from stage `j` travels
by `exp((cᵢ − cⱼ)hL)`. For pure rotations [lawson.jl](src/lawson.jl)
uses a fixed frame at the start of the step. Bring each new rate back
to time `t`, combine there and turn the sum forward. With damping the backward exponential
can overflow. In the moving frame, `carry!` advances the starting state
and each rate still needed from one stage time to the next. Reject a
backward stage when a mode decays in the direction of the step.

With `s` measured from the start of the step, the polynomial variants
subtract `P(s) = p₀ + s p₁ + s² p₂/2` from `N` and integrate `P` exactly
with `L`. Both start from `p₀ = N(u, t)`.
ModifiedLawson obtains derivatives from a cubic Hermite interpolant over
the last step. GeneralizedLawson fits past rates at their actual accepted
times. In `set_polynomial!` each wave keeps its polynomial only while three
conditions hold. Elsewhere the plain Lawson formula advances it.

1. The step resolves the wave: `|Im(hλ)| + Re(hλ) ⩽ 1`. For a pair both
   eigenvalues must pass.
2. The wave answers its forcing: `|λu + N| ⩽ |N|`. If a step damps the wave
   by a factor e or more, `Re((λu + N) N̄) ⩽ |N|²` is enough.
3. The forcing is steady, from the second step on: `|h N′| ⩽ |N|` and
   `|N′| ⩽ |N′ − λN|`, where `N′` is the change divided by the length of the previous accepted step.

The slope then serves where `|h p₁| ⩽ |p₀|`, and the curvature where
`|h p₂| ⩽ |p₁|`. The comparisons go through `no_larger`. In a standing
wave each field vanishes in turn, so `energy_weights` weighs both together.
Without these conditions the polynomial feeds fast free waves.

OptimizedLawson moves a mean rotation into `L` instead. The separate
[Adams–Bashforth method](src/adams.jl) carries past rates forward and
starts with LawsonRK4 whenever the step length changes.

## Add a method and measure its order

To try an explicit Runge–Kutta formula, give its table to `LawsonRungeKutta`. This
needs no change of the library, and the function works out the orders. To give a
formula a name of its own, follow `LawsonBS32` in
[tableaux.jl](src/tableaux.jl). Define a subtype of `RungeKuttaMethod`
and give `table(T, method)` the nodes, rows after the first, weights
and optional companion weights via `table_of`. The estimate then counts as
shrinking like `hᵖ` with the order `p` of the method, as with a companion one order lower.
Set `error_order` when the power is another one. Use exact fractions or
parse decimal strings directly into `T`. Set `fsal = true` only if the
last stage equals the accepted result at the end time. That rate can
then start the next step.

For exponential time differencing follow `Krogstad43` in
[exponential.jl](src/exponential.jl). Define a subtype of `TimeMethod`,
add it to `ExponentialMethod` and define `table(method)`. Each `j => φ(r, c)` uses stage `j` with
coefficient `φᵣ(c hL)`. Use supported indices 1 to 4 (set `phi_depth` to `Val(5)` when `φ₄` is used)
and arguments among the nonzero stage nodes or 1. Put stages needed only by the estimate last.
Export the method, and give it a self-contained `jldoctest` and a row in the
table of `?WaveTimeSteppers`.

A general error estimate must see every wave. A wave that turns a whole number of times
between all the stages looks steady to them, and its damping can escape
both solutions of a pair. The function `with_companion` therefore places the last
stage of `ETDRK43` and `Krogstad43` at an irrational time, half the golden ratio,
and `ETDRK54` places its seventh stage at the same irrational fraction `(1 + √5)/4`
using a factored difference defect so constant forces cancel identically even in `Float32`.
Their coefficients are exact numbers of the form `a + b g` (`Golden`), so that they
are right in every precision. The two tests on hidden waves, in
[orders.jl](test/orders.jl) and [stepping.jl](test/stepping.jl), guard this
property. Add every new general exponential pair to them. The optional endpoint-reusing
pairs `DingKang43` and `ETDRK54FSAL` save one call per adaptive step by placing their
last stage at the accepted endpoint. Their tests document their exact blind spots,
and `DingKang43` also checks the force for explicit time dependence before the first
adaptive trial. Recommend neither without a check against another method.

For a force that turns with a wave, such as a damping written in `N`, the share of
the error that an exponential pair sees still fades once the wave turns more than
about once in a step. The function `missed_change` therefore compares the five values
of `N` in an accepted step with a parabola in time, and computes what a turning
force would have changed. A run with a tolerance looks at the waves that turn more than
once in a step, at the steps 1, 2, 4, 8, ... of each length and at about one in sixteen
besides. It warns once when a credible miss exceeds twenty tolerances. Five
values cannot tell every force from every other, and the help of `evolve!` says so. Keep
the warning silent on the default runs of WaterWaveBenchmarks at relative tolerances
10⁻³ and 10⁻⁶ and under forces that vary slowly. Keep it loud on the hidden dampings of
[stepping.jl](test/stepping.jl).

At fixed final time, halving the step should divide the error by `2ᵖ`
for order `p`. Here the uniform wave satisfies `u′ = −2iu + i|u|²u` with `u(0) = 1`, hence `u(1) = exp(−i)`.
Replace the method and expected order together when trying a new formula.

```julia
using WaveTimeSteppers
function error_at_one(h)
    wave = SemilinearProblem((rate, u, t) -> (rate .= im .* abs2.(u) .* u),
                             DiagonalLinear(-2.0im))
    u = ComplexF64[1]
    evolve!(u, wave, 1.0; method = Krogstad4(), step = h)
    return abs(u[1] - cis(-1.0))
end
p = log2(error_at_one(1/32) / error_at_one(1/64))
@assert abs(p - 4) < 0.1
p
```

A single ratio can mislead. Add the method to [orders.jl](test/orders.jl)
for a time-dependent forcing with a known solution, with and without
damping where allowed. Check the main and companion Runge–Kutta tree
conditions in BigFloat where applicable. For an embedded pair, check
that forcing alone gives a nonzero estimate. Add independent one-step
and three-step values to [reference.toml](test/reference.toml) and register the method in
[reference.jl](test/reference.jl). Extend the applicable method lists
in the other groups too.

## Run the checks

From the repository root prepare the test environment once with
`julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'`.

Run `julia --project=test test/runtests.jl orders`, replacing `orders`
by any name below. Omit the name to run all groups. The times are those of
Julia 1.13 when all the groups run side by side, each in a process of its own
with one thread.

| Group | Seconds | What it checks |
|---|---:|---|
| `reference` | 27 | Independent values for steps, estimates, functions and noise |
| `orders` | 26 | Coefficients and observed convergence |
| `linear` | 52 | Linear evolution, coupled fields and damping |
| `stepping` | 46 | Step control, the warning about hidden damping and the usual mistakes |
| `restarts` | 58 | Samples, pauses, restarts and the past that a method keeps |
| `relaxation` | 23 | Steps that keep an energy |
| `messages` | 6 | Mistakes of a beginner and the repairs that the messages name |
| `clock` | 24 | Random journeys that pause, go on and turn back, against exact times |
| `noise` | 14 | Random forcing, its statistics and its order |
| `precision` | 41 | Arithmetic, inference and allocations |
| `devices` | 60 | JLArrays with scalar indexing disabled |
| `ratio` | 12 | The phase ratio of waves with a known answer, in any units |
| `shared_core` | 8 | Quadrature, `MatrixLinear`, `OperatorLinear`, shifted solves and `AbstractTimeProblem` |
| `ssp_imex` | 18 | SSP-RK, implicit midpoint, IMEX-ARS and IMEX-CNAB/SBDF1–4 |
| `symplectic` | 22 | Canonical splittings, Gauss–Legendre collocation and Preissmann box |
| `energy_stable` | 16 | SAV, RelaxedSAV, IEQ and Average Vector Field energy laws |
| `lie_group` | 14 | Matrix Lie-algebra maps, RKMK2–4, Magnus2–6, CF4 and Stiefel frames |
| `high_order_pinit` | 20 | Spectral deferred correction, Taylor series, Parareal, ParaExp and Laguerre stepping |
| `readers` | 45 | Public help, both pages, printed results and Aqua |

## Change the manual with the code

The folder [docs](docs) holds the sources of the book and of the web pages, including the seven progressive tutorials ([phase ratio](docs/src/tutorial-phase.md), [hidden fast damping](docs/src/tutorial-hidden.md), [long conservative runs](docs/src/tutorial-longrun.md), [white noise, precision and custom loops](docs/src/tutorial-stochastic-precision.md), [SSP, implicit midpoint, IMEX and Laguerre](docs/src/tutorial-imex-ssp.md), [symplectic, multi-symplectic and energy-stable](docs/src/tutorial-geometric.md) and [Lie groups, Stiefel frames, SDC, Taylor and parallel time](docs/src/tutorial-lie-highorder.md); run all seven standalone scripts with `make tutorials`). Examples,
numbers, figures, notation and references are shared by both, and the function
reference comes from the docstrings, so change each of them in one place only.
Edit the first example in the README and its continuation in `docs/index.md.in`.
The method page uses `docs/choose.md.in` and the module help. From a clean checkout,
run `BENCHMARKS=/path/to/WaterWaveBenchmarks make measure` once to produce the six
untracked curve CSVs before calling `make figures` (see [docs/README.md](docs/README.md)),
then run `make docs` and `make check`.
Run `make measure` before them whenever a change can move a measured number. It takes about four
minutes, and its targets `waves`, `growth`, `others`, `trains`, `forced` and `tut-measure` also run alone.
The README gives the peak and the module help quotes the comparison results. The command `make figures` compares
them with the data and names each one that no longer agrees. Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside this library or export `TOOL` with its absolute path. Follow its README for the tools and versions. For `make measure` and `make figures` also export `BENCHMARKS` with the absolute path of the matching WaterWaveBenchmarks source tree.

## Keep these properties

A rejected trial or an interpolated sample must leave accepted history
intact. Discard stale rates after a change of state. Preserve the clock,
step history and random generator across a restart. Check that a resumed
run matches the uninterrupted one bit for bit.

Support Julia 1.10 and later. Put test dependencies in `test/Project.toml`.
Work in the state's precision, with a clock at least as precise as Float64.
Use broadcasts on fields and allocate storage at construction so that
ordinary Float64 steps allocate nothing, even when `h` changes. Test
Float32, Float64, Double64 and BigFloat. Explain numerical tolerances
from the errors being measured. Give a bad input and a remedy in each
error message.
