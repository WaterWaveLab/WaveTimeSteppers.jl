<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaveTimeSteppers.jl

How far can a wave travel before the numerical phase drifts? WaveTimeSteppers
advances `du/dt = L u + N(u, t)` with exponential and integrating-factor methods
that integrate every free Fourier mode exactly, alongside strong-stability-preserving,
implicit midpoint and IMEX schemes for sharp fronts and non-diagonal linear operators,
symplectic, multi-symplectic and energy-stable methods, Lie-group, Magnus and
Stiefel-frame integrators, and spectral deferred correction, arbitrary-precision
Taylor, parallel-in-time and Laguerre steppers.

## Install

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add(["WaveTimeSteppers", "FFTW"])
```

They make an environment named `WaterWaveLab`, which Julia keeps apart from your other work. From
then on start Julia with `julia --project=@WaterWaveLab` in any folder.

## A wave train that focuses

An almost uniform wave train focuses until its envelope reaches **[crestHeight](@number)
times the background**, then settles down again. This breather of Akhmediev
solves `i ψ_t + ½ ψ_xx + |ψ|² ψ = 0` exactly, and its peak is `1 + √2` at
time zero. Follow it from `t = −8` and compare the two peaks.

```jldoctest firstwave
using WaveTimeSteppers, FFTW
n, period = 64, √2 * π
x = (0:n-1) .* (period / n)
k = (2π / period) .* fftfreq(n, n)
c = √0.5 .* cos.(√2 .* x)
breather(t) = @. cis(t) * (c + im * sinh(t)) / (c - cosh(t))
field(u) = ifft(n .* u)
cubic!(rate, u, t) = (ψ = field(u); rate .= fft(@. im * abs2(ψ) * ψ) ./ n)
wave = SemilinearProblem(cubic!, DiagonalLinear(-0.5im .* k .^ 2))
u = fft(breather(-8.0)) ./ n
run = evolve!(u, wave, (-8.0, 0.0); rtol = 1e-10)
println(round.((maximum(abs, field(u)), 1 + √2); digits = 6))

# output

(2.414214, 2.414214)
```

The state `u` holds the Fourier coefficients `fft(ψ)/n`, the mean first. The
linear part multiplies mode `k` by `−ik²/2`, and `cubic!` writes the other term,
`i|ψ|²ψ`, into `rate`. In Julia `im` is the imaginary unit, `cis(t)` means `exp(it)`,
`abs2(ψ)` means `|ψ|²`, and dots or `@.` apply an operation to every entry. The
exclamation mark in `evolve!` warns that it changes the state you give it.

For a wave of your own change `n` and `period`, and put a localised wave in the
middle of the period. With these coefficients `∂ₓ` multiplies mode `k` by `ik`, so
that `u_t + u_xxx = 0` has the linear part `DiagonalLinear(im .* k .^ 3)`. A rate
with a negative real part damps its mode, a positive one makes it grow. For a
real field use `rfft(ψ) ./ n`, `irfft(n .* u, n)` and `rfftfreq(n, n)`.

[The train grows from a small ripple and recedes. The ring marks its computed peak in the run from −5 to 5 below.](@drawing:breather)

## What a run gives back

The value `run` holds the time reached, `run.time`, the numbers of steps
`run.accepted` and `run.rejected`, the shortest and longest accepted lengths in this call,
`run.smallest` and `run.largest`, and the number of calls to `N`, `run.evaluations`, which
is the price of the run. Name the times in `saveat` to keep the states at
these times in `run.samples`. A long run can pause after `stop_after` accepted steps and go
on from its `restart` as if it had never stopped. The next lines continue the session above.

```jldoctest firstwave
u = fft(breather(-8.0)) ./ n
pause = evolve!(u, wave, (-8.0, 0.0); saveat = [-1.0, 0.0], stop_after = 10)
run = evolve!(u, wave, pause.restart)
println([round(maximum(abs, field(v)); digits = 4) for v in run.samples])

# output

[1.6406, 2.4142]
```

These are the heights of the envelope at the two times. Type `?evolve!` in Julia for all the choices, and
`?TimeStepper` to write the loop over the steps yourself.

## Two fields and a forcing

Drive a standing wave at its natural frequency. In dimensionless units the
elevation `η` and the surface potential `ψ` (linearising the water-wave system of [Zakharov1968](@cite) and [Craig1993](@cite)) satisfy `η′ = ψ` and
`ψ′ = −η + cos(t)`, and from rest the elevation is `t sin(t)/2`. The matrix with the
rows `(0, 1)` and `(−1, 0)` holds the free oscillation, and only the forcing goes
into `drive!`.

```jldoctest firstwave
using WaveTimeSteppers
function drive!(rate, u, t)
    rate[1] .= 0
    rate[2] .= cos(t)
end
tank = SemilinearProblem(drive!, PairLinear(0, 1, -1, 0))
η, ψ = [0.0], [0.0]
evolve!((η, ψ), tank, (0, π/2); rtol = 1e-9, atol = 1e-11)
println(round.((η[1], π/4); digits = 6))

# output

(0.785398, 0.785398)
```

Here the state is a tuple of arrays with one mode in each. Write every
entry of `rate` with `.=` and leave `u` unchanged. Since the wave starts from rest,
an absolute tolerance `atol` says what counts as small.

## What does the grid resolve?

The breather program forms the cubic product on the original grid. A product can contain frequencies above the grid limit. Sampling then folds them back into the retained band, an error called aliasing. For a Fourier projection, pad before multiplying and truncate afterwards. Check convergence in space separately from the choice of step.

The grid, boundary conditions and products belong to your equation. For parallel evaluation on a graphics card, put the state on the device and use array operations for `N`. The work arrays follow the state. See [precision and devices](run.md#Precision-and-a-graphics-card) for `Float32`, `Float64`, `BigFloat` and the `Double64` of DoubleFloats. The clock has at least double precision.

## Follow a tutorial

Seven progressive, assertion-checked tutorials mirror [tutorials](@manual) step for step. Begin with [choosing a method with the phase ratio](tutorial-phase.md), continue to [catching deceived error estimates and hidden fast damping](tutorial-hidden.md), explore [long, conservative and resumable runs](tutorial-longrun.md), and master [white-noise statistics, extended precision and custom loops](tutorial-stochastic-precision.md). For non-diagonal stiff, geometric, manifold and high-order problems, work through [SSP, implicit midpoint, IMEX and Laguerre stepping](tutorial-imex-ssp.md), [symplectic, multi-symplectic and energy-stable integration](tutorial-geometric.md), and [Lie groups, Stiefel frames, SDC, Taylor and parallel-in-time methods](tutorial-lie-highorder.md).

## Where to go next

Try [nine equations](models.md) in one short program. Each has an exact wave or an energy balance to check.

The page [Choose a method](choose.md) shows how to compare two methods on your own wave at the same final error, and [every method written out](formulas.md) gives the formula, coefficients and source of every Lawson and exponential integrator. Four companion pages document the structure-preserving, stiff and high-order families: [sharp fronts, implicit midpoint and IMEX](imex-ssp.md), [symplectic, multi-symplectic and energy-stable methods](geometric.md), [Lie-group and Stiefel-frame integrators](lie-group.md), and [deferred correction, Taylor, parallel-in-time and Laguerre methods](high-order.md). See [how to write another equation](equation.md) and [how to save or resume a run](run.md#Pause-and-keep-all-the-samples). When a run stops or its answer looks wrong, try [these remedies](problems.md).

If `?evolve!` or `?step!` shows WaterWaveBase first, scroll to `evolve!(u, problem, duration; …)` or `step!(u, stepper, h)`. The library implements these calls. See [`evolve!`](@ref) and [`step!`](@ref) for all the options. A restart retains pending samples. Pass your `observe` function again.

## Compare the whole field

Follow the breather from [crestStart](@number) to [crestEnd](@number). The first call at each tolerance uses [shortDefault](@number) (built on the fourth-order exponential scheme of [Cox2002](@cite), surveyed in [Hochbruck2010](@cite)). The second uses `GeneralizedLawson(LawsonDP54(), 1)` (combining the integrating factor of [Lawson1967](@cite), the pair of [Dormand1980](@cite) and the past-fitted polynomial of [Krogstad2005](@cite)). Both compare the field with the exact wave after every step.

[breather](@example)

Each error is the largest absolute difference between the computed and exact complex envelopes over all grid points and steps. Comparing the moduli alone would miss a phase error. For the exact wave see [Akhmediev1986](@cite), Eq. (11), p. 1090. See [tolerance](@manual) for the comparison and [check](@manual) for the spatial error.
