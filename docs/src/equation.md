<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Write an equation

Split the right-hand side of your equation into the motion you can solve exactly and the rate you must evaluate at each stage. The form is `du/dt = L u + N(u, t)`. The integral formula in [split](@manual) shows how the linear part transports the force to the end of the step.

## State and linear motion

Use an array of floating point values for one field or a tuple of arrays for several. For a custom state define [`components`](@ref) and `Base.similar`. Use complex entries for rotating modes.

Give [`SemilinearProblem`](@ref) the rate function first. A linear equation needs one too, a function that writes zeros, such as `(rate, u, t) -> fill!(rate, 0)`. Omit the second argument if `L = 0`. The default method is then [plainDefault](@number), also when `DiagonalLinear(nothing)` leaves every field without a rate. Supplying a linear rate, even a numerical zero, selects [shortDefault](@number). For modes with frequency `ω` and damping `γ` use `DiagonalLinear(-γ .- im .* ω)`. Positive real parts are allowed. A negative `γ` gives linear growth. Supply one scalar or array per field. For two coupled fields `PairLinear(a, b, c, d)` applies the rows `(a, b)` and `(c, d)` at each mode. For non-diagonal linear operators in physical or finite-difference space, wrap a dense or sparse matrix in [`MatrixLinear`](@ref) or provide matrix-free action and shifted linear solves with [`OperatorLinear`](@ref) (using GMRES from [Saad1986](@cite) when no custom preconditioner or solver is supplied; see [sharp fronts, implicit midpoint and IMEX](imex-ssp.md) and [matrix-operator-linear](@manual)).

A uniform current changes the phase of every mode. See [lawson-methods](@manual) for the cost of putting it in `L` or in `N` ([Lawson1967](@cite)). For a slowly varying force, [exponential-methods](@manual) explains how exponential methods ([Hochbruck2010](@cite)) integrate the force against the linear motion.

## From a Fourier grid to a soliton

Start Julia with `julia --project=@WaterWaveLab` after the [one-time setup](index.md#Install). The same FFTW package serves both the breather ([Akhmediev1986](@cite)) and this example.

The focusing Schrödinger equation also has the solitary wave `ψ(x, t) = sech(x) exp(it/2)` ([Ablowitz1981](@cite); [Ablowitz2011](@cite)). Take one long interval without duplicating the right endpoint. Centre the pulse far from both ends. Starting at the pulse maximum on `[0, L)` would put a jump at the periodic boundary. Use an odd grid to pair each positive frequency with its negative. The second argument in `fftfreq(n, n)` sets the sampling rate to `n`, giving integer mode numbers in FFT order. Multiply by `2π/L` for angular wavenumbers. The first Fourier coefficient is the mean. The grid starts at `−L/2`, so the Fourier basis here uses distance from the left endpoint.

```jldoctest
using WaveTimeSteppers, FFTW
n, L = 257, 64.0
x = L .* ((0:n-1) ./ n .- 0.5)
k = (2π/L) .* fftfreq(n, n)
field(u) = ifft(n .* u)
modes(v) = fft(v) ./ n
exact(t) = sech.(x) .* cis(t/2)
wave = SemilinearProblem(DiagonalLinear(-0.5im .* k.^2)) do rate, u, t
    v = field(u)
    rate .= modes(im .* abs2.(v) .* v)
end
function error_at_twenty(; settings...)
    u = modes(exact(0.0))
    evolve!(u, wave, 20.0; settings...)
    maximum(abs, field(u) - exact(20.0))
end
println(error_at_twenty(rtol = 1e-8) < 1e-8)
println(error_at_twenty(step = 0.02) < 1e-8)
println(error_at_twenty(step = 0.01) < 1e-8)

# output

true
false
true
```

Each check asks whether the largest absolute error on this grid is below `1e-8`. The default pair meets that target with adaptive steps. The fixed step `0.02` is too long, but halving it suffices. To print the errors, remove `< 1e-8`. Compare the complex fields in physical space. Comparing only heights would miss a phase error. The exact wave lives on the line. Check the domain size and grid spacing separately before attributing a discrepancy to the time stepper.

## Dispersion and damping

With `fft`, differentiation multiplies each Fourier coefficient by `+ik`. For a real field `v` one can store just `u = rfft(v) ./ n` with `k = (2π/L) .* rfftfreq(n, n)` and recover `v = irfft(n .* u, n)`. On an even grid the last entry of this half spectrum is the shortest wave, with two points per period. Set its multiplier to zero for odd derivatives and keep it for even ones. Use the full spectrum for a complex envelope, and for any wave that you hand to WaterWaveBenchmarks.

A field over a rectangle is a matrix and needs nothing else. Store `fft(v) ./ length(v)`. The wavenumbers follow the axes, and `hypot.(kx, ky')` gives their magnitude.

For the Korteweg–de Vries (KdV) equation `u_t + 6u u_x + u_xxx = 0` ([Korteweg1895](@cite), Eq. (12), p. 428) write the nonlinear term as the derivative of `−3u²`. Use `DiagonalLinear(im .* k.^3)` and fill `rate .= -3im .* k .* modes(field(u).^2)`. For a solitary wave moving to the right ([Korteweg1895](@cite), Eq. (17), p. 429), use `exact(t) = 0.5 .* sech.((x .- t)./2).^2`. With the full spectrum try `n = 385` and `L = 128.0`. Compare the default on this isolated pulse with `method = LawsonDP54()`. For a periodic train, [growth](@manual) shows why refining the grid can force a Lawson method to take much shorter steps. Recompute the grid, rates and initial coefficients whenever the interval changes.

For a film with the Kuramoto–Sivashinsky equation `u_t + u u_x + u_xx + u_xxxx = 0` on a period of `32π` ([Oron1997](@cite), Eq. (6.7), p. 971), use `DiagonalLinear(k.^2 .- k.^4)` and `rate .= -0.5im .* k .* modes(field(u).^2)`. Long waves grow and short ones decay. For example, take `x = (0:n-1) .* (32π/n)` and `u = modes(@. cos(x/16) * (1 + sin(x/16)))` ([Kassam2005](@cite), Eq. (3.3), p. 1222). Recompute `k` with the same period. Even without external forcing the nonlinear flux drives the short waves. Try `method = GeneralizedLawson(LawsonDP54(), 1)` as well as the default. See [past](@manual) for how previous force values enter the step, and [the measured costs](choose.md#Which-method-fits-the-wave-).

The product of two fields holds waves too short for the grid, which then appear as false longer ones. Repeat the run on a finer grid to see whether this matters. To avoid it, compute the products on a finer grid, with zeros in place of the added modes, and keep the modes of the original grid from the result.

Put damping proportional to a fast wave in `L`. The example in [estimate](@manual) shows how the error estimate can miss it in `N`.

## A sea of waves

Random seas are often studied with the model of [Majda1997](@cite),

```text
i ψ_t = |∂ₓ|^½ ψ + |∂ₓ|^(−¼) (|Ψ|² Ψ),    Ψ = |∂ₓ|^(−¼) ψ.
```

The operator `|∂ₓ|^a` multiplies the mode `k` by `|k|^a`, and the mean by zero when `a` is negative. Divide the equation by `i`. The linear part is then `DiagonalLinear(-im .* ω)` with `ω = |k|^½`, and the rate is `−im` times the interaction. The plus sign before the interaction makes it defocusing. A minus sign would make it focusing.

The program gives the waves random phases. It counts the calls of two methods, follows the energy that the equation conserves and computes the [phase ratio](choose.md#Which-method-fits-the-wave-), which is below one here. The function `bfft` of FFTW is the inverse transform without the division by `n`.

[sea](@example)

## A standing wave in deep water

At rest the surface has a crest at the origin and zero velocity potential. Follow the wave for half the linear period of the first mode. The two fields are the surface elevation `η` and the potential `ψ` at the surface, following the Hamiltonian formulation of [Zakharov1968](@cite) and [Craig1993](@cite) with gravity set to one. The linear part couples the fields through `η_t = |k|ψ` and `ψ_t = −η` in Fourier space. The function `second_order!` adds the quadratic terms. Both fields are real, so half of the spectrum suffices. The number of points is odd, and no wave stands alone at the end of the spectrum.

[standing](@example)

The crest rises higher than the trough is deep, as it does on real water. For the constant depth `d` write `G = k .* tanh.(k .* d)`. To second order the interaction keeps its form.

Keep the grid of this model coarse. In second order the short waves can grow, the faster the shorter they are, and computations suggest that the problem is ill-posed without viscosity, see [Ambrose2014](@cite), p. 12. With `n = 257` this program breaks down. No method in time can cure that.

## Nonlinear terms and energy

Write every component of `N` into `rate` on every call. Leave `u` untouched and omit the part already in `L`. Here the fields are the angle and angular velocity of a pendulum. The function `energy` gives its conserved quantity. Select [`Relaxation`](@ref) ([Ketcheson2019](@cite); [Ranocha2020](@cite); [Ranocha2020a](@cite)) to enforce it. See [exact-properties](@manual) for the conditions under which this correction preserves the order of the method.

[pendulum](@example)

[The pendulum loses energy with ordinary steps. Relaxation keeps it to rounding accuracy. The two vertical scales differ.](@drawing:energy)

## Forcing and noise

Add a prescribed forcing to `rate` at the stage time `t`. For example, with `L = −1` use `rate .= cos(t) .- sin(t)` to track the solution `u = cos t` from `u(0) = 1`.

For white noise, pass [`WhiteNoise`](@ref) separately (using exact linear transition covariances following [Gardiner2004](@cite) and [Jentzen2009](@cite), and symmetric split kicks for second-order weak accuracy following [Talay1990](@cite) and [Leimkuhler2015](@cite)), keep the default method and take equal forward steps. All methods but `LawsonAdamsBashforth` and `Relaxation` can do this. In the program each entry is an independent complex wave starting at zero. The exact mean square is `1 − exp(−t)`. The same seed can give different samples in different Julia versions. Compare the mean square with its sampling error. With a pair of coupled fields, `WhiteNoise(0, σ)` applies the forcing to the second equation. The linear coupling can carry it to both fields. Save only at step boundaries. In a sea without damping of the mean, use an array for `σ` that vanishes at `k = 0`. The mean would otherwise wander without end.

[noise](@example)

[On the left the mean square follows the exact curve. The residual is measured in standard errors. On the right, for du = −(u + u³) dt + dW, the relative error in the stationary mean square falls linearly with the step for a single kick afterwards and quadratically for two kicks, one before and one after.](@drawing:noise)

## A forced sea

No tolerance chooses the step of a random run, but two means can test it. The first is an exact balance. The interaction in the model of a sea conserves the action `Σ|uₖ|²`. White noise of strength `σₖ` feeds this sum at the rate `Σσₖ²`, and a damping `γₖ` drains it at the rate `2Σγₖ⟨|uₖ|²⟩`. In a steady state the loss equals the gain, whatever the interaction does. The second mean is the part of the loss outside the band of waves that the noise feeds. It depends on the interaction. The program follows 64 independent seas side by side, skips the first hundred time units and divides both losses by the gain.

[forced](@example)

The balance holds with all three steps. The loss outside the band shows that the longest of them is too long. With the step 3/8 the computation breaks down. Halve the step until the balance holds and no mean that matters to you changes any more. See [stochastic](@manual) for a comparison of five methods.

## Beyond semilinear Fourier problems

Problems whose natural structure is not a constant diagonal linear operator have dedicated problem types documented on four companion pages: partitioned and split Hamiltonians (`PartitionedProblem`, `SplitProblem`), variational multi-symplectic PDEs (`MultiSymplecticProblem`) and energy-stable gradient or Hamiltonian flows (`EnergyProblem`) stand on [symplectic, multi-symplectic and energy-stable methods](geometric.md); matrix Lie-group flows, nonautonomous linear equations and Stiefel or Lagrangian frames (`LieGroupProblem`, `LinearNonautonomousProblem`, `StiefelProblem`) stand on [Lie-group and Stiefel-frame integrators](lie-group.md); and arbitrary-order deferred correction, automatic-differentiation Taylor series, parallel-in-time sweeps and Laguerre stepping stand on [deferred correction, Taylor, parallel-in-time and Laguerre methods](high-order.md).

## A whole solver

The page [a first solver](https://waterwavelab.org/docs/WaterWaveBenchmarks/first-solver.html) takes an equation for long waves through WaveTimeSteppers and its three companions, from the formula to the checks and the price.

## Symbols

The table gives physical units for a single field of unit U. The examples use dimensionless variables.

[waves](@notation)
