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

```julia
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

An almost uniform wave train focuses until its envelope reaches **2.414214
times the background**, then settles down again. This breather of Akhmediev
solves `i ψ_t + ½ ψ_xx + |ψ|² ψ = 0` exactly, and its peak is `1 + √2` at
time zero. Follow it from `t = −8` and compare the two peaks.

```julia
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
(computed = maximum(abs, field(u)), exact = 1 + √2)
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

## Choose a method

With a linear part `evolve!` starts with `ETDRK43()`. Without one it uses
`LawsonDP54()`. For a deterministic wave with a linear part, measure
`phase_ratio(u, wave, t)` partway through a short trial. Below one try
`method = LawsonDP54()`. Otherwise use the
[method table](https://waterwavelab.org/docs/WaveTimeSteppers/choose.html).
Compare the work at the same final error. Under white noise keep the default
and take equal steps forward in time. For sharp fronts, Hamiltonian or
energy-stable waves, manifold dynamics, arbitrary-precision series or
parallel-in-time runs, see the four companion method pages and seven tutorials
in the online documentation.

## Check the answer

The tolerance controls an estimate of the error in one step. Repeat with a
smaller tolerance and then on a finer grid. For rapid forcing restrict
`max_step` as well. You supply the grid, boundary conditions and any padding
needed for products of Fourier series.

The [first examples](https://waterwavelab.org/docs/WaveTimeSteppers/) continue
the breather run and show how to drive a standing wave. The
[book](https://waterwavelab.org/docs/WaveTimeSteppers/manual.pdf) explains
the methods and the evidence for choosing one. To build both editions,
clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside
this library or export `TOOL` with its absolute path. Prepare the tool as in
its README, prepare the test project below and run `make docs`.
Open `docs/build/index.html` or `docs/build/manual.pdf`.

## Tests

Prepare the [test project](AGENTS.md#run-the-checks) from the checkout.
Run all groups from the library folder, or
append `readers` for the examples and public help.

```sh
julia --project=test test/runtests.jl
```

## Citation and licence

Please cite Dr. Denys Dutykh, *WaveTimeSteppers.jl*, WaterWaveLab, with the
version you used (see [CITATION.cff](CITATION.cff)). From version `0.2.0`
onward, the library is released under the [GNU Affero General Public License,
version 3 only](LICENSE), free for academic, educational, open-source, and
non-commercial research use. Organizations wishing to embed or deploy this
library inside proprietary commercial software or cloud services without
`AGPL-3.0-only` source-disclosure obligations may request a commercial licence
through Eudaemonic Enterprises Inc., as described in
[COMMERCIAL.md](COMMERCIAL.md). For voluntary support see
[SUPPORT.md](SUPPORT.md), and to change it or add a method read
[AGENTS.md](AGENTS.md).
