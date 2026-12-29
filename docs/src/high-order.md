<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Higher order, parallel time integration and stiff decay

Choose the method by what limits your wave calculation. The same third-order approximation can damp a free wave or make it grow, depending on one filter. See [high-order](@manual) for the comparison after a hundred steps.

| What you need | First choice | What to check |
| :-- | :-- | :-- |
| Higher order from ordinary rate evaluations | `SDC()` | Resolve the forcing between nodes. |
| Many digits on a smooth orbit | `TaylorMethod(order = 60)` | Supply a force that acts on Taylor polynomials. |
| Independent fine solves for a nonlinear wave | `Parareal(coarse, fine; slices = 4)` | Compare with consecutive fine solves. |
| Independent intervals for a prescribed force | `ParaExp(ETDRK4(); slices = 4)` | The force must depend only on time. |
| Rapid decay with a slowly varying force | `LaguerreStep(4)` | Supply the force beyond the end of a step. |

Use `SemilinearProblem(rate!, L)` for `u′ = L u + N(u,t)` with constant `L`. The function `rate!(out, u, t)` writes every entry of `N` into `out` and leaves `u` unchanged. Both terms have units of state per unit time. The call `evolve!(u, p, span; method = m)` overwrites `u`. Give a duration or a pair `(start, stop)` in time units. For ordinary integration, set a positive `step` for fixed steps or `rtol` for adaptive steps with an estimate. Give `atol` in field units for a field starting from zero.

## Correct an Euler prediction

An Euler pass predicts values along the step. Each sweep corrects the increments using the integral of the interpolated rates, as in the report by [Dutt1998](@cite) and the article by [Dutt2000](@cite). With `M = num_nodes` and `K = sweeps`, the nominal order is `min(K + 1, q)`. The ceiling `q` is `2M − 2` for `:lobatto`, `2M − 1` for right `:radau` and `2M` for `:legendre`. The default uses four Lobatto nodes and four sweeps, giving order five.

The default `scheme = :imex` treats `L` implicitly and `N` explicitly, following [Minion2003](@cite). Without a linear part it agrees with `:explicit`. Choose `:implicit` for backward Euler on both terms and shorten the step if the nonlinear iteration fails. All five linear representations are supported.

```jldoctest
using WaveTimeSteppers

p = SemilinearProblem((r, u, t) -> (r .= u .- u.^2), DiagonalLinear(-1))
u = [1.0]
m = SDC(num_nodes = 4, sweeps = 5)
evolve!(u, p, 1; method = m, step = 1/64)
method_order(m) == 6 && abs(u[1] - 0.5) < 1e-9

# output

true
```

Here `u′ = −u²`, so `u(t) = 1/(1+t)`. With zero sweeps give a fixed step. Otherwise the last two passes supply the estimate. For a prescribed rate they can agree even when the quadrature misses a peak. Halve the step to check. See [sdc-methods](@manual) for the order proof.

```@docs
SDC
```

## Follow an orbit to a hundred digits

A jet stores the coefficients of a polynomial in elapsed time, starting with the value. The coefficient of degree `j` is the derivative divided by `j!`, as in [Hairer1993a](@cite). Write the force using the supported jet operations (`+`, `-`, `*`, `/`, integer or real `^`, `sqrt`, `exp`, `log`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh`, `sincos`, `abs` away from zero, `real`, `imag` and `conj`), including for its time argument. Use an absent, diagonal, paired or matrix linear part.

```jldoctest
using WaveTimeSteppers

setprecision(512) do
    p = SemilinearProblem() do r, u, t
        r[1] = u[2]
        r[2] = -sin(u[1])
    end
    t = BigFloat(1) / 8
    u = BigFloat[0, 2]
    run = evolve!(u, p, t; method = TaylorMethod(order = 60),
                  rtol = BigFloat("1e-108"))
    exact = [4atan(exp(t)) - BigFloat(π), 2/cosh(t)]
    run.accepted == 7 && maximum(abs, u - exact) < BigFloat("1e-105")
end

# output

true
```

The degree stays fixed. The first trial uses the last two coefficients as in TIDES, described by [Abad2012](@cite) and by Barrio in [Skokos2016a](@cite). The variable-degree strategy of [Jorba2005](@cite) is described in [taylor-methods](@manual), alongside the pendulum solution and the recurrences. Later trials test the last retained term. Symmetry can make it vanish. Limit `max_step` and repeat at a higher degree. Interpolation uses the accepted polynomial without another force evaluation.

```@docs
TaylorJet
taylor_eval
TaylorMethod
```

## Divide a long interval

Use deterministic, thread-safe forces. Both methods divide the interval into equal slices. Set `parallel = true` to run independent solves on Julia threads. Put step settings on the method itself. The result holds the final `state` and `time`, and independent copies at every boundary in `slab_states` indexed by `slab_times`, including the initial point.

For a nonlinear equation, Parareal corrects a coarse prediction. See the original scheme of [Lions2001](@cite) and the formulation by Gander in [Carraro2015](@cite). Without early stopping, at most `slices` corrections recover consecutive fine solves started afresh on each slice. Choose `fine_step` or `fine_rtol`. The optional `tol` limits absolute changes between passes. Inspect `converged` and `residuals` when stopping early.

```jldoctest
using WaveTimeSteppers

p = SemilinearProblem((r, u, t) -> (r .= -u.^2))
m = Parareal(ClassicalRK4(), TaylorMethod(); slices = 4, fine_step = 1/16)
r = parareal!([1.0], p, 1, m)
r.converged && abs(r.state[1] - 0.5) < 1e-13

# output

true
```

```@docs
Parareal
PararealResult
parareal!
```

For `u′ = L u + g(t)`, ParaExp adds zero-start solutions transported by the linear exponential. See [Gander2013](@cite) and [DeVuyst2016](@cite). Use `DiagonalLinear`, `PairLinear` or a small `MatrixLinear`. The following example starts from one and has solution `t − 1 + 2 exp(−t)`.

```jldoctest
using WaveTimeSteppers

p = SemilinearProblem((r, u, t) -> fill!(r, t), DiagonalLinear(-1))
m = ParaExp(ETDRK4(); slices = 4, substeps = 8)
r = evolve!([1.0], p, (0, 1); method = m)
abs(r.state[1] - 2exp(-1)) < 1e-12

# output

true
```

The call `paraexp!(u, p, span, m)` is equivalent. Different rates at the same time for different states cause an error. The comparison samples only a few states, so the caller must ensure independence. See [parallel-time](@manual) for the finite termination proof and the transport of local errors.

```@docs
ParaExp
ParaExpResult
paraexp!
```

## Damp stiff modes with one shifted matrix

The Laguerre method of [Deeb2026Laguerre](@cite) uses the same `I − γ h L` for every mode. See also the linear recurrence in [Mancuso2002](@cite). For orders one through six keep the default `gamma`. At order three the smallest zero of `L₃` used in [Causley2016](@cite) amplifies a free wave at `ω h = 1/5`. The middle zero gives A-stability and stiff decay. See [laguerre-methods](@manual) for the projection and [laguerre-correction](@manual) for the proof.

```jldoctest
using WaveTimeSteppers

p = SemilinearProblem((r, u, t) -> fill!(r, 10^6*cos(t) - sin(t)),
                      DiagonalLinear(-10^6))
u = [1.0]
evolve!(u, p, 1/4; method = LaguerreStep(4), step = 1/128)
abs(u[1] - cos(1/4)) < 1e-11

# output

true
```

The error `u − cos(t)` decays at rate `10⁶`. The force must be defined beyond the step because Gauss–Laguerre quadrature samples the positive half-line. Use zero sweeps only for a vanishing remainder. For nonlinear problems start with at least as many sweeps as modes. The optional `tol` limits absolute changes in the modes. The last weighted mode estimates truncation from order two onwards. At order one supply a fixed step. A custom positive `gamma` permits higher orders without a stability guarantee.

```@docs
LaguerreStep
```
