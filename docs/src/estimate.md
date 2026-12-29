<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When a wave hides from the estimate

A wave can turn so fast that two formulas agree and both miss its damping. Take `u′ = −iωu + μu` from `u(0) = 1` with `μ < 0`. If `μu` is in `N`, the force turns with the wave. Averaging that force over many turns can leave the amplitude almost unchanged.

## Try the same wave twice

The rate `10⁷i` corresponds to `ω = −10⁷`. The first run warns that the step may miss the damping. In the second, the linear part carries both the rotation and the damping. The exact amplitude at time one is `exp(−1/2)`.

```jldoctest; filter = r"(?m)^└ @ WaveTimeSteppers .*\n"
using WaveTimeSteppers
u = ComplexF64[1]
damping!(r, u, t) = (r .= -u ./ 2)
wave = SemilinearProblem(damping!, DiagonalLinear(1e7im))
evolve!(u, wave, 1.0)
println(round(abs(u[1]); digits = 8))

u .= 1
zero!(r, u, t) = fill!(r, 0)
wave = SemilinearProblem(zero!, DiagonalLinear(-0.5 + 1e7im))
evolve!(u, wave, 1.0)
println(round(abs(u[1]); digits = 8))

# output

┌ Warning: ETDRK43() may miss a part of N that turns with a wave faster than the steps, such as a damping. It averages this part out, and its error estimate hardly sees it. In the step of length 0.0119 from t = 0.0 the change missed may reach 5900 times the tolerance. Move the part of N proportional to the wave into the linear part, or compare with LawsonDP54(), which follows the wave.
└ @ WaveTimeSteppers …/src/stepper.jl
1.0
0.60653066
```

When a damping term is proportional to the wave, put it into the linear part. Another choice is `method = LawsonDP54()` ([Lawson1967](@cite); [Dormand1980](@cite)), which follows the rotation. Compare the results at the same times.

## What the estimate sees

The pairs [`ETDRK43`](@ref) and [`Krogstad43`](@ref) compare a fourth-order exponential step ([Cox2002](@cite); [Krogstad2005](@cite)) with a third-order companion; four stages alone cannot support a non-trivial third-order companion without a fifth evaluation ([Hochbruck2009](@cite), p. 798). Suppose the companion took its extra sample at `c = ¾`. At four turns per step the free wave would return to the same phase at fractions `0`, `½`, `¾` and `1`. Both formulas would miss the damping to first order in `hμ`, and with this stage the companion would no longer have order three. The library takes the extra sample at `c = (1 + √5)/4` to prevent this exact coincidence (compare the robustness analysis of [Zoto2023](@cite), pp. 10 to 14, and quadrature null-rule blindness in [Lyness1983](@cite) and [Berntsen1991](@cite)).

[Estimated error divided by the actual error of the fourth-order step in the limit of weak damping. The ratio is undefined at zero turns and rises above the scale near zero. The shaded region begins at one turn.](@drawing:estimate)

At the sampled angles up to one turn both choices see more than seventy per cent of the leading error. At one turn the new stage sees about [responseOne](@number) per cent. Beyond one turn the share fluctuates and tends to zero at high frequency for any fixed choice of distinct nodes. The estimate can also exceed the error.

For the curves, put `θ = |ωh|`. Let `P` and `Q` integrate the parabolas through the values of `exp(−iθs)` at `(0, ½, 1)` and `(0, ½, c)`, respectively, with weight `exp(−iθ(1 − s))` on the unit interval. The plotted ratio is `|P − Q| / |exp(−iθ) − P|`.

The pair [`DingKang43`](@ref) ([Ding2017a](@cite), Table 4, p. 8; compare the endpoint-reusing scheme of [Whalen2015](@cite), p. 584) takes its fifth value at the end of the step. Once the run is under way this costs no call, since the same value opens the next step. In return its estimate can be blind to a force that depends on time alone, to a weak damping that turns with a fast wave, and to a free wave that drives another. Check it against another method before you rely on it.

The library also offers two fifth-order exponential pairs sharing the same six-stage step on `(0, 1/4, 1/4, 1/2, 3/4, 1)` ([exponential-fifth](@manual); see [Butcher1964](@cite) for the classical six-stage barrier). The seven-call pair [`ETDRK54`](@ref) places its seventh evaluation at `(1 + √5)/4`; its error estimate never vanishes on any single turning force `exp(iνt)` (`ν ≠ 0`) and stays bounded away from zero even at high frequency, with peak error-to-estimate ratio at most `0.763` on rotating angles up to `100` (against `143.8` for `ETDRK43()`). The six-call pair [`ETDRK54FSAL`](@ref) reuses the force at the accepted endpoint, reducing at `L = 0` to the classical family of [Balac2013a](@cite); it sees generic time-dependent forcing, but has exact blind spots where the linear angle `θ = |ωh|` satisfies `tan(θ/2) = θ/2` or `θ = 8πm`, so check it against `ETDRK54()` or `ETDRK43()` before relying on it.

## When the warning appears

The pairs `ETDRK43()` and `Krogstad43()` use the five values of the force they already have. A slowly varying force should lie close to a parabola in time. The pairs average the two samples at the midpoint and fit a parabola through that average and the two endpoints. A departure at `c` can reveal a force turning with the wave. The pairs compare this departure with the disagreement at the midpoint and the curvature of the samples before attributing it to rotation.

Until a run has warned, the pairs check the waves making more than one turn per step in the first accepted adaptive step of each new length and occasionally check again at the same length. See [estimate](@manual) for the test and [whole-turns](@manual) for the share seen after whole turns. The internal function `missed_change` estimates the possible effect of the turning force in units of the local tolerance. If the estimated missed change exceeds twenty tolerances, [`evolve!`](@ref) warns once. Resuming the run with the same method preserves this warning record. Equal steps give no warning. The test leaves the step unchanged and needs no extra evaluation of `N`. A force turning against the wave can imitate the effect of damping or mask it.

The methods [`ETDHeun21`](@ref) and [`DingKang43`](@ref) cannot make this check and give no such warning. With them keep `max_step` below half a period of the fastest wave that matters, `π/|ω|` for the frequency `ω`. With any method, step-size controllers from deadbeat and held-step rules ([Hairer1993a](@cite); [Hairer1996](@cite), p. 124; [Whalen2015](@cite), p. 583) to PI and digital-filter laws ([Gustafsson1988](@cite); [Soderlind2002](@cite); [Soderlind2003](@cite); [Soderlind2006](@cite)) govern only the local estimate, so repeat an important run at a smaller step and compare the amplitudes.
