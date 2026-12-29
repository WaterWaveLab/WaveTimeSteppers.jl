<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Methods and controllers

Compare the Lawson, exponential, and classical methods available to `evolve!` and the rules for choosing the next step. See [every method written out](formulas.md) for their formulas, and see the four companion pages for [sharp fronts, implicit midpoint and IMEX](imex-ssp.md), [symplectic, multi-symplectic and energy-stable methods](geometric.md), [Lie-group and Stiefel-frame integrators](lie-group.md), and [deferred correction, Taylor, parallel-in-time and Laguerre methods](high-order.md).

## Properties and linear functions

Every semilinear integrating-factor and exponential method on this page fits the framework surveyed by [Hochbruck2010](@cite), with cancellation-safe evaluation of the `φ` functions (compare the contour-integral remedy of [Kassam2005](@cite)).

```@docs
TimeMethod
phase_ratio
method_order
has_error_estimate
phi
```

## Integrating factors

Integrating-factor methods apply explicit Runge–Kutta or Adams–Bashforth schemes in the rotating frame of the free linear waves ([Lawson1967](@cite)), using classical embedded pairs of [Bogacki1989](@cite), [Dormand1980](@cite), [Cash1990](@cite), [Tsitouras2011](@cite) and [Verner1978](@cite), together with past-fitted or frequency-shifted extensions of [Krogstad2005](@cite), [Eichwald2013](@cite) and [Lovisetto2022](@cite).

```@docs
LawsonRK4
LawsonRK43
LawsonBS32
LawsonDP54
LawsonTsit54
LawsonCashKarp54
LawsonVerner
LawsonRungeKutta
LawsonAdamsBashforth
ModifiedLawson
GeneralizedLawson
OptimizedLawson
```

## Exponential methods

Exponential Runge–Kutta methods integrate polynomial approximations of the nonlinear force exactly against the linear exponential ([Cox2002](@cite); [Krogstad2005](@cite); [Hochbruck2005](@cite); [Hochbruck2010](@cite)), with embedded pairs drawing on [Ding2017a](@cite), [Balac2013a](@cite), [Butcher1964](@cite), [Luan2013](@cite) and [Luan2014](@cite).

```@docs
ETDHeun21
ETDRK4
ETDRK43
DingKang43
Krogstad4
Krogstad43
HochbruckOstermann4
ETDRK54
ETDRK54FSAL
```

## Direct time integration

Direct time integration applies Kutta's classical four-stage fourth-order Runge–Kutta method ([Hairer1993a](@cite), Table 1.2, p. 138) to the full right-hand side without separating `L`.

```@docs
ClassicalRK4
```

## Conservation

Relaxation adjusts each step length slightly along the chord so that a conserved invariant of the spatial discretisation stays constant to rounding accuracy ([Ketcheson2019](@cite); [Ranocha2020](@cite); [Ranocha2020a](@cite)).

```@docs
Relaxation
```

## Step control

Keep the default law first. The others serve a run in which many trials are rejected or the steps vary wildly. In these formulas `hₙ` is the length of the step `n`, `errₙ` its estimated error relative to the tolerances and `p` one more than the lower of the two orders of the pair, which for every pair of the library is the order of the method. The controllers draw on classical deadbeat control ([Hairer1993a](@cite), p. 168), step holding ([Hairer1996](@cite), p. 124; [Whalen2015](@cite), p. 583), proportional–integral control ([Gustafsson1988](@cite)) and digital-filter step-size design ([Soderlind2002](@cite); [Soderlind2003](@cite); [Soderlind2006](@cite)).

```@docs
SteadyController
PIController
ElementaryController
H211b
H211PI
```
