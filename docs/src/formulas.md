<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Every method written out

This page gives each method of the library by its formula, its coefficients and its source, so that you can check it or program it again.

The deterministic methods solve `du/dt = L u + N(u, t)` and take a step of length ``h`` from ``u_0`` at time ``t`` to ``u_1``. The matrix ``L`` acts on each mode, or on the two fields of a mode, and ``z = hL``. A step evaluates the force at a few *stages* ``U_j``, at the fractions ``c_j`` of the step, and ``N_j = N(U_j, t + c_j h)``. A pair computes a second result with other weights, its *companion*, and the difference of the two results estimates the error of the less accurate one. The proofs stand in [methods](@manual).

[methods](@table)

The table counts the calls to `N` in one step of a run under way, with a tolerance and with equal steps, without noise and without relaxation. The two limits are the largest ``|h\mu|`` up to which a part ``\mu u`` of the force does not make an undamped wave with one rate grow, for a shift of the frequency and for a damping. The last column measures the first terms that the formula misses, see [error-constant](@manual). For the exponential methods these three columns hold at ``z = 0``.

## Lawson methods

Let ``a_{jl}``, ``b_j`` and ``c_j`` be the coefficients of an explicit formula of Runge and Kutta. The method of Lawson applies it in the frame that moves with the free waves. This is the idea of [Lawson1967](@cite), p. 374.

```math
\begin{aligned}
U_j &= e^{c_j z} u_0 + h \sum_{l<j} a_{jl} e^{(c_j - c_l) z} N_l \\
u_1 &= e^{z} u_0 + h \sum_j b_j e^{(1 - c_j) z} N_j
\end{aligned}
```

The method keeps the order of its formula. For a scalar rate ``\lambda`` and ``N = \mu u`` a step multiplies the wave by ``e^{h\lambda} R(h\mu)``, where ``R`` is the polynomial of the formula, so that the free motion of an undamped wave never limits the step. See [lawson-tables](@manual).

The first table is that of [`LawsonRK43`](@ref). The row 3/4 serves the companion alone. Without it and the last row it is the table of [`LawsonRK4`](@ref) and [`ClassicalRK4`](@ref), the classical four-stage method of Kutta ([Hairer1993a](@cite), Table 1.2, p. 138). The classical method applies it to the whole right side ``L u + N``, without exponentials. The companion takes its weights from [Bogacki1989](@cite), Eq. (2.6), p. 322.

[tableauRK43](@table)

The method [`LawsonBS32`](@ref) uses the pair of [Bogacki1989](@cite), pp. 322 and 324.

[tableauBS32](@table)

The method [`LawsonCashKarp54`](@ref) uses the pair of [Cash1990](@cite), Eq. (5), p. 206.

[tableauCashKarp](@table)

The method [`LawsonDP54`](@ref) uses the pair of [Dormand1980](@cite), Table 2, p. 23. Its last stage is the result and opens the next step, as in `LawsonBS32` and `LawsonTsit54`.

[tableauDormandPrince](@table)

The coefficients of [`LawsonTsit54`](@ref) and [`LawsonVerner`](@ref) stand [at the end of this page](#Long-tables-of-coefficients). For waves that decay the library refuses a formula with a node smaller than the one before it or larger than one, since it would need growing exponentials.

## Exponential methods

The functions of the linear part are

```math
\varphi_1(z) = \frac{e^z - 1}{z}, \quad \varphi_2(z) = \frac{\varphi_1(z) - 1}{z}, \quad \varphi_3(z) = \frac{\varphi_2(z) - \frac{1}{2}}{z}, \quad \varphi_4(z) = \frac{\varphi_3(z) - \frac{1}{6}}{z}
```

with the values 1, 1/2, 1/6 and 1/24 at zero. Compute them with [`phi`](@ref). An exponential method integrates a polynomial in time through known values of the force exactly:

```math
U_j = e^{c_j z} u_0 + h \sum_{l<j} a_{jl}(z) N_l, \quad u_1 = e^z u_0 + h \sum_j b_j(z) N_j
```

The methods of order four start with ``U_1 = u_0`` and ``U_2 = e^{z/2} u_0 + \frac{h}{2} \varphi_1(z/2) N_1``. In the next formulas ``\bar{\varphi}_m`` stands for ``\varphi_m(z/2)``, and ``\varphi_m`` for ``\varphi_m(z)``.

The method [`ETDRK4`](@ref) and the pairs [`ETDRK43`](@ref) and [`DingKang43`](@ref) use the stages of [Cox2002](@cite), Eqs. (26) to (29), p. 436:

```math
\begin{aligned}
U_3 &= e^{z/2} u_0 + \frac{h}{2} \bar{\varphi}_1 N_2 \\
U_4 &= e^{z} u_0 + h (\varphi_1 - \bar{\varphi}_1) N_1 + h \bar{\varphi}_1 N_3
\end{aligned}
```

The method [`Krogstad4`](@ref) and the pair [`Krogstad43`](@ref) use those of [Krogstad2005](@cite), Eq. (51), p. 80:

```math
\begin{aligned}
U_3 &= e^{z/2} u_0 + h (\frac{1}{2} \bar{\varphi}_1 - \bar{\varphi}_2) N_1 + h \bar{\varphi}_2 N_2 \\
U_4 &= e^{z} u_0 + h (\varphi_1 - 2 \varphi_2) N_1 + 2 h \varphi_2 N_3
\end{aligned}
```

Both take the same weights for the result, with the forces ``N_1, N_2, N_3, N_4`` at the start, twice in the middle and at the end:

```math
u_1 = e^z u_0 + h (\varphi_1 - 3 \varphi_2 + 4 \varphi_3) N_1 + h (2 \varphi_2 - 4 \varphi_3) (N_2 + N_3) + h (4 \varphi_3 - \varphi_2) N_4
```

The method [`HochbruckOstermann4`](@ref) of [Hochbruck2005](@cite), Eq. (5.19), p. 1087, takes the third stage of Krogstad, a fourth at the end and a fifth in the middle, ``c_4 = 1`` and ``c_5 = 1/2``:

```math
\begin{aligned}
U_4 &= e^{z} u_0 + h (\varphi_1 - 2 \varphi_2) N_1 + h \varphi_2 (N_2 + N_3) \\
U_5 &= e^{z/2} u_0 + h (\frac{1}{2} \bar{\varphi}_1 - 2 A - B) N_1 + h A (N_2 + N_3) + h B N_4 \\
A &= \frac{1}{2} \bar{\varphi}_2 - \varphi_3 + \frac{1}{4} \varphi_2 - \frac{1}{2} \bar{\varphi}_3, \quad B = \frac{1}{4} \bar{\varphi}_2 - A \\
u_1 &= e^z u_0 + h (\varphi_1 - 3 \varphi_2 + 4 \varphi_3) N_1 + h (4 \varphi_3 - \varphi_2) N_4 + h (4 \varphi_2 - 8 \varphi_3) N_5
\end{aligned}
```

*The companions.* The pairs `ETDRK43` and `Krogstad43` take a fifth force at the fraction ``c = (1 + \sqrt{5})/4`` of the step. With ``G = 2c`` it stands at

```math
U_5 = e^{cz} u_0 - h (1 - c) \varphi_1(cz) N_1 + h \varphi_1(cz) N_2
```

and the companion of order three is

```math
u_1^{\star} = e^z u_0 + h (\varphi_1 - 2 G \varphi_2 + 8 (G - 1) \varphi_3) N_1 + h (2 G^2 \varphi_2 - 8 G \varphi_3) N_2 + h (8 \varphi_3 - 2 \varphi_2) N_5
```

The pair `DingKang43` follows [Ding2017a](@cite), Table 4, p. 8. Its companion is the result with the force at the end of the step, ``N(u_1, t + h)``, in the place of ``N_4``. This force opens the next step. The estimate can miss a force that depends on the time, and a run with a tolerance stops when ``N(u_0, t)`` and ``N(u_0, t + h)`` differ in its first trial. See [estimate](@manual).

The method [`ETDHeun21`](@ref) of order two is that of [Cox2002](@cite), Eqs. (20) and (22). Its second stage ``U_2``, at the end of the step, is the companion:

```math
u_1^{\star} = e^z u_0 + h \varphi_1 N_1, \quad u_1 = u_1^{\star} + h \varphi_2 (N(u_1^{\star}, t + h) - N_1)
```

*Pairs of order five.* The pairs [`ETDRK54`](@ref) and [`ETDRK54FSAL`](@ref) share a six-stage fifth-order main step on the symmetric nodes ``c = (0, 1/4, 1/4, 1/2, 3/4, 1)``. Write ``\varphi_m^{(r)} = \varphi_m(rz)`` and ``\varphi_m = \varphi_m(z)``:

```math
\begin{aligned}
U_2 &= e^{z/4} u_0 + \frac{h}{4} \varphi_1^{(1/4)} N_1 \\
U_3 &= e^{z/4} u_0 + \frac{h}{4} (\varphi_1^{(1/4)} - \varphi_2^{(1/4)}) N_1 + \frac{h}{4} \varphi_2^{(1/4)} N_2 \\
U_4 &= e^{z/2} u_0 + h (\frac{1}{2}\varphi_1^{(1/2)} - \varphi_2^{(1/2)}) N_1 - h \varphi_2^{(1/2)} N_2 + 2h \varphi_2^{(1/2)} N_3 \\
U_5 &= e^{3z/4} u_0 + h (\frac{3}{4}\varphi_1^{(3/4)} - \frac{9}{8}\varphi_2^{(3/4)}) N_1 + \frac{9}{8} h \varphi_2^{(3/4)} N_4 \\
U_6 &= e^{z} u_0 + h a_{61} N_1 + h a_{62} N_2 + h a_{63} N_3 + h a_{64} N_4 + h a_{65} N_5
\end{aligned}
```

with sixth-row coefficients

```math
\begin{aligned}
a_{61} &= -\frac{3}{7}\varphi_1 - \frac{8}{7}\varphi_1^{(3/4)} + \frac{16}{7}\varphi_2^{(3/4)}, \quad
a_{62} = -\frac{1}{2}\varphi_1 + \frac{25}{21}\varphi_1^{(3/4)} - \frac{17}{21}\varphi_2^{(3/4)} \\
a_{63} &= \frac{37}{14}\varphi_1 - 2\varphi_2 + \frac{23}{21}\varphi_1^{(3/4)} - \frac{43}{21}\varphi_2^{(3/4)}, \quad
a_{64} = -\frac{8}{7}(\varphi_1^{(3/4)} + \varphi_2^{(3/4)}) \\
a_{65} &= -\frac{5}{7}\varphi_1 + 2\varphi_2 + \frac{12}{7}\varphi_2^{(3/4)}
\end{aligned}
```

and reflection-symmetric main weights ``u_1 = e^z u_0 + h (b_1 N_1 + b_3 N_3 + b_4 N_4 + b_5 N_5 + b_6 N_6)`` formed from ``X = \frac{2}{15}(\varphi_2 - 2\varphi_3)``:

```math
\begin{aligned}
b_1 &= \varphi_1 - \frac{19}{3}\varphi_2 + \frac{64}{3}\varphi_3 - 32\varphi_4 + X, \quad
b_3 = 8\varphi_2 - \frac{112}{3}\varphi_3 + 64\varphi_4 - 4X \\
b_4 &= 6X, \quad
b_5 = -\frac{8}{3}\varphi_2 + \frac{80}{3}\varphi_3 - 64\varphi_4 - 4X, \quad
b_6 = \varphi_2 - \frac{32}{3}\varphi_3 + 32\varphi_4 + X
\end{aligned}
```

At ``z = 0`` these weights equal ``(7, 0, 32, 12, 32, 7)/90`` (matching the classical six-stage fifth-order barrier of [Butcher1964](@cite)), and the weights obey the reflection symmetry of [Celledoni2008](@cite), Eq. (8), p. 306. For fixed ``L`` the step has order five on coupled systems; under strong damping that grows as ``h \to 0`` its uniform order is three (compare the stiff stage barrier of [Luan2014](@cite), Theorem 5.1). See [exponential-fifth](@manual) for the full proofs.

In `ETDRK54()`, a seventh stage at ``c_7 = (1 + \sqrt{5})/4`` (used by the estimate alone, with ``s = \sqrt{5}``) takes

```math
U_7 = e^{c_7 z} u_0 + h (c_7 \varphi_1^{(c_7)} + (-1 + \frac{4s}{7} - 2c_7)\varphi_2^{(c_7)}) N_1 + h (-\frac{7}{2} + \frac{13s}{14})\varphi_2^{(c_7)} N_2 + h (5 - \frac{11s}{7})\varphi_2^{(c_7)} N_3 + \frac{4s}{7} h \varphi_2^{(c_7)} N_4
```

With ``L = (\frac{5}{2}-s, 0, -4+\frac{4s}{3}, \frac{5-s}{2}, 0, \frac{s}{6})``, ``\Delta = (1, 0, -4, 6, -4, 1)`` and ``W(z) = 3\varphi_3(z) - \varphi_2(z)``, the error estimate ``u_1 - u_1^{\star}`` is

```math
u_1 - u_1^{\star} = 6h (N_7 - L \cdot N) + h W(z)(120 (N_7 - L \cdot N) - 48 (\Delta \cdot N))
```

which never vanishes for any single rotating force ``e^{i\nu t}`` (``\nu \neq 0``) at any real linear phase angle (compare [Zoto2023](@cite) on robust exponential embedded pairs).

In `ETDRK54FSAL()`, stage seven is the accepted step ``U_7 = u_1`` at ``c_7 = 1``, so ``N_7`` starts the next step and adaptive runs cost six calls per step. The error estimate is

```math
u_1 - u_1^{\star} = h \frac{2}{7} X(z) (\Delta \cdot N) + h (b_6(z) - \frac{2}{7} X(z)) (N_6 - N_7)
```

At ``z = 0`` the companion weights ``(3, 0, 16, 4, 16, 0, 3)/42`` belong to the classical family of [Balac2013a](@cite) (see also [Papakostas1996](@cite)). The estimate has exact blind spots at positive roots of ``\tan(\theta/2) = \theta/2`` and at ``\theta = 8\pi m``; see [exponential-fifth](@manual).

## Why the order is four

Let the nodes be real constants and the coefficients finite sums of functions ``\varphi_m(cz)`` with real constants inside and outside the functions. A complex field counts as two real ones. Suppose that every stage follows a constant force exactly and the result a force that is a parabola in time. Put

```math
\psi_j(z) = \sum_l a_{jl}(z) c_l - c_j^2 \varphi_2(c_j z), \quad \chi_j(z) = \sum_l a_{jl}(z) c_l^2 - 2 c_j^3 \varphi_3(c_j z)
```

These numbers measure what stage ``j`` misses under the forces ``s`` and ``s^2``, where ``s`` is the time since the start of the step. The step has order at least four, for every smooth force and every fixed ``L``, if and only if at ``z = 0``, with a prime for the derivative in ``z``,

```math
\begin{aligned}
\sum_j b_j \psi_j &= 0, \quad \sum_j b_j c_j^3 = \frac{1}{4}, \quad \sum_j b_j c_j \psi_j = 0, \quad \sum_j b_j \chi_j = 0 \\
\sum_{j,l} b_j a_{jl} \psi_l &= 0, \quad \sum_j b'_j \psi_j = 0, \quad \sum_j b_j \psi'_j = 0
\end{aligned}
```

The proof stands in [exponential-order](@manual) (compare the general two-colour tree theory of [Berland2006a](@cite), Theorem 3.1, and the stiff exponential B-series of [Luan2013](@cite)). The three methods of order four satisfy these conditions. They speak of a fixed ``L``. When the grid is refined and the damping of the shortest waves grows with it, the order can fall ([Hochbruck2005](@cite), pp. 1086 to 1087). In the example of [strong-damping](@manual) the method of Cox and Matthews has order two, that of Krogstad order three, and that of Hochbruck and Ostermann has no error.

[Largest error at time one for a heat equation with a reaction. Left, between two ends held at zero, some orders fall. Right, on a smooth periodic wave, they stay.](@drawing:damped)

## One call per step

The method [`LawsonAdamsBashforth`](@ref) integrates the polynomial through the last three or four forces, seen in the frame of the free waves. With the force ``N_n = N(u_n, t_n)`` at the end of the step ``n`` the methods of order three and four are

```math
\begin{aligned}
u_{n+1} &= e^z u_n + \frac{h}{12} (23 e^z N_n - 16 e^{2z} N_{n-1} + 5 e^{3z} N_{n-2}) \\
u_{n+1} &= e^z u_n + \frac{h}{24} (55 e^z N_n - 59 e^{2z} N_{n-1} + 37 e^{3z} N_{n-2} - 9 e^{4z} N_{n-3})
\end{aligned}
```

The first two or three steps are taken with `LawsonRK4()`, and so are those after a change of the step or of the state. The classical Adams–Bashforth coefficients and error constants stand in [Hairer1993a](@cite), Table 1.1, p. 358, and the two-step integrating-factor variant in [Cox2002](@cite), Eq. (31), p. 436. See [adams](@manual) for the error and the limits of stability.

## Methods that use the past of the force

The methods [`GeneralizedLawson`](@ref) and [`ModifiedLawson`](@ref) subtract a polynomial of the time from the force and integrate it exactly. A classical formula treats the rest. With ``\tau`` the time since the start of the step,

```math
P(\tau) = N_n + N' \tau + \frac{1}{2} N'' \tau^2
```

where the degree one omits the last term and the degree zero keeps the constant alone. In the first step no earlier force is known, and the constant serves. Let the last step have the length ``H`` and the one before it ``J``.

In the formula of Lawson every ``N_l`` becomes ``N_l - P(c_l h)``, and each stage, with ``c = c_j``, and the result, with ``c = 1``, receive the exact integral

```math
c h \varphi_1(cz) N_n + (c h)^2 \varphi_2(cz) N' + (c h)^3 \varphi_3(cz) N''
```

*From the values of the force,* for equal steps given by [Krogstad2005](@cite), Eqs. (58) and (59), p. 81. With the slopes ``D_1 = (N_n - N_{n-1})/H`` and ``D_2 = (N_{n-1} - N_{n-2})/J`` the method `GeneralizedLawson` takes

```math
N'' = \frac{2 (D_1 - D_2)}{H + J}, \quad N' = D_1 + \frac{1}{2} H N''
```

and ``N' = D_1``, ``N'' = 0`` for the degree one, or when only one earlier force is known, or when the last two steps went in opposite directions.

*From the motion of the last step.* The Taylor polynomial of the force was proposed by [Eichwald2013](@cite), Eq. (IV.8), p. 61, with derivatives from an interpolation inside the last step. The method `ModifiedLawson` finds them from the state and the force at its two ends, with the cubic ``v`` through them in the frame of the free waves at the present time:

```math
\begin{aligned}
A &= e^{HL} N_{n-1}, \quad B = \frac{u_n - e^{HL} u_{n-1}}{H} \\
v'' &= \frac{2 (A - B) + 4 (N_n - B)}{H}, \quad v''' = \frac{6 (A - B) + 6 (N_n - B)}{H^2} \\
N' &= v'' + L N_n, \quad N'' = v''' + 2 L v'' + L^2 N_n
\end{aligned}
```

A mode that turns too far, whose force changes fast, or which does not answer its force, gets no polynomial. The three tests stand in [limit](@manual), the errors in [parts](@manual).

*From the present state.* The method [`OptimizedLawson`](@ref), after [Lovisetto2022](@cite), Eq. (15), p. 331, moves the rotation ``i\alpha u`` from `N` to `L` at the start of each step, with ``\alpha = \mathrm{Im}\langle u, N\rangle/\langle u, u\rangle``. The product is ``\langle u, v \rangle = \sum \bar{u} v`` over all entries of all fields. No other real number leaves a smaller force. For ``u = 0`` it is ``\alpha = 0``. The fields must be complex and the linear part diagonal.

## Laws for the next step

Let ``p`` be one more than the lower of the two orders of the pair, for the built-in pairs the order of the result. Let ``e_n`` be the estimated error of the step ``n`` in units of the tolerance. The laws multiply the last length by

| Law | Factor |
|:---|:---|
| [`ElementaryController`](@ref) | ``0.9 e_n^{-1/p}`` |
| [`SteadyController`](@ref) | the same, but one if this number lies between 0.95 and 1.2 |
| [`PIController`](@ref) | ``0.9 e_n^{-3/(5p)} e_{n-1}^{1/(5p)}`` |
| [`H211b`](@ref) | ``0.9 (e_n e_{n-1})^{-1/(4p)} (h_n/h_{n-1})^{-1/4}`` |
| [`H211PI`](@ref) | ``0.9 (e_n e_{n-1})^{-1/(6p)}`` |

A step with ``e_n > 1`` is rejected and repeated with its length times ``0.9 e_n^{-1/p}``, at least 1/5 and at most 9/10 of it. After an accepted step the factor stays between 1/5 and 5, and it is at most one after a rejection. The first law serves whenever no error of an earlier step is known.

Under a constant wave, ``e_n = \varphi h_n^p``, the elementary law settles at 0.90 of the longest length allowed, ``\varphi^{-1/p}``, and the last three at 0.77, 0.81 and 0.73 of it. The steady law keeps any length between 3/4 and 18/19 of it (following the step-holding practice of [Hairer1996](@cite), p. 124, and [Whalen2015](@cite), p. 583). The PI control is due to [Gustafsson1988](@cite), Eq. (9), p. 276, and the last three laws are those of [Soderlind2002](@cite), [Soderlind2003](@cite) and [Soderlind2006](@cite), Eq. (4) and Table 1, pp. 230 to 231. See [step-control](@manual) for the proofs.

*The first trial.* Without a `first_step` the run finds its first length with one call. Let ``d_0`` and ``d_1`` be the largest entries of ``u`` and of ``N(u,t)`` in units of the tolerance, and ``T`` the length of the run or `max_step`, whichever is shorter. With ``h_0 = d_0/(100 d_1)``, at most ``T``, compute

```math
\tilde{u} = e^{h_0 L} (u + h_0 N(u, t)), \quad d_2 = \frac{1}{h_0} |N(\tilde{u}, t + h_0) - e^{h_0 L} N(u, t)|
```

in the same units. The run tries the smallest of ``100 h_0``, ``T`` and ``(100 \max(d_1, d_2))^{-1/p}``. This adapts [Hairer1993a](@cite), p. 169. See [step-control](@manual).

## Relaxation

The method [`Relaxation`](@ref) moves the result along the step until it has the energy of the start of the run, ``\mathcal{H}_0``, as [Ketcheson2019](@cite) proposed for quadratic and [Ranocha2020](@cite) for convex energies:

```math
u_{\gamma} = u_0 + \gamma (u_1 - u_0), \quad \mathcal{H}(u_{\gamma}) = \mathcal{H}_0
```

The time then advances by ``\gamma h``, with ``\gamma`` close to one, keeping the order of any method of order two or more ([Ranocha2020a](@cite), Theorem 2.14, p. 884). With `frame = :interaction` the line is drawn in the frame of the free waves. The search for ``\gamma`` stands in [relaxation-search](@manual).

## Random forces

With [`WhiteNoise`](@ref) a run adds one independent centred Gaussian increment before each step and one after it. For a rate ``\lambda`` and ``x = h \mathrm{Re}\lambda`` both have the mean square

```math
V = \frac{|\sigma|^2 h \tanh(x)}{2x}
```

with ``\tanh(x)/x = 1`` at ``x = 0``. The free motion carries the first increment to the end of the step, and together the two have the exact variance of the linear equation ([Gardiner2004](@cite), pp. 106 to 107; [Jentzen2009](@cite), p. 653). For smooth forces, and a method of order two or more, the error of a mean then falls like ``h^2`` ([Talay1990](@cite), Lemma 2, p. 486; symmetric splittings in [Leimkuhler2015](@cite)). The covariances for two coupled fields and the proofs stand in [increments](@manual) and [exact-properties](@manual).

## Functions of the linear part

For ``|z| \leqslant 11/8`` the library sums the series ``\varphi_3(z) = 1/6 + z/24 + z^2/120 + \ldots`` (or ``\varphi_4(z) = 1/24 + z/120 + \ldots`` for the fifth-order exponential pairs) and recurs downwards with ``\varphi_3 = z\varphi_4 + 1/6``, ``\varphi_2 = z \varphi_3 + 1/2`` and ``\varphi_1 = z \varphi_2 + 1`` (defined in [Hochbruck2010](@cite), Eqs. (2.10) and (2.11), and avoiding the small-argument cancellation cured with contour integrals by [Kassam2005](@cite), Eqs. (2.6) and (2.7), p. 1220). Beyond this radius it goes up with their definitions. The combination ``W(z) = 3\varphi_3(z) - \varphi_2(z)`` used by `ETDRK54()` is evaluated as ``z (3\varphi_4(z) - \varphi_3(z))`` inside the radius ``11/8`` to avoid cancellation near zero. A pair of fields has the matrix ``xI + W`` with a trace-free ``W`` and ``W^2 = yI``. Every power series of it is ``E I + O W``, with

```math
E = \frac{f(x + r) + f(x - r)}{2}, \quad O = \frac{f(x + r) - f(x - r)}{2r}, \quad r = \sqrt{y}
```

and ``O = f'(x)`` for ``r = 0``. For close eigenvalues the recurrence works on ``E`` and ``O`` directly. See [functions](@manual).

## Long tables of coefficients

A row gives the number of a stage, its node and the coefficients that differ from zero. The rows `b` and `b⋆` hold the weights of the result and of its companion.

The method `LawsonTsit54()` uses the pair of [Tsitouras2011](@cite), Table 1, p. 772, recomputed from the order conditions and Eq. (2) on p. 771. The table prints twenty digits.

[stagesTsitouras](@table)

The other four are the pairs of [Verner1978](@cite), Tables 5 to 8, pp. 786 to 789. The first is `LawsonVerner(6)`.

[stagesVerner6](@table)

The next is `LawsonVerner(7)`.

[stagesVerner7](@table)

The next is `LawsonVerner(8)`.

[stagesVerner8](@table)

The last is `LawsonVerner(9)`.

[stagesVerner9](@table)
