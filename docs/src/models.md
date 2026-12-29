<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which equations can we run?

A surface wave can travel alone, exchange energy with another field or draw energy from a random force. The library asks how its free modes move and what force acts on them. Any equation that fits [this split](equation.md) can use the same methods. The examples below range from long water waves to fronts in a solid. The equations of eighteen reference waves stand in [WaterWaveBenchmarks](https://waterwavelab.org/docs/WaterWaveBenchmarks/models.html).

## Run nine checks

After [installation](index.md#Install), run the three blocks in order in the same Julia session. The first follows four real waves to time one quarter. Each error is the largest absolute difference over the grid. The three solitary pulses live on a line. We place their ends far from the crest in a periodic box, so the errors include the effect of the box as well as the grid and the time step.

[equations-1](@example)

For the Kawahara pulse ([Kawahara1972](@cite)) try halving the step, then restoring it and doubling the number of grid points alone. Only the shorter step helps here.

The next four checks follow three complex waves of period `2π` and the uniform growth of one real field. Comparing complex values tests the phase as well as the height.

[equations-2](@example)

The last check starts a string in motion. We compare its mean energy per unit length at the start and end. The steps are eight times longer than before, so that the drift shows the error of the method and not that of rounding. A small drift alone cannot tell us whether the phase is right.

[equations-3](@example)

## Read the equations

The first four entries describe how to give the library a rate or a force. The letters U and V stand for units of the two fields. The nine examples that follow use scaled variables. The laws hold for smooth periodic waves or waves that decay at infinity. See [models](@manual) for the proofs and the checks of the exact solutions.

In each call use `SemilinearProblem(force!, L)` with the linear operator shown (the semilinear form of [Hochbruck2010](@cite), Eq. (2.1), p. 213). Write `N` into the output of `force!`. The letters `u`, `ψ` and `φ` denote grid values, `k` the angular wavenumbers in Fourier order. The transform `F` takes `fft(v) ./ n` and keeps the chosen modes. Use `bfft` to go back. For a product of degree `p` keep only indices `j` with `(p+1)|j| < n` on a grid of `n` points ([Shen2011](@cite)). This leaves room for the product without folding a high mode onto a retained one.

[diagonal](@model)

[pair](@model)

[no-linear](@model)

[noise](@model)

[mkdv](@model)

[bo](@model)

[kawahara](@model)

[rlw](@model)

[derivative](@model)

[quintic](@model)

[cgl](@model)

[allen](@model)

[kg](@model)
