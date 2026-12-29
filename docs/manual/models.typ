// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Which equations can we run? <models>

A single pulse, a pair of waves that exchange energy and a wave under a random pressure can all use the same stepper. Give it the free motion of each mode and a rule for the force. The first four entries below show how. The next nine give equations on which we tried the methods. The equations of eighteen reference waves stand in #link("https://waterwavelab.org/docs/WaterWaveBenchmarks/models.html")[WaterWaveBenchmarks].

== Run nine checks <nine-checks>

Run the three blocks in order. The first follows four real waves to time $1/4$. It prints the largest error over the grid. Three pulses live on the line. We put them in a box of length 80, with the crest far from either end. The box, grid and step all affect the error. For the Kawahara pulse #cite(<Kawahara1972>, form: "normal") try halving the step, then doubling the number of grid points alone. Only the shorter step helps here.

#example("equations-1")

*How to read the calls.* Pass the indicated linear part `L` to `SemilinearProblem(force!, L)`. In the programs the lines between `do` and `end` are this `force!`. It receives the transform of the field and writes `N` into its first argument. The letters `u`, `ψ` and `φ` denote grid values, `k` the angular wavenumbers in Fourier order. The transform `F` takes `fft(v) ./ n` and keeps the chosen modes. Use `bfft` to go back.

#pagebreak()
The next block follows three complex waves of period $2π$ and the growth of a uniform real field. The error in a complex value detects a phase error even if the height is right.

#example("equations-2")

The moving string takes velocity first and displacement second. Sums of squared Fourier coefficients give spatial means. We average the fourth power on the grid. The steps are eight times longer than before, so that the drift shows the error of the method and not that of rounding. A small drift in mean energy alone cannot tell us whether the phase is right.

#example("equations-3")

*Room for the product.* Let $K$ be the largest index kept on either side of zero. A product of degree $p$ reaches at most $p K$. On $n$ points a mode can fold back into the retained band only from distance at least $n-K$. Thus $(p+1) K < n$ suffices #cite(<Shen2011>, form: "normal"). It also makes the mean of the fourth power exact for the retained modes of the string.

The letters U and V stand for units of two fields. The nine test equations use scaled variables. In the proofs take smooth periodic waves or waves with enough decay that boundary terms vanish.

#model("diagonal")

*Check the free motion.* Differentiation brings down $λ_k$. At time zero the exponential equals one. Multiply the equation by the complex conjugate $overline(a_k)$ and take twice the real part. The frequency drops out and
$ (dif abs(a_k)^2)/(dif t) = -2 γ_k abs(a_k)^2 + 2 op("Re")(overline(a_k) N_k). $
Thus damping removes squared amplitude while only the part of the force along the amplitude changes its length. Without either term the mode describes a circle.

#model("pair")

*Check the exchange.* In the water wave take the depth $d$ constant and let $g$ denote gravity. Differentiate the elevation and use $ω^2=g K$ to get $dot(η)=K ψ$. Differentiating the potential gives $dot(ψ)=-g η$. The initial values are $A$ and zero. The energy rate is
$ 2 g K op("Re")(overline(η) ψ - overline(ψ) η)=0 $
because the two products are conjugates. At zero wavenumber solve directly. The elevation stays at $A$ and the potential equals $-g A t$.

#model("no-linear")

*Check the rotation.* Multiply the oscillator equation by $overline(a)$. Its real part gives
$ 1/2 (dif abs(a)^2)/(dif t)=op("Re")(i abs(a)^4)=0. $
The angular speed therefore stays at $abs(A)^2$. Differentiating the proposed motion gives $i abs(A)^2 a$, the required rate. The circle shrinks to a point if the initial amplitude vanishes.

#model("noise")

*Check the mean square.* Take one mode with $L=-γ-i ω$ and no deterministic force. Write $M(t)$ for the mean of $abs(a(t))^2$ over independent runs. Over a short time $h$ the old amplitude acquires a factor $e^(L h)$. The fresh noise has zero mean and is independent of the old amplitude. Each impulse a time $s$ before the end contributes its variance multiplied by $e^(-2 γ s)$. Adding the variances gives
$ M(t+h)=e^(-2 γ h) M(t)+abs(σ)^2 integral_0^h e^(-2 γ s) dif s. $
Set $t=0$ and $M(0)=0$ and integrate to obtain the stated solution. Equivalently $M'=-2 γ M+abs(σ)^2$. With no damping the mean square grows by $abs(σ)^2$ per unit time. With damping it tends to $abs(σ)^2/(2 γ)$. Neither statement predicts an individual run.

#model("mkdv")

*Check the two integrals.* Integrate the equation in space. Each term on the right of $u_t=-2(u^3)_x-u_(x x x)$ has zero integral. To get the second law multiply by $u$ and write
$ u u_t = -∂_x (3/2 u^4+u u_(x x)-u_x^2/2). $
The integral on the left is half the rate of change of the squared norm.

*Check the pulse.* Write $u=U(z)$ with $z=x-a^2 t$. Integrate once and use decay to obtain
$ U''-a^2 U+2 U^3=0. $
The proposed pulse gives $U'=-a U thin tanh(a z)$. Differentiating once more and using $1-tanh^2(a z)=1/cosh^2(a z)$ gives $U''=a^2 U-2 U^3$. The speed is the same for either sign of $a$.

#model("bo")

*Check the two integrals.* Both terms in $u_t$ vanish at zero wavenumber. In the derivative of the squared norm the linear part contributes the real part of a purely imaginary sum. The remaining integral vanishes because $u(u^2)_x=(2 u^3/3)_x$.

*Check the train.* Put $z=x-c t$. Summing the two geometric series of positive and negative modes gives, for $0<r<1$,
$ P(z)=sum_(j=-∞)^∞ r^abs(j) e^(i j z)=(1-r^2)/(1-2 r thin cos z+r^2). $
For $j ⩾ 0$ the coefficient of $P^2$ comes from $j+1$ terms with indices between zero and $j$, plus two equal tails. It is
$ sum_(l=-∞)^∞ r^(abs(l)+abs(j-l))=r^j (j+1+2 sum_(l=1)^∞ r^(2l))=r^j (j+(1+r^2)/(1-r^2)). $
By symmetry the same formula uses $abs(j)$ for negative indices. Thus $P^2=c P+abs(∂_z) P$ for $c=(1+r^2)/(1-r^2)$. Differentiate in $z$ to recover the equation. Taking $r=1/5$ gives the stated profile and speed.

#model("kawahara")

*Check the two integrals.* Every spatial term is a derivative. After multiplication by $u$ the flux becomes $3 u (u^2)_x=2(u^3)_x$. Integration by parts turns the third and fifth derivatives into integrals of $-u_x u_(x x)$ and $u_(x x) u_(x x x)$. Both are boundary terms.

*Check the pulse.* Write $u=U(x-c t)$. After one integration a decaying pulse must satisfy
$ -c U+3 U^2+U''-U^((4))/10=0. $
Put $U=A Y$ with $Y=1/cosh^4(b z)$ and $z=x-c t$. Differentiating $Y'=-4 b Y thin tanh(b z)$ gives
$ Y'' &= b^2 (16Y-20Y^(3/2)), \
  Y^((4)) &= b^4 (256Y-1040Y^(3/2)+840Y^2). $
After division by $A$, the coefficient of $Y^(3/2)$ vanishes when $20 b^2=104 b^4$, so take $b^2=5/26$. The coefficient of $Y^2$ then gives $A=28 b^4=175/169$. The coefficient of $Y$ gives $c=16 b^2-256 b^4/10=360/169$.

#model("rlw")

*Check the two integrals.* The spatial terms, including $u_(x x t)$, are derivatives, so the mean stays fixed. Multiply by $u$ and integrate by parts once in the mixed term to find
$ 1/2 dif/(dif t) integral (u^2+u_x^2) dif x = -integral ∂_x (u^2/2+u^3/3) dif x=0. $

*Check the pulse.* Set $z=x-2t$. Moving the mixed derivative to the left and integrating once with zero constant gives
$ 2U''-U+U^2/2=0. $
For $Y=1/cosh^2(b z)$ differentiation gives $Y''=4 b^2 Y-6 b^2 Y^2$. Thus $U=3Y$ and $b^2=1/8$ give $U''=U/2-U^2/4$, as required.

#model("derivative")

*Check the two integrals.* Both terms in the rate of the complex wave are derivatives, so its mean stays fixed. Write $s=abs(ψ)^2$. The product rule and $2 op("Re")(overline(ψ) ψ_x)=s_x$ give
$ 2 op("Re")(overline(ψ)(s ψ)_x)=2s s_x+s s_x=3s s_x. $
In the dispersive term $i abs(ψ_x)^2$ has zero real part. Thus
$ s_t=∂_x (2 op("Re")(i overline(ψ) ψ_x)-3s^2/2). $
Integration proves conservation of the total intensity.

*Check the phase.* For $ψ=A e^(i(m x-ω t))$ the intensity is constant. The two terms in the rate are $-i m^2 ψ$ and $-i m abs(A)^2 ψ$. Hence $ω=m^2+m abs(A)^2=9/2$ for $m=2$ and $A=1/2$. The second term changes sign if we reverse the wavenumber.

#model("quintic")

*Check the mass.* Multiply the rate by $overline(ψ)$ and integrate. The result is
$ integral overline(ψ) ψ_t dif x=i integral (-abs(ψ_x)^2/2+abs(ψ)^6) dif x. $
Twice the real part gives the rate of the mass, which is zero.

*Check the energy.* Differentiate both terms in the energy $E$ and integrate by parts in the first. With $B=ψ_(x x)/2+abs(ψ)^4 ψ$ we get
$ E'=-2 op("Re") integral overline(B) ψ_t dif x=-2 op("Re") integral i abs(B)^2 dif x=0. $

*Check the phase.* Substitution of $ψ=A e^(i(m x-ω t))$ gives $ω-m^2/2+abs(A)^4=0$. Thus $m=2$ and $A=1/2$ give $ω=2-1/16=31/16$.

#model("cgl")

*Check the balance.* Multiply the rate by $overline(ψ)$, integrate and take twice the real part. The transport term integrates to zero because it is a derivative of the intensity. After integration by parts only the real parts of the diffusion and cubic coefficients contribute. Hence
$ dif/(dif t) integral abs(ψ)^2 dif x
  = integral (0.4 abs(ψ)^2-0.02 abs(ψ_x)^2-0.8 abs(ψ)^4) dif x. $
A small uniform disturbance grows. A large one loses more to the cubic term than it gains from the bath.

*Check the balance on a wave.* For $ψ=A e^(i(m x-ω t))$ with $A>0$, divide by $ψ$ and equate the real and imaginary parts. This gives
$ 0 &= 0.2-0.01 m^2-0.4 A^2, \
  ω &= 2m+0.015 m^2+0.7 A^2. $
The mode $m=3$ therefore needs $A^2=11/40$ and turns at $ω=6.3275$. The loss of a mode with $m^2 ⩾ 20$ rules out such a balance at positive amplitude.

#model("allen")

*Check the loss.* The mean changes at the mean rate of $u-u^3$. Differentiate the energy $E$. Integrating the first term by parts gives
$ E' &= integral (0.15 u_x u_(x t)+(u^3-u)u_t) dif x \
     &= integral (-0.15 u_(x x)+u^3-u)u_t dif x=-integral u_t^2 dif x. $
Only a stationary state can keep its energy.

*Check the growth.* For a positive uniform state the equation reduces to $u'=u(1-u^2)$. Put $w=u^(-2)$. Then $w'=-2(w-1)$ and $w(0)=4$, so $w=1+3e^(-2t)$. Taking the positive inverse square root gives the stated solution. It approaches one from below. This check exercises the reaction alone. The two longer runs from a sinusoid in @other-definitions also exercise diffusion.

#model("kg")

*Check the energy.* Differentiate the four terms and integrate by parts in the one containing the slope. Using $φ_t=v$ gives
$ E'=integral v (v_t-φ_(x x)+φ+φ^3) dif x=0. $

*Check the uniform oscillation.* The time at which the string reaches phase $y$ is
$ t=integral_0^y (1+A^2(1+cos^2 s)/2)^(-1/2) dif s. $
The integrand is positive, so this determines the phase uniquely. Differentiate the square of its rate and divide by $2 y'$ to get $y''=-A^2 sin y thin cos y/2$. Thus
$ φ_(t t) &=-A thin cos y thin (y')^2-A thin sin y thin y'' \
           &=-A thin cos y-A^3 cos^3 y=-φ-φ^3. $
There is no spatial term and the initial velocity vanishes. The moving start in @nine-checks also tests the tension.
