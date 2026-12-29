// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
== Tutorial 7: Which error should decide the time step? <tutorial-lie-highorder>
#import "/WaterWaveDocs/manual.typ": name, example, drawing, animation

A rotating body can keep its shape and point the wrong way. A wave can keep its norm and arrive out of phase. We shall check the geometry first, then measure the error against exact solutions. The same distinction matters when several processors share the time interval. Agreement between successive calculations can hide a substantial error.

Run the five steps in one Julia session with `WaveTimeSteppers`, `LinearAlgebra` and `Printf`. All quantities are dimensionless, angles are in radians and the final time is one.

*Step 1. Predict what a free rotation preserves.* Let the rotation $Q in "SO"(3)$ map space coordinates to body coordinates. The fixed space momentum $P=(1,2,-1)^⊤$ appears in the body as $L=Q P$. The angular velocity is $Ω=D^(-1)L$ for the inertia matrix $D="diag"(2,3,4)$. The inverse attitude obeys $Q'=-hat(Ω) Q$, where $hat(Ω)v=Ω times v$ #cite(<Hairer2002>, supplement:[Chapter VII], form:"normal") #cite(<Celledoni2003a>, form:"normal").

The generator is skew, so differentiating $Q^⊤ Q$ gives zero. Starting from the identity predicts $det Q=1$ and the Casimir $norm(L)^2=6$. Give the generator to #name("LieGroupProblem") and the full derivative to #name("ClassicalRK4"). Both #name("RKMK4") updates keep $norm(Q^⊤ Q-I)_2$ below $10^(-14)$ with $h=1\/16$. The classical Runge–Kutta defect reaches $1.76 times 10^(-8)$. The two group updates use exponential and Cayley coordinates #cite(<Iserles2000>, form:"normal") (@lie-algebra-maps and @rkmk-methods).

#example("tut_lie_highorder-1")

#drawing("body_axes", placement:none, width:98%, caption:[The body rotates under a fixed angular momentum in space. Its three components in the moving axes change, yet their squared sum stays at six to roundoff with the exponential RKMK4 update.]) <fig-body_axes>

*Step 2. Check the wave itself and follow a growing frame.* Use #name("LinearNonautonomousProblem") for a two-mode Schrödinger equation $y'=A(t)y$ with a skew-Hermitian generator #cite(<Blanes2009>, supplement:[Section 6.1], form:"normal"). Differentiate $y(t)=(e^(-i t) cos t, e^(i t) sin t)^⊤$ to check the two rows below. All four methods keep the norm within $10^(-14)$ of one at $h=1\/16$. Yet the vector error ranges from $1.27 times 10^(-3)$ for #name("Magnus2") to $8.54 times 10^(-10)$ for #name("Magnus6"). The two exponentials of #name("CommutatorFree4") give $1.82 times 10^(-7)$ against $1.81 times 10^(-6)$ for #name("Magnus4") on this wave #cite(<Blanes2000>, form:"normal") #cite(<Blanes2006>, form:"normal") (@magnus-methods).

Now suppose we need the expanding subspace and its growth. The first column of the six-dimensional Hamiltonian system grows as $e^(800t)$ and the other two describe coupled oscillators. Continuous QR factorization #cite(<Bridges2001c>, form:"normal") separates the directions $Q$ from the triangular amplitudes $R$. In #name("StiefelProblem"), set `symplectic = true` for a Lagrangian frame and `track_R = true` to store $z_j=log R_(j j)$. The first logarithm reaches $800$ even though the amplitude would overflow `Float64`.

The first three rows are positions and the last three are their conjugate momenta. A Lagrangian frame must have zero symplectic pairings #cite(<Chardard2011a>, form:"normal") #cite(<Chardard2015>, form:"normal"). With $J(q,p)=(p,-q)$, the frame defect is the larger of $norm(Q^⊤ Q-I)_2$ and $norm(Q^⊤ J Q)_2$ (@stiefel-methods).

#example("tut_lie_highorder-2")

#animation("mode_transfer", placement:none, width:98%, caption:[The exact squared amplitudes cross near time 0.79. Symbols mark the sixteen Magnus2 steps and the initial state. Both modes together carry unit norm, even when their phases are inaccurate. (Animated on the online tutorial page.)]) <fig-mode_transfer>

*Step 3. Try two requests that cannot work.* The wave $u'=i u+e^(i t)+γ abs(u)^2 u$ starts from rest. The cubic term vanishes there, yet for $γ=1$ the forcing changes with the state. The linear superposition of #cite(<Gander2013>, form:"prose") would miss that interaction. The checks in #name("ParaExp") detect it and raise `ArgumentError`. A finite test cannot establish independence for an arbitrary force (@parallel-time).

The pendulum obeys $q'=p$ and $p'=-ω^2 sin q$ #cite(<Hairer2002>, supplement:[Section I.1.3], form:"normal"). Try setting a tolerance for #name("SDC") with zero correction sweeps. Only the Euler prediction exists, so there is no correction to measure. The call `has_error_estimate(lh_pred)` returns `false` and #name("adaptive_step!") raises `ArgumentError`. Classical RK4 on the body illustrates a quieter failure. Checking the geometry reveals the drift.

#example("tut_lie_highorder-3")

*Step 4. Measure accuracy and convergence separately.* Launch the pendulum from $(q,p)=(0,2ω)$. The separatrix
$ q(t)=2 arctan(sinh(ω t)), quad p(t)=2ω/cosh(ω t) $
gives an independent reference. Differentiation yields $p'=-2ω^2 sinh(ω t)\/cosh^2(ω t)$, which equals $-ω^2 sin q$ by the double-angle identity.

For $ω=1$, construct the state at $256$-bit precision before taking $256$ steps with #name("TaylorMethod") of order $24$. The final Euclidean error is $3.999 times 10^(-64)$. High-order Taylor integration uses arithmetic on series #cite(<Jorba2005>, form:"normal") #cite(<Abad2012>, form:"normal"), so the sine function must accept series arguments (@taylor-methods).

Keep that precision to measure spectral deferred correction #cite(<Dutt2000>, form:"normal") #cite(<Minion2003>, form:"normal"). Six sweeps follow the first-order prediction. Four right Radau nodes allow endpoint order seven (@sdc-methods). With $32$ and $64$ steps the errors are $1.046 times 10^(-15)$ and $8.169 times 10^(-18)$. The base-two logarithm of their ratio gives $7.001$.

Return to `Float64` and split the interval into twelve parts with #name("Parareal") #cite(<Lions2001>, form:"normal"). Gander gives the two-propagator iteration in #cite(<Carraro2015>, supplement:[Eq. (18)], form:"prose"). Use one coarse RK4 step per part and a fine step of at most $1\/192$. Each entry of `residuals` records the largest absolute component change over all boundaries. At $ω=1$ the change falls below $10^(-14)$ in three iterations. At $ω=3$ it takes five, yet the final state error is still $3.64 times 10^(-9)$ (@fig-tut_lie_highorder). Does halving the fine step help?

Finally set $γ=0$ in the wave equation. Multiplying by $e^(-i t)$ gives $(e^(-i t) u)'=1$, hence $u(t)=t e^(i t)$. The superposition in #name("paraexp!") now applies and gives an error of $1.15 times 10^(-11)$ at time one.

#example("tut_lie_highorder-4")

#drawing("tut_lie_highorder", placement:none, width:98%, caption:[At left, classical RK4 loses orthogonality over sixteen steps. The defects of both RKMK4 rotations and both Lagrangian frames stay below $10^(-14)$. The frame updates are `StiefelRKMK4` and second-order `StiefelCayley`. At right, the largest Parareal update across twelve intervals falls below the dotted tolerance of $10^(-14)$ after three iterations for $ω=1$ and five for $ω=3$.]) <fig-tut_lie_highorder>

*Step 5. Reverse the body and check the parallel run.* Compare every boundary and every correction between serial and threaded fine solves. The two runs agree bit for bit here. Use deterministic, thread-safe forces when enabling `parallel = true`.

Now halve the fine step to $1\/384$ for $ω=3$, keeping the same boundary tolerance. The final error falls to $2.21 times 10^(-10)$, an improvement by a factor of $16.51$. This is close to the factor of sixteen predicted for fourth-order RK4.

Return to the body with #name("StiefelMidpoint") and `mode = :skew`. Write $L_m=(L_0+L_1)/2$ and $Ω_m=D^(-1)L_m$. The midpoint equation gives $L_1-L_0=-h Ω_m times L_m$. The change in kinetic energy $L^⊤ D^(-1)L/2$ is therefore $Ω_m^⊤(L_1-L_0)=0$. Changing the sign of $h$ interchanges the endpoints. These two identities explain the small energy drift and return error below. Group membership alone gives no such energy guarantee.

#example("tut_lie_highorder-5")

Before a production run, fix the time units and the direction of the rotation map. Check the constraint and an independent solution error under step refinement. Store logarithmic growth when amplitudes would overflow. Use exponential superposition only for a prescribed force. For a nonlinear problem split across time, refine the fine solver even after the boundary changes have settled.
