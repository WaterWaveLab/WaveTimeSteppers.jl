// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
== Tutorial 6: Which law should a geometric time step respect? <tutorial-geometric>
#import "/WaterWaveDocs/manual.typ": name, example, drawing, animation
#let gm-source = cite.with(form: "normal")

Classical Runge–Kutta gives a smaller peak energy error than Verlet in the first orbit. Yet it loses over a fifth of the initial energy magnitude in a hundred orbits. In a dissipative flow a stable method can even report a decrease while the energy of the field rises. We shall use the physical law to decide what to measure. Run the five parts in one Julia session with `WaveTimeSteppers`, `LinearAlgebra` and `Printf`. All variables are dimensionless.

*Step 1. Predict the invariants of an eccentric orbit.* Start the Kepler problem at closest approach with unit semimajor axis and eccentricity $e=0.6$ #gm-source(<Hairer2002>, supplement:[Eq. (I.2.11)]). Substituting $q=(0.4,0)$ and $p=(0,2)$ gives
$ H=abs(p)^2\/2-1\/abs(q)=-0.5, quad L=q_1 p_2-q_2 p_1=0.8. $
A drift adds a multiple of $p$ to $q$ and a central kick adds a multiple of $q$ to $p$. Both preserve $L$. Expect small oscillations in $H$ at sufficiently small fixed steps (@symplectic-splittings and #gm-source(<Hairer2002>, supplement:[Theorem IX.8.1])).

Use #name("PartitionedProblem") with the default `mixed = false` in the example helper. Take $64$ equal steps per exact period $2π$. The peak relative energy errors over $100$ periods are $7.543 × 10^(-2)$ for #name("StormerVerlet") #gm-source(<Hairer2003>, supplement:[p. 401]), $6.795 × 10^(-3)$ for #name("Yoshida4") #gm-source(<Yoshida1990>, supplement:[p. 265]) and $1.359 × 10^(-6)$ for #name("BlanesMoan6") #gm-source(<Blanes2002>, supplement:[p. 318]). All return below a tenth of their first peak in the second half. The errors in $L$ stay below $10^(-12)$.

#example("tut_geometric-1")

#drawing("orbit_speed", placement:none, width:98%, caption:[The first classical RK4 orbit starts at closest approach to the force centre marked by a cross. Circles mark every fourth step. Their spacing shrinks as the body slows near the far end of the ellipse.]) <fig-orbit_speed>

*Step 2. Test the step when position and momentum couple.* Give Kutta’s #name("ClassicalRK4") #gm-source(<Hairer1993a>, supplement:[p. 138]) the same rates through #name("SemilinearProblem"). Its first peak is $1.982 × 10^(-3)$, yet the final signed change is $(H-H_0)\/abs(H_0)=-0.20724$. The peaks for #name("GaussLegendreRK") with two and three stages are $1.079 × 10^(-4)$ and $2.151 × 10^(-6)$.

Now set `mixed = true` for $H=(abs(p)^2+abs(q)^2)\/2+q_1 p_2\/2+q_1^4\/4$. With $p$ frozen, $q_2'=p_2+q_1\/2$ still changes as $q_1$ moves. A drift of length $τ$ evaluated at its start misses $τ^2 p_1\/4$. Deliberately use the separable updates here to expose that error.

Let $D$ denote the step Jacobian and $J$ the canonical matrix. Estimate $D$ by centred differences of increment $10^(-5)$ at $(0.7,0.3,0.2,-0.4)$ for one step of length $0.25$. The largest absolute entry of $D^⊤ J D-J$ exceeds $0.01$ for each splitting. Both Gauss defects are below $10^(-9)$. This check illustrates the exact result for solved Gauss stages in @gauss-legendre-rk and #gm-source(<Hairer2002>, supplement:[Theorem VI.4.2]).

#example("tut_geometric-2")

#animation("orbit_drift", placement:none, width:98%, caption:[Each dashed path covers the latest 64 classical RK4 steps, one exact period. The square marks the endpoint. The orbit contracts as the energy falls by more than a fifth of its initial magnitude. (Animated on the online tutorial page.)]) <fig-orbit_drift>

*Step 3. Expose two ways to lose the energy law.* Consider the Allen–Cahn equation #gm-source(<Celledoni2012>, supplement:[preprint, p. 22]), here on a periodic ring of $16$ sites at unit spacing. With $(L u)_j=4(2u_j-u_(j-1)-u_(j+1))$ and $F(x)=(x^2-1)^2\/4$, the field obeys
$ u'=-L u+u-u^3, quad E(u)=u^⊤ L u\/2+sum_j F(u_j). $
The alternating mode sees a diffusion rate of $-16$. At $h=0.4$ the largest absolute field value under RK4 jumps to $92.68$ and then $6.394 × 10^131$.

Give #name("EnergyProblem") the mobility $G=-I$. The scalar auxiliary variable (SAV) method #name("SAVCN") follows Shen, Xu and Yang #gm-source(<Shen2018>, supplement:[pp. 410–412]) #gm-source(<Shen2019>, supplement:[preprint, pp. 6–7]). The method #name("RelaxedSAV") adjusts the scalar following #gm-source(<Jiang2022>, supplement:[Scheme 3.2]). The invariant energy quadratization (IEQ) method #name("IEQCN") uses an auxiliary at each site #gm-source(<Yang2016a>, supplement:[pp. 305–306]). Their modified energy $Q$ cannot increase for any positive step here with exact solves. The decrease of $E$ over these $20$ steps is a separate observation.

Switch to $q'=p$, $p'=-q$ from $(1,0)$. Two unit steps of `SAVCN` and the average vector field method #name("AverageVectorField") #gm-source(<Quispel2008>, supplement:[p. 2]) preserve $E=1\/2$ to roundoff. For #name("SAVBDF2") the Crank–Nicolson start gives $(3,-4)\/5$ and the next step gives $(-11,-62)\/65$. Thus $E_2\/E_0=61\/65$. The two-level energy falls from $9\/10$ to $99\/130$. Its loss is $abs(u_2-2u_1+u_0)^2\/4=9\/65$ even with skew mobility (@energy-stable).

#example("tut_geometric-3")

#drawing("tut_geometric", placement:none, width:98%, caption:[The left panel shows the peak relative energy error in each exact Kepler period. The RK4 error grows past the Verlet band while the Yoshida, Blanes–Moan (BM) and two-stage Gauss bands stay lower. The right panel shows the original Allen–Cahn energy at every step of length $0.4$. All four curves descend, even though the methods control different energies.]) <fig-tut_geometric>

*Step 4. Check local transport and recover the physical energy.* For the sine-Gordon equation $u_(t t)-u_(x x)=-sin u$ use $z=(u,u_t,u_x)$ in #name("MultiSymplecticProblem") with the spatial sign convention of @multisymplectic-box (compare #gm-source(<Moore2003a>, supplement:[p. 400])). Set the slope of the initial cosine using the box wavenumber $2 tan(Δ x\/2)\/(Δ x)$ #gm-source(<Frank2006>, supplement:[preprint, p. 6]). Its edge average then equals the difference quotient of the displacement.

Advance #name("PreissmannBox") on nine periodic nodes. Advance two variations, a uniform displacement and a cosine velocity, replacing the sine by its derivative at the cell centre times the displacement variation. The function #name("multisymplectic_residual") adds the time change of oriented area to its outward flux per unit length. The law of Bridges and Reich #gm-source(<Bridges2001>, supplement:[p. 190]) predicts zero. The largest measured cell defect stays below $10^(-13)$.

For Allen–Cahn, relaxation reduces the largest gap $abs(Q-E)$ from $1.600$ to below $10^(-13)$. A skew mobility may leave no freedom to correct the scalar. On the oscillator with $E=(q^2+p^2)\/2+(q^4+p^4)\/4$, both scalar methods keep $Q$ near $0.75$ yet reach a gap of $1.536 × 10^(-2)$. The average vector field method (AVF) integrates the cubic gradient exactly along each chord #gm-source(<Celledoni2012>, supplement:[preprint, p. 5]). Its maximum physical energy error over $100$ steps of length $0.1$ stays below $10^(-13)$.

#example("tut_geometric-4")

*Step 5. Check the boundaries before a production run.* Use #name("SplitProblem") with exact signed subflows #gm-source(<McLachlan2002>, supplement:[p. 348]). Compose the kicks and drifts by #name("SymmetricComposition") with Yoshida’s three weights. This agrees with `Yoshida4()` and a backward step returns to the start within $10^(-14)$. Check that each subflow admits the negative middle step.

Compare the default #name("modified_energy") for BDF2 only after startup at equal steps. The call `modified_energy(s; history = false)` gives $61\/130$, equal to `WaveTimeSteppers.energy(problem, u)` for this quadratic oscillator. On the ring, increasing the step to $0.6$ lets the relaxed method raise $E$ by $2.891 × 10^(-2)$ in one step while $Q$ stays nonincreasing.

For a new wave check separability before splitting, use Gauss for mixed canonical rates and supply two tangent solutions for a local box law. Track both energies for auxiliary methods. Choose the average vector field method when the original balance matters and verify its quadrature and solve tolerances. Halve the step and compare phase and amplitude at equal times before trusting a long run.

#example("tut_geometric-5")
