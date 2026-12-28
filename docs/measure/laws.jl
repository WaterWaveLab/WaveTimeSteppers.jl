# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The two quadratures of LawsonRK43 differ by 1/48 on the unit cubic.
# Restart that cubic at the beginning of each accepted step. With absolute tolerance one
# the stepper itself sees φ h⁴ on every trial, including retries.
record("laws", "controller,step,phi,trial,taken,rejected") do row
    for controller in (SteadyController(), ElementaryController(), PIController(), H211b(), H211PI())
        start, φ, h = 0.0, 1.0, 0.8
        problem = SemilinearProblem((rate, u, t) -> (rate[1] = 48φ * (t - start)^3))
        u = [0.0]
        s = TimeStepper(problem, u; method=LawsonRK43())
        for n in 1:35
            start = current_time(s)
            φ = 6 <= n <= 20 ? 0.01 : 1.0
            r = adaptive_step!(u, s, h; controller, atol=1, rtol=0)
            @assert isapprox(r.error, φ*r.taken^4; rtol=1e-12)
            row(controller, n, φ, h, r.taken, r.rejected)
            h = r.next
        end
    end
end
