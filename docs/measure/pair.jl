# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The step matrix and the two trajectories use positive Fourier modes.
# Keep the initial separation at 10⁻¹¹ in the norm used to measure it.
function pair(t, method)
    u = copy(t.start)
    v = copy(u)
    rng = Xoshiro(1)
    for j in 6:33
        v[j] += (1e-11 / sqrt(28)) * cis(2π * rand(rng))
    end
    return u, v, TimeStepper(t.problem, u; method), TimeStepper(t.problem, v; method)
end
distance(u, v) = norm(view(u,6:33) .- view(v,6:33))

# Supply both signs of the modes to measure relative error in the full field.
whole(u) = [u; conj.(u[end:-1:2])]
function shape(t, u)
    return last(align_crest(whole(u), whole(t.start), [t.k; -t.k[end:-1:2]]))
end

# Stop advancing the disturbed copy once the separation leaves the linear
# regime. Locate the one per cent crossing of the plain run to a single step.
function equal_block!(t, h, u, v, s, p, times, gaps, stride)
    before = copy(u)
    follow = gaps[end] < 1e-5
    for _ in 1:stride
        step!(u, s, h)
        follow && step!(v, p, h)
    end
    if follow
        push!(times, current_time(s))
        push!(gaps, distance(u, v))
    end
    if shape(t,u) >= 0.01
        start = current_time(s) - stride*h
        for i in 1:stride
            step!(before, s, h)
            shape(t,before) >= 0.01 && return start + i*h
        end
        error("The repeated block did not reproduce the crossing. Check the train and step.")
    end
    return nothing
end
